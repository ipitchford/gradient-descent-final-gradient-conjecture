"""Certificates (LO now detects the (1+eps) power of den/den0) for the N-free blocks of the w-step (exact rational arithmetic, no intervals).
Blocks: A0, A1r, d1, e1 = d0 + t*d1.  Substitution q=1+eps, Q=1+t eps+eps^2 C(t,2)+eps^3 Z, h=2-delta.
 LO: every (eps,Z)-coefficient of num is a polynomial in (s=t-2, b) with nonneg coefficients, delta=Dl*b/(1+b);
     num(eps=0) == f0 * den(eps=0); den == den(eps=0) * (1+eps)^a * (h+(h-1)eps)/h with a <= 2 (asserted) => f >= f0 (1+eps)^-3.
     den(eps=0) > 0: all coefficients in (s,b) >= 0 and the constant term > 0 (asserted).
 HI: with Z <= C(t,3)(1+x/3), x=t eps:  P := (1+al*x+alp*x/t) num0 - num(x/t, Zmax) >= 0 for s>=0, x in [0,X], delta in [0,Dl],
     by Polya: x=X a/(1+a), delta=Dl b/(1+b), clear denominators, all coefficients in (s,a,b) >= 0, on ONE box (no subdivision)."""
if not __debug__: raise SystemExit('FAIL: refusing to run under python -O (this check relies on assert statements)')
import pickle, sys, sympy as sp
from sympy import Rational as R
q,t,Q,h=sp.symbols('q t Q h',positive=True)
ep,Z,s,a,b,dl,x=sp.symbols('epsilon Z s a b delta x',nonnegative=True)
Dl=R(7,100); X=R(28,100)
B=pickle.load(open('wblocks_fix.pkl','rb'))
blocks={'A0':B['A0'],'A1r':B['A1r'],'d1':B['d1'],'e1':B['e1']}
lim={'A0':(t+2+2/h)**2/2,'A1r':2*t-1+4/h,'d1':sp.Integer(2),'e1':t+R(1,2)+2/h}
al={'A0':(4,12),'A1r':(2,12),'d1':(4,12),'e1':(4,12)}      # (alpha, alpha') candidates; overridable
if len(sys.argv)>1: al.update(eval(sys.argv[1]))
SUB={Q:1+t*ep+ep**2*t*(t-1)/2+ep**3*Z, q:1+ep, h:2-dl}
def nonneg_poly(P,vars_):
    P=sp.Poly(sp.expand(P),*vars_); return min(P.coeffs())>=0
def in_sb(c):
    c=sp.expand(c.subs(t,2+s)); db=sp.degree(c,dl) if c.has(dl) else 0
    return sp.expand(sp.cancel(c.subs(dl,Dl*b/(1+b))*(1+b)**db))
def polya(P,xlo,xhi):
    """P polynomial in s,x,delta. Check P>=0 on s>=0, x in [xlo,xhi], delta in [0,Dl] via all-nonneg coefficients."""
    dx=sp.degree(P,x); Pa=sp.expand(sp.cancel(P.subs(x,xlo+(xhi-xlo)*a/(1+a))*(1+a)**dx))
    return nonneg_poly(in_sb(Pa),(s,a,b))
ok_all=True
for nm,f in blocks.items():
    n,d=sp.fraction(sp.factor(f))
    n=sp.expand(n.subs(SUB)); d=sp.expand(d.subs(SUB))
    lo=min(min(k for (k,),c in sp.Poly(n,ep).terms()),min(k for (k,),c in sp.Poly(d,ep).terms()))
    n=sp.expand(sp.cancel(n/ep**lo)); d=sp.expand(sp.cancel(d/ep**lo))
    sgn=1
    d0=sp.expand(d.subs(ep,0))
    # orient so den(eps=0) is positive on the region
    if not nonneg_poly(in_sb(d0),(s,b)): n,d,d0=-n,-d,-d0; sgn=-1
    assert nonneg_poly(in_sb(d0),(s,b)), nm+': den0 sign'
    assert sp.Poly(in_sb(d0),s,b).coeff_monomial(1)>0, nm+': den0 constant term must be > 0 (den0 > 0 strictly)'
    n0=sp.expand(n.subs(ep,0))
    f0=lim[nm].subs(h,2-dl)
    idt=sp.simplify(n0-f0*d0)==0
    apow=None
    for ap in range(0,5):
        if sp.simplify(d/(d0*(1+ep)**ap*((2-dl)+(1-dl)*ep)/(2-dl)))==1: apow=ap; break
    dfac=1 if (apow is not None and apow<=2) else 0      # Lemma 8.10 claims (1+eps)^-3, i.e. a <= 2
    Pn=sp.Poly(n,ep,Z)
    LO=all(nonneg_poly(in_sb(c),(s,b)) for c in Pn.coeffs()) and idt and dfac==1
    # HI
    alpha,alphap=al[nm]
    Zmax=t*(t-1)*(t-2)/6*(1+x/3)
    numx=sp.expand(n.subs(Z,Zmax).subs(ep,x/t))
    P=sp.together((1+alpha*x+alphap*x/t)*n0-numx); Pn_,Pd_=sp.fraction(P)
    Pn_=sp.expand(Pn_)
    assert sp.expand(Pn_.subs(x,0))==0
    Pn_=sp.expand(sp.cancel(Pn_/x))
    # Pd_ is a power of t (positive)
    assert sp.Poly(Pd_,t).is_monomial, Pd_
    HI=(polya(Pn_,R(0),X),1)                              # one box, x in [0, 0.28]: no subdivision
    print(f'{nm}: LO f >= f0 (1+eps)^-{(apow or 0)+1} certified={LO} (identity {idt}, den = den0 (1+eps)^{apow} (h+r eps)/h); HI f <= f0(1+{alpha}x+{alphap}eps) certified={HI[0]} using {HI[1]} x-pieces',flush=True)
    ok_all &= LO and HI[0]
print('ALL BLOCK BOUNDS CERTIFIED' if ok_all else 'FAIL: some block bound not certified'); sys.exit(0 if ok_all else 1)
