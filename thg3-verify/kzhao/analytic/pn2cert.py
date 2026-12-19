"""Certificate: tie bound eps* < 4 lambda/N^2 and p_{N-2} > 0, for all odd N >= 73 on the band, with no branch-and-bound.
(T) F_ub(E) < 0 at E = 4 delta^2 mu (= 4 lambda/N^2); F strictly decreasing (Lemma tie) => eps* < E.
(P) H := P_lb - F_ub > 0 on [0,E]; at the tie P(eps*) >= P_lb(eps*) = F_ub(eps*) + H(eps*) >= F(eps*) + H(eps*) = H(eps*) > 0.
Each is one exact Bernstein expansion over delta in [0,0.0684], mu in [0,2/9], theta, v in [0,1]."""
if not __debug__: raise SystemExit('FAIL: refusing to run under python -O (this check relies on assert statements)')
import pickle, hashlib, sys, os, sympy as sp, mpmath as mp
from fractions import Fraction as Fr
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from bern import bound
HERE=os.path.dirname(os.path.abspath(__file__)); T=os.path.join(HERE,'..','tail')
for f in (os.path.join(T,'sym.pkl'),os.path.join(T,'K.pkl'),os.path.join(HERE,'pn2poly.pkl')):
    print('input',os.path.basename(f),hashlib.sha256(open(f,'rb').read()).hexdigest()[:16])
P=pickle.load(open(os.path.join(HERE,'pn2poly.pkl'),'rb'))
D=pickle.load(open(os.path.join(T,'sym.pkl'),'rb')); K=pickle.load(open(os.path.join(T,'K.pkl'),'rb'))
assert all(isinstance(k,Fr) for k in K)
d,mu,th,v=sp.symbols('delta mu theta v',positive=True)
D0=Fr(684,10000); MU=Fr(2,9)
import math
assert math.log(147)/73 < 0.06837 < float(D0)   # D0=log(147)/73 <= 0.068363 (Lemma R)
BOX={'delta':(0,D0),'mu':(0,MU),'theta':(0,1),'v':(0,1)}
def boxfor(p): return [BOX[str(g)] for g in p.gens]
# --- independent numerical cross-check of the cleared polynomials against sym.pkl at real band points
n_,d_,R_,e_=sp.symbols('n delta R epsilon')
fix=lambda ex: ex.replace(lambda a: isinstance(a,sp.Piecewise), lambda a: a.args[-1][0])
lam=lambda ex: sp.lambdify((n_,d_,R_),fix(ex),'mpmath')
LF=[lam(D[k]) for k in ('F0','F1','F2p')]; La=[lam(x) for x in D['a']]
Lz0=[lam(sp.expand(z).coeff(e_,0)) for z in D['zabs']]; Lz1=[lam(sp.expand(z).coeff(e_,1)) for z in D['zabs']]
mp.mp.dps=90
worst=0
for N in (73,201,5001):
    for thv in (mp.mpf('0.3'),mp.mpf(1)):
        f=lambda dd: -N*mp.log(1-dd)-mp.log((1+N*(2-dd))+thv*((1-dd)*(1+(N+1)*(2-dd))-(1+N*(2-dd))))
        dd=mp.findroot(f,(mp.mpf('1e-6'),mp.mpf('0.2')),solver='bisect',verify=False); R=(1+N*(2-dd))+thv*((1-dd)*(1+(N+1)*(2-dd))-(1+N*(2-dd))); muv=1/(N*dd)
        E=4*dd**2*muv
        Fub=lambda x: LF[0](N,dd,R)+LF[1](N,dd,R)*x+LF[2](N,dd,R)*x**2/2
        c3=La[3](N,dd,R)-sum(mp.mpf(K[m].numerator)/K[m].denominator/(2+m)*Lz0[m](N,dd,R) for m in range(3))
        c4=-sum(mp.mpf(K[m].numerator)/K[m].denominator/(2+m)*Lz1[m](N,dd,R) for m in range(3))
        Plb=lambda x: La[0](N,dd,R)+La[1](N,dd,R)*x+La[2](N,dd,R)*x**2+c3*x**3+c4*x**4
        byname={'delta':dd,'mu':muv,'theta':thv,'v':mp.mpf(1)/2}
        for nm,ref in (('T',Fub(E)),('H',Plb(E/2)-Fub(E/2))):
            num,den=P[nm]; s={g:sp.Float(str(byname[str(g)]),95) for g in num.gens}
            val=mp.mpf(str(sp.N(num.as_expr().subs(s),95)))/mp.mpf(str(sp.N(den.as_expr().subs(s),95)))
            worst=max(worst,abs(val/ref-1)); print('  ',N,mp.nstr(thv,2),nm,mp.nstr(abs(val/ref-1),3),mp.nstr(ref,8))
print('cross-check vs sym.pkl closed forms: max rel err',mp.nstr(worst,3)); assert worst<1e-40
# --- denominators: sign on the box
for nm,sgn in (('T',-1),('H',-1)):
    den=P[nm][1]; print(nm,'den =',sp.factor(den.as_expr()))
    lo,hi=bound(den,den.gens,boxfor(den)) if False else (None,None)
# den(T)=3 delta mu^2 (delta-2) < 0 and den(H)=562500 delta mu^2 (delta-2)^3 < 0 for delta in (0,2), mu>0
gT={str(g):g for g in P['T'][1].gens}; gH={str(g):g for g in P['H'][1].gens}
assert sp.expand(P['T'][1].as_expr()-3*gT['delta']*gT['mu']**2*(gT['delta']-2))==0
assert sp.expand(P['H'][1].as_expr()-562500*gH['delta']*gH['mu']**2*(gH['delta']-2)**3)==0

# Optional: XDUMP=file writes every certified polynomial and its box as plain data (monomial -> exact rational string)
# for the independent cross-check xcheck_arb.py, which does not use bern.py.
XD=[]
def xdump(nm,poly,box,want):
    XD.append((nm,[str(g) for g in poly.gens],[(str(a),str(b)) for a,b in box],want,
               [(m,str(c)) for m,c in poly.terms()]))
def xsave():
    if os.environ.get('XDUMP'): pickle.dump(XD,open(os.environ['XDUMP'],'wb'))
def cert(nm,poly,want):
    if not nm.startswith('C'): xdump(nm,poly,boxfor(poly),want)
    lo,hi=bound(poly,poly.gens,boxfor(poly))
    ok=(lo>0) if want>0 else (hi<0)
    print(f'{nm}: Bernstein range [{float(lo):.6g}, {float(hi):.6g}] -> {"CERTIFIED" if ok else "NOT certified"}')
    return ok
okT=cert('T  num(F_ub(4 lam/N^2)) > 0',P['T'][0],+1)
okH=cert('H  num(P_lb - F_ub) < 0 on [0,E]',P['H'][0],-1)
# H >= (1/2)(lambda-1)N:  (lambda-1)N = (1-mu)/(delta mu^2), so with den(H) = 562500 delta mu^2 (delta-2)^3 < 0 this is
# num(H) - (1/2)(1-mu) 562500 (delta-2)^3 <= 0 ... strictly < 0 is certified.
gH={str(g):g for g in P['H'][0].gens}
hhalf=sp.Poly(sp.expand(P['H'][0].as_expr()-sp.Rational(1,2)*(1-gH['mu'])*562500*(gH['delta']-2)**3),*P['H'][0].gens)
okH2=cert('H2 H > 0.5 (lambda-1) N on [0,E]',hhalf,-1)
# --- negative controls (each must FAIL)
dd,mm,tt=sp.symbols('delta mu theta',positive=True)
ctl=[]
# C1: tie bound with 2.9 lambda/N^2 (true eps_lin -> 3 theta lambda/N^2) must fail
num,den=P['T']
import pickle as _p
sys.path.insert(0,HERE)
from pn2poly_ctl import Tpoly
c1=Tpoly(sp.Rational(29,10)); ctl.append(('C1 tie bound with 2.9 lambda/N^2',cert('C1',c1,+1)))
# C2: H minus 1.02*(lambda-1)/eta (its leading term) must fail
num,den=P['H']
g=gH; c2=sp.Poly(sp.expand(num.as_expr()-sp.Rational(102,100)*(1-g['mu'])*562500*(g['delta']-2)**3),*num.gens)
ctl.append(('C2 H - 1.02 (lambda-1)/eta',cert('C2',c2,-1)))
for nm,res in ctl: print(nm,'->','FAILED as required' if not res else 'UNEXPECTED PASS')
ok=okT and okH and okH2 and not any(r for _,r in ctl)
print('PN2 + TIE BOUND CERTIFIED (no branch-and-bound)' if ok else 'FAIL'); xsave()
sys.exit(0 if ok else 1)
