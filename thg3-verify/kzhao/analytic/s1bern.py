"""S_1 = Pi(N-1) p_1 > 0 for all odd N >= 73 by one exact Bernstein expansion (replaces the bb.py-framework s1bb.py).
Input s1_J14.pkl from tail/s1sym.py: F (Taylor part to L^14, divided by L^6) and E (remainder majorant), as rational
functions of (eta, lambda, varpi) with L = varpi*lambda*eta^2.  Here eta = delta*mu, lambda = 1/mu, varpi in [0,4]
(L = log q <= eps <= 4 lambda/N^2: pn2cert.py).  Need F - Ecap*E > 0 with Ecap >= exp(4*D0*(kmax + mmax/73))."""
if not __debug__: raise SystemExit('FAIL: refusing to run under python -O (this check relies on assert statements)')
import sys, os, pickle, hashlib, sympy as sp
from fractions import Fraction as Fr
from math import factorial
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from bern import bound
fn=sys.argv[1]; print('input',os.path.basename(fn),hashlib.sha256(open(fn,'rb').read()).hexdigest()[:16])
S=pickle.load(open(fn,'rb')); meta=S['meta']; print('meta',meta)
eta,lam,vp=sp.symbols('eta lambda theta',positive=True)
d,mu,w=sp.symbols('delta mu varpi',positive=True)
D0=Fr(684,10000)
# Ecap: exp(x) <= sum_{k<=12} x^k/k! + 3 x^13/13!  for 0<=x<1 (e^x<=e<3)
x=4*D0*(meta['kmax']+Fr(meta['mmax'],73)); assert x<1
Ecap=sum(x**k/factorial(k) for k in range(13))+3*x**13/factorial(13)
print('Ecap',float(Ecap),'(exp x =',__import__('math').exp(float(x)),')')
def sub(P):
    num,den=P
    ex=(num.as_expr()/den.as_expr()).subs({eta:d*mu,lam:1/mu,vp:w},simultaneous=True)
    return ex
G=sub(S['F'])-sp.Rational(Ecap.numerator,Ecap.denominator)*sub(S['E'])
num,den=sp.fraction(sp.cancel(sp.together(G)))
Pn=sp.Poly(num,d,mu,w); Pd=sp.Poly(den,d,mu,w)
assert len(Pd.terms())==1 and Pd.LC()>0, Pd          # monomial positive denominator
a=min(m[0] for m in Pn.monoms()); b=min(m[1] for m in Pn.monoms()); c=min(m[2] for m in Pn.monoms())
Pn=sp.Poly(sp.cancel(Pn.as_expr()/(d**a*mu**b*w**c)),d,mu,w)   # divide out positive monomial
assert (a,b,c)==(0,0,0), ('unexpected monomial factor',a,b,c)   # as recorded for s1_J14.pkl: nothing is divided out
print('den',Pd.as_expr(),' removed monomial delta^%d mu^%d varpi^%d; num terms %d, degs %s'%(a,b,c,len(Pn.terms()),Pn.degree_list()))
# Region coupling (Lemma R(c)): e^lambda <= 2N, so delta = lambda/N <= 2 lambda e^{-lambda} = (2/mu) e^{-1/mu} <= 12 mu^2
# (e^{1/mu} >= mu^{-3}/3!).  Piece A: mu in [0,MU1], delta = mu^2 zeta, zeta in [0,12].  Piece B: mu in [MU1,2/9], delta in [0,D0].
MU1=Fr(int(sys.argv[2]),1000) if len(sys.argv)>2 else Fr(75,1000)
assert 12*MU1**2<=D0   # piece A (delta = mu^2 zeta <= 12 mu^2) stays inside delta <= D0
# Every real band point has delta>0, mu=1/lambda>0 and varpi>0 (eps*>0 since h>hbar_N), so dividing the numerator by a
# monomial in (delta,mu,varpi) and by mu^k in piece A preserves the sign at every real point.

# Optional: XDUMP=file writes every certified polynomial and its box as plain data (monomial -> exact rational string)
# for the independent cross-check xcheck_arb.py, which does not use bern.py.
XD=[]
def xdump(nm,poly,box,want):
    XD.append((nm,[str(g) for g in poly.gens],[(str(a),str(b)) for a,b in box],want,
               [(m,str(c)) for m,c in poly.terms()]))
def xsave():
    if os.environ.get('XDUMP'): pickle.dump(XD,open(os.environ['XDUMP'],'wb'))
z=sp.Symbol('zeta',positive=True)
pa=sp.Poly(sp.expand(Pn.as_expr().subs(d,mu**2*z)),mu,z,w)
k=min(m[0] for m in pa.monoms()); pa=sp.Poly(sp.cancel(pa.as_expr()/mu**k),mu,z,w)
loA,hiA=bound(pa,pa.gens,[(0,MU1),(0,12),(0,4)])
print(f'piece A (mu<= {float(MU1)}, delta=mu^2 zeta, mu^{k} removed): Bernstein [{float(loA):.6g}, {float(hiA):.6g}]')
loB,hiB=bound(Pn,Pn.gens,[(0,D0),(MU1,Fr(2,9)),(0,4)])
print(f'piece B (mu in [{float(MU1)}, 2/9], delta in [0,D0]): Bernstein [{float(loB):.6g}, {float(hiB):.6g}]')
xdump('S1 piece A',pa,[(0,MU1),(0,12),(0,4)],+1); xdump('S1 piece B',Pn,[(0,D0),(MU1,Fr(2,9)),(0,4)],+1); xsave()
ok=loA>0 and loB>0
print('S_1 > 0 CERTIFIED (two boxes)' if ok else 'FAIL: S_1 not certified')
sys.exit(0 if ok else 1)
