"""Tie polynomial F_ub(c*delta^2*mu), cleared numerator with the sign of F_ub reversed (positive <=> F_ub<0), for control constant c."""
if not __debug__: raise SystemExit('FAIL: refusing to run under python -O (this check relies on assert statements)')
import pickle, sympy as sp, os
HERE=os.path.dirname(os.path.abspath(__file__))
D=pickle.load(open(os.path.join(HERE,'..','tail','sym.pkl'),'rb'))
n,d,R=sp.symbols('n delta R'); mu,th=sp.symbols('mu theta',positive=True)
fix=lambda ex: ex.replace(lambda a: isinstance(a,sp.Piecewise), lambda a: a.args[-1][0])
h=2-d; r=1-d; RL=1+n*h; RR=r*(1+(n+1)*h)
sub=lambda ex: fix(ex).subs(R,RL+th*(RR-RL)).subs(n,1/(d*mu))
def Tpoly(c):
    E=c*d**2*mu
    num,den=sp.fraction(sp.cancel(sp.together(sub(D['F0'])+sub(D['F1'])*E+sub(D['F2p'])*E**2/2)))
    k=sp.cancel(den/(d*mu**2*(d-2)))
    assert k.is_Rational and k!=0, den           # den = k*delta*mu^2*(delta-2), negative iff k>0
    return sp.Poly(num if k>0 else -num,d,mu,th)
