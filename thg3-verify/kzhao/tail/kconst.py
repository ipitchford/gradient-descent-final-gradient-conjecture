if not __debug__: raise SystemExit('FAIL: refusing to run under python -O (this check relies on assert statements)')
import sympy as sp, pickle
from fractions import Fraction
import math
def ceil_rat(best, scale=10**6):
    """Exact Fraction K with K >= every point of `best` (verified in arb, not assumed)."""
    K=Fraction(math.ceil(float(best.upper().mid())*scale)+2, scale)
    assert arb(K.numerator)/K.denominator > best, 'rounding failed to dominate'   # strict arb comparison
    return K
from flint import arb, ctx
ctx.prec=200
e=sp.Symbol('epsilon'); q=1+e
D=pickle.load(open('sym.pkl','rb'))
P5=(q**3+2*q**2+3*q+4); Dn=(2*q**3-q**2+5*q+12)
g=[(q+2)*(q**2+2*q+3)*P5/(q**5*(q+1)*Dn), -3*e*(q**2+2*q+3)*P5/(q**7*Dn), 2*P5*(q**5+2*q**4-4*q**2+4*q+6)/(q**9*(q+1)*Dn)]
K=[]
for m in range(3):
    T2=sum(D['gser'][m][k]*e**k for k in range(3))
    hm=sp.cancel((g[m]-T2)/e**3)
    num,den=sp.fraction(hm)
    pn=sp.Poly(num,e); pd=sp.Poly(den,e)
    def ev(p,X):
        acc=arb(0)
        for c in p.all_coeffs():
            acc=acc*X+arb(str(sp.Rational(c).p))/arb(str(sp.Rational(c).q))
        return acc
    best=arb(0); NB=200
    for b in range(NB):
        X=(arb(2*b+1)/(40*NB)).union(arb(0))*0+ (arb(b)/(20*NB)).union(arb(b+1)/(20*NB))
        v=abs(ev(pn,X)/ev(pd,X))
        best=v if v.upper()>best.upper() else best
    Km=ceil_rat(best)
    K.append(Km); print('K_%d <='%m,Km)
pickle.dump(K,open('K.pkl','wb'))
