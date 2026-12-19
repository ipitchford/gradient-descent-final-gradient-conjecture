"""XII.18: p_{N-1} > 0 for all odd N >= 73 at the tie, given p_0..p_{N-2} > 0 (XII.12-16).
f-rows 0..N-1 summed (each unit mode's f-outputs sum to 0):  p_{N-1} F1_0 = 2N - sum_{a<N-1} p_a sigma(N-1-a, 1),
F1_0 = 2(1-h+q) = 2(delta+eps) > 0.  Claim: sigma(s,1) < 0 for 1 <= s <= N.
sigma(s,1) = 2 x^{-1} eps^{-2} f(s),  x = (1+eps)^s,  f(s) = x(gam + eta0 + beta s) - gam,
gam = 2-delta+eps, eta0 = delta eps^2 + eps^3, beta = -eps(2-delta) - eps^2(1-delta) + eps^3.
g(s) := f(s)/x = gam(1 - e^{-sL}) + eta0 + beta s, L = log(1+eps).
1 - e^{-u} <= u - u^2/2 + u^3/6 (u>=0), L <= eps - eps^2/2 + eps^3/3  =>
g(s) <= eta0 + s*c1 + gam (sL)^2 (-1/2 + sL/6),   c1 = gam(eps - eps^2/2 + eps^3/3) + beta
     = eps^2 [ -1 + 3 delta/2 + eps(1/2 + gam/3) ]   (identity checked below).
With sL <= N eps <= 4 delta <= NUM < 3 the last term is <= 0, and for s >= 1, g(s) <= eta0 + c1 < 0."""
if not __debug__: raise SystemExit('FAIL: refusing to run under python -O (this check relies on assert statements)')
import sys, sympy as sp, mpmath as mp
sys.path.insert(0,'..')
from flint import arb, ctx
ctx.prec=120
d,e,s=sp.symbols('delta epsilon s',positive=True)
gam=2-d+e; eta0=d*e**2+e**3; beta=-e*(2-d)-e**2*(1-d)+e**3
c1=sp.expand(gam*(e-e**2/2+e**3/3)+beta)
assert sp.expand(c1-e**2*(-1+sp.Rational(3,2)*d+e*(sp.Rational(1,2)+gam/3)))==0
# closed form check: sigma(s,1) generic branch from allN/sigma.pkl equals 2 f(s)/(eps^2 x)
import pickle
q,h=sp.symbols('q h',positive=True); ss=sp.Symbol('s',integer=True,nonnegative=True); tt=sp.Symbol('t',integer=True,nonnegative=True)
sig=pickle.load(open('../allN/sigma.pkl','rb'))['sig']
gen=[a for a,c in sig.args if c==True][0] if isinstance(sig,sp.Piecewise) else sig   # generic (q != 1) branch
x=(1+e)**ss
f=x*(gam+eta0+beta*ss)-gam
diff=sp.simplify(gen.subs(tt,1).subs({h:2-d,q:1+e})-2*f/(e**2*x))
assert diff==0, diff
# sigma(s,t) is the sum of the mode outputs (checked against kz.outputs, exact arithmetic at rational q,h)
import kz
mp.mp.dps=50
for sv in [1,2,5,9]:
    hv=mp.mpf('1.93'); kv=mp.mpf('-0.0012'); qv=1-kv*hv
    Fn,_=kz.outputs(sv+1,hv,kv)
    val=sp.N(gen.subs({tt:1,ss:sv,q:sp.Float(str(qv),50),h:sp.Float('1.93',50)}),45)
    assert abs(sum(Fn[:sv+1])-mp.mpf(str(val)))<mp.mpf(10)**-30, sv
D0=arb(147).log()/73; EPSM=4*D0/73; NUM=4*D0
c1max=-1+arb(3)/2*D0+EPSM*(arb(1)/2+(2+EPSM)/3)       # c1/eps^2 upper bound (increasing in delta, eps)
eta0max=D0+EPSM                                       # eta0/eps^2
res={'sL<3 (cubic term <= 0)':NUM<3,'g(s)/eps^2 <= eta0+c1 < 0':eta0max+c1max<0}
print('c1/eps^2 <=',c1max.str(6),' eta0/eps^2 <=',eta0max.str(6)); print(res); assert all(res.values())
print('XII.18: sigma(s,1) < 0 for 1<=s<=N, hence p_{N-1} > 2N/F1_0 > 0: PROVED')
