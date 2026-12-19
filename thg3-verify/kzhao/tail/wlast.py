"""XII.21: W_{N-2} = w_{N-2} F0u in closed form from the local formula at t = 1 (row i = N-1).
At t = 1, e(1) = 0 kills the S_{N-1} (= p_{N-1}) and Z_{N-3} coefficients, leaving
W_{N-2} = C + A0(1) Z_{N-1} + A1(1) Z_{N-2}  (exact; row N-1 holds at the tie by the annihilator argument, Part XI)."""
if not __debug__: raise SystemExit('FAIL: refusing to run under python -O (this check relies on assert statements)')
import pickle, sympy as sp, os
here=os.path.dirname(os.path.abspath(__file__))
import hashlib
_f=os.path.join(here,'../allN/wloc.pkl'); print('input wloc.pkl sha256',hashlib.sha256(open(_f,'rb').read()).hexdigest())
coef=pickle.load(open(_f,'rb'))['coef']
q,h,N,j=sp.symbols('q h N j',positive=True)
def ren(e_):
    m={}
    for x in e_.free_symbols:
        m[x]={'q':q,'h':h,'t':sp.Integer(1),'T':q}.get(x.name,x)
    return e_.xreplace(m)
c1={str(k):sp.factor(sp.cancel(ren(v))) for k,v in coef.items()}
for k,v in c1.items(): print(k,':',v)
assert c1['p0']==0 and c1['z2']==0, 'e(1)=0 should kill p_{N-1} and Z_{N-3} terms'
rho=(h-1)**-2
Zt=lambda jj: ((q-1)**2/(2*q*h**2))*((1+q+h*q)+h*(1+q)*jj-(1-h+q)*rho**(jj+1))   # kappa^2 = (q-1)^2/h^2
W=c1['C']+c1['z0']*Zt(N-1)+c1['z1']*Zt(N-2)
pickle.dump({'W':W},open(os.path.join(here,'wlast.pkl'),'wb'))
# ---- exact decomposition and sign (h = 2 - d, q = 1 + e, R = rho^(N-1)) ----
d,e,R=sp.symbols('delta epsilon R',positive=True)
u=lambda jj,rp: (1+q+h*q)+h*(1+q)*jj-(1-h+q)*rp
Zs=lambda jj,rp: ((q-1)**2/(2*q*h**2))*u(jj,rp)
Wsym=c1['C']+c1['z0']*Zs(N-1,R*rho)+c1['z1']*Zs(N-2,R)
claim=(d+e)*( N*(2-d)*(1-d)**2*(4+3*e) + R*(3-d)*(2-5*d-e+d**2-d*e) + (1-d)**2*(2+d+5*e-d*e) )/((2-d)**2*(1-d)**2*(3+e))
assert sp.simplify(Wsym.subs({h:2-d,q:1+e})-claim)==0, 'decomposition'
print('W_{N-2} = (d+e)[N(2-d)(1-d)^2(4+3e) + rho^(N-1)(3-d)(2-5d-e+d^2-de) + (1-d)^2(2+d+5e-de)] / ((2-d)^2(1-d)^2(3+e))  [exact]')
# signs on the region: 0 < d <= D0 = log(147)/73 < 0.07, 0 < e <= C_E*lambda/N^2 <= 4*D0/73 < 0.004
D0=sp.log(147)/73; assert (D0<sp.Rational(7,100)) and (4*D0/73<sp.Rational(4,1000))
# 2-5d-e+d^2-de >= 2 - 5*0.07 - 0.004 - 0.07*0.004 > 0 ; 2+d+5e-de > 0 ; all other factors positive
assert 2-5*sp.Rational(7,100)-sp.Rational(4,1000)-sp.Rational(7,100)*sp.Rational(4,1000)>0
print('PROVED: W_{N-2} > 0 (every term of the numerator and the denominator is positive)')
# ---- the three-row moment solve is non-singular at t = 1 ----
T=q
def ell(tt,TT):
    lam=q*(TT-1)/tt+1-q**2; return sp.Matrix([[tt*(lam+q), tt*lam, -tt]])
Pinv=sp.Matrix([[1,0,0],[-1,1,0],[0,0,q]])        # m_{j-1} = Pinv m_j (p-part dropped: linear part only)
Mx=sp.Matrix.vstack(ell(1,T), ell(2,q*T)*Pinv, ell(3,q*q*T)*Pinv*Pinv)
dt=sp.factor(Mx.det()); print('det of the t=1 moment system:',dt)
assert sp.expand(dt-(-(q-1)**4*(q+2)*(q**2+2*q+3)))==0, 'determinant factorisation'
# nonzero for q > 1: (q-1)^4 > 0, q+2 > 0, q^2+2q+3 > 0
# numeric check against the solver
import sys; sys.path.insert(0,os.path.join(here,'..'))
import mpmath as mp, kz
exec(open(os.path.join(here,'../allN/tieprobe.py')).read().split('for N in [73,151]')[0].split('import mpmath as mp, kz')[1])
mp.mp.dps=50
Wf=sp.lambdify((q,h,N),W,'mpmath')
for NN in [73,151,301]:
    for th in [0.02,0.5,1.0]:
        a_,b_=hb(NN),hb(NN+1); hh=a_+th*(b_-a_); eps,cq=tie(NN,hh); k=-eps/hh
        p,w,res=kz.weights(NN,hh,k,cq); F0u=2*(2-hh+eps)
        Ws=w[NN-2]*F0u; Wc=Wf(1+eps,hh,NN)
        print(NN,th,' W_{N-2} solver',mp.nstr(Ws,12),' closed form',mp.nstr(Wc,12),' rel',mp.nstr((Ws-Wc)/Ws,3))
