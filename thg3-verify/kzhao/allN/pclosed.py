"""Closed form of p_i (i <= n-2):  Pi(t_i) p_i = I_i + sum_{m=0}^{2} beta_m(t_i) Y_{i-m},
I_i = (q-1)^4/q * sum_{j=0}^{i-3} q^{-2(n-j)} Z_j,  Z_j = (k^2/2q)[A + B j - C r^{-2j}],  Y_j = Z_j/(n-j).
"""
if not __debug__: raise SystemExit('FAIL: refusing to run under python -O (this check relies on assert statements)')
import sympy as sp, pickle, mpmath as mp, sys
sys.path.insert(0,'..'); import kz
q,t,Q=sp.symbols('q t Q',positive=True)
d=pickle.load(open('tau.pkl','rb')); taus=d['taus']
def sh(e,m): return e.subs({t:t+m,Q:q**m*Q},simultaneous=True)
beta=[sp.factor(sp.cancel(sum(sh(taus[mp_], m-mp_) for mp_ in range(m+1)))) for m in range(3)]
for m in range(3): print(f'beta_{m}(t) =',beta[m]); print()
pickle.dump({'beta':beta},open('beta.pkl','wb'))
# numeric check
mp.mp.dps=50
bf=[sp.lambdify((q,t,Q),b,'mpmath') for b in beta]
e_=lambda qq,m: qq**m-1-m*(qq-1)
def Bt(qq,tt):
    QQ=qq**tt
    return (QQ*qq**4*tt**2-2*QQ*qq**3*tt-2*QQ*qq**3-QQ*qq**2*tt**2-4*QQ*qq**2*tt-4*QQ*qq**2+qq**4*tt**3+3*qq**4*tt**2+2*qq**4*tt+2*qq**3*tt**2+5*qq**3*tt+2*qq**3-2*qq**2*tt**3-6*qq**2*tt**2+4*qq**2-2*qq*tt**2-3*qq*tt+tt**3+3*tt**2+2*tt)
Pi=lambda qq,tt: qq**(-2*tt)*e_(qq,tt)*e_(qq,tt+1)*e_(qq,tt+2)*e_(qq,tt+3)/Bt(qq,tt)
for n,hs,ks in [(15,'1.85','-0.01'),(30,'1.9','-0.003')]:
    h=mp.mpf(hs);k=mp.mpf(ks);qq=1-k*h;r=h-1
    p,_,_=kz.weights(n,h,k,0)
    A=1+qq+h*qq;B=h*(1+qq);C=(1-h+qq)/r**2
    Z=lambda j: k**2/(2*qq)*(A+B*j-C*r**(-2*j)); Y=lambda j: Z(j)/(n-j)
    err=0
    for i in range(n-1):
        tt=n-i
        I=sum((qq-1)**4/qq*qq**(-2*(n-j))*Z(j) for j in range(i-2))
        S=I+sum(bf[m](qq,tt,qq**tt)*Y(i-m) for m in range(3) if i-m>=0)
        err=max(err,abs(S/Pi(qq,tt)-p[i])/p[i])
    print('n',n,'closed-form p_i rel err',mp.nstr(err,3)); assert err<mp.mpf(10)**-30, err
