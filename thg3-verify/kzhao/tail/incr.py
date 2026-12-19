if not __debug__: raise SystemExit('FAIL: refusing to run under python -O (this check relies on assert statements)')
import pickle, sympy as sp
q,t,Q=sp.symbols('q t Q',positive=True)
rho,e=sp.symbols('rho epsilon',positive=True)
D=pickle.load(open('tau.pkl','rb')); taus=D['taus']
common=None
ee=lambda m: Q*q**m-1-(t+m)*(q-1)
# coefficients of Ztilde_{i-m}: tau_m*(t+m) / common positive factor
Bt=sp.fraction(sp.factor(taus[0]))[1]/(Q**2*q)
Bt1=sp.fraction(sp.factor(taus[3]))[1]/(Q**2*q**2)
Phi=ee(1)*ee(2)*ee(3)/(Q**2*q**2*Bt*Bt1)
w=[sp.factor(sp.cancel(taus[m]/((t+m)*Phi))) for m in range(4)]
for m in range(4): print(f'w_{m} =',w[m] if len(str(w[m]))<300 else str(w[m])[:300]+'...')
L1=sp.expand(sum(w)); L2=sp.expand(sum(-m*w[m] for m in range(4))); L3=sp.expand(sum(w[m]*rho**(3-m) for m in range(4)))
# check: Sum w_m Z_{i-m} with Z_j = a + b j - c rho^j  ==  (a+b i) L1 + b L2 - c rho^(i-3) L3
a,b,c,i=sp.symbols('a b c i')
lhs=sum(w[m]*(a+b*(i-m)-c*rho**(i-m)) for m in range(4)); rhs=(a+b*i)*L1+b*L2-c*rho**(i-3)*L3
_ok=(sp.simplify(sp.expand(lhs-rhs).subs(rho**i,sp.Symbol('Ri')*rho**3).subs(rho**(i-3),sp.Symbol('Ri')))==0); print('identity check:',_ok); assert _ok
Qs=sp.series(sp.exp(t*sp.log(1+e)),e,0,10).removeO()
for nm,L in [('L1',L1),('L2',L2)]:
    s=sp.expand(sp.series(sp.expand(L.subs(Q,Qs).subs(q,1+e)),e,0,9).removeO())
    k=min(sp.Poly(s,e).monoms())[0]
    print(nm,'leading eps^%d coeff:'%k,sp.factor(s.coeff(e,k)),' next:',sp.factor(s.coeff(e,k+1)))
s=sp.expand(sp.series(sp.expand(L3.subs(Q,Qs).subs(q,1+e)),e,0,7).removeO())
k=min(sp.Poly(s,e).monoms())[0]
print('L3 leading eps^%d coeff:'%k,sp.factor(s.coeff(e,k)))
pickle.dump({'w':w,'L1':L1,'L2':L2,'L3':L3},open('../tail/incr.pkl','wb'))
