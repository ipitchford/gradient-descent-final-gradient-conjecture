if not __debug__: raise SystemExit('FAIL: refusing to run under python -O (this check relies on assert statements)')
import sympy as sp, pickle
q,t,Q=sp.symbols('q t Q',positive=True)
def sh(expr,m):  # evaluate at t+m (i-m): t->t+m, Q->q^m Q
    return expr.subs({t:t+m,Q:q**m*Q},simultaneous=True)
lam=q*(Q-1)/t+1-q**2
phi=lam-sh(lam,1)/q
psi=sh(lam,1)/q+q-1
chi=psi/phi
om=sh(chi,1)/(1+chi-sh(chi,1))
e=lambda m: q**m*Q-1-(t+m)*(q-1)       # e(t+m)
Bt=(Q*q**4*t**2-2*Q*q**3*t-2*Q*q**3-Q*q**2*t**2-4*Q*q**2*t-4*Q*q**2+q**4*t**3+3*q**4*t**2+2*q**4*t+2*q**3*t**2+5*q**3*t+2*q**3-2*q**2*t**3-6*q**2*t**2+4*q**2-2*q*t**2-3*q*t+t**3+3*t**2+2*t)
Pi=Q**-2*e(0)*e(1)*e(2)*e(3)/Bt
Y=sp.symbols('Y0:4')   # Y[m] = Y_{i-m}
# chain at index i, expressed with Y_{i-m} (index i-m has t+m)
def V(m): return Y[m]-(Y[m+1] if m+1<4 else 0)/q
def X1(m): return V(m)/sh(phi,m)
def U(m): return X1(m)-X1(m+1)
def X(m): return U(m)/sh(1+chi-sh(chi,1),m)
W=X(0)-X(1)
T=sp.together(Pi*W/(1+om))
taus=[sp.factor(sp.cancel(sp.diff(T,Y[m]))) for m in range(4)]
for m in range(4): print(f'tau_{m} =',taus[m]); print()
interior=sp.factor(sp.cancel(sum(sh(taus[m],-m) for m in range(4))))
print('interior kernel =',interior)
pickle.dump({'taus':taus,'interior':interior},open('tau.pkl','wb'))
