"""XII.15 S_1 = Pi(N-1) p_1 > 0: exact Taylor expansion in L = log q with rigorous remainder.
F := S_1 * Q^2 q^3 B(t) t (t+1) (1-delta)^4 / (kappa^2/2q),  t = N-1,  q = e^L,  Q = e^{tL}."""
if not __debug__: raise SystemExit('FAIL: refusing to run under python -O (this check relies on assert statements)')
import pickle, sympy as sp, sys, time
J=int(sys.argv[1]) if len(sys.argv)>1 else 14
q,t,Q=sp.symbols('q t Q',positive=True); d,L=sp.symbols('delta L',nonnegative=True)
eta,lam,vp=sp.symbols('eta lambda theta',positive=True)   # vp (varpi) rides in bb.py's third slot
beta=pickle.load(open('../allN/beta.pkl','rb'))['beta']
Bc=(Q*q**4*t**2-2*Q*q**3*t-2*Q*q**3-Q*q**2*t**2-4*Q*q**2*t-4*Q*q**2+q**4*t**3+3*q**4*t**2+2*q**4*t+2*q**3*t**2+5*q**3*t+2*q**3-2*q**2*t**3-6*q**2*t**2+4*q**2-2*q*t**2-3*q*t+t**3+3*t**2+2*t)
n0=sp.cancel(beta[0]*Q**2*q*Bc); n1=sp.cancel(beta[1]*Q**2*q**3*Bc)
assert sp.Poly(n0,q,Q,t) and sp.Poly(n1,q,Q,t), 'numerators must be polynomials'
h=2-d; a=1+q+h*q; b=h*(1+q); c4=(q-1+d)            # c*(1-d)^2
z0=sp.expand(a*(1-d)**4-c4*(1-d)**2); z1=sp.expand((a+b)*(1-d)**4-c4)   # z_j*(1-d)^4
import os
CTRL=sp.Rational(os.environ.get("CTRL","1"))
F=sp.expand(q**2*n0*z1*(t+1)+CTRL*n1*z0*t)
P=sp.Poly(F,q,Q); t0=time.time()
FJ=0; Eb=0; mmax=0; kmax=0
for (m,k),cf in P.terms():
    assert k>=0 and m>=0   # Poly exponents: every e^{(kt+m)L} has a nonnegative exponent, so e^{|z|}=e^{z} in the remainder
    mu=k*t+m; mmax=max(mmax,m); kmax=max(kmax,k)
    FJ+=cf*sum((mu*L)**n/sp.factorial(n) for n in range(J+1))
    cabs=sum(abs(co)*t**i*d**j for (i,j),co in sp.Poly(cf,t,d).terms())
    Eb+=cabs*(mu*L)**(J+1)/sp.factorial(J+1)
FJ=sp.Poly(sp.expand(FJ),L)
low=[n for n in range(7) if sp.expand(FJ.coeff_monomial(L**n))!=0]
print('lowest nonzero L-orders:',low[:3],' mmax',mmax,f'{time.time()-t0:.0f}s',flush=True)
L0=low[0]; assert L0>=6
FJe=sp.expand(sp.cancel(FJ.as_expr()/L**L0)); Ebe=sp.expand(sp.cancel(Eb/L**L0))
# exp((kt+m)L) <= exp(3tL + mmax L) <= exp(C_E*delta*(3 + mmax/73)) handled numerically in s1bb.py: store mmax
sub={t:1/eta-1, d:lam*eta, L:vp*lam*eta**2}
Ebe_up=Ebe.subs(t,1/eta).subs({d:lam*eta,L:vp*lam*eta**2})   # |c| has nonneg coeffs and (kt+m) increasing in t: t<=1/eta
out={}
for nm,ex in [('F',FJe.subs(sub)),('E',Ebe_up)]:
    num,den=sp.fraction(sp.cancel(sp.together(ex)))
    out[nm]=(sp.Poly(num,eta,lam,vp),sp.Poly(den,eta,lam,vp))
    print(nm,'num terms',len(out[nm][0].terms()),f'{time.time()-t0:.0f}s',flush=True)
out['meta']={'J':J,'L0':L0,'mmax':mmax,'kmax':kmax}
print('kmax',kmax,'mmax',mmax)
pickle.dump(out,open(f"s1_J{J}{os.environ.get('CTRLSUF','')}.pkl","wb"))
