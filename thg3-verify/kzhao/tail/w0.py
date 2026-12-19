"""XII.18b: w_0 > 0 for all odd N >= 73 on the band, at the tie.
f-row 0: w_0 F0u = 2 - p_0 sigma(0,N);  diag-row 0: p_0 = c_0 / Gred(0,N)  (XII.10, XII.16).
Everything is rebuilt here from the mode formulas FG (stepA.py), symbolically in (q, h, N, Q=q^N).
Result: W0 = w_0 F0u = (delta+eps) P / (h q^2 r^2 e(N)),  e(N) = Q-1-N eps > 0, and
  P = h delta [e(N) + eps (Q-1)] - eps [N eps a1 + q a2 (Q-1)],  a1 = 1+delta-delta^2,  a2 = 1-3delta+delta^2.
Bound: e(N) >= N(N-1)eps^2/2, Q-1 >= N eps  =>  h delta [..] >= h delta eps^2 N(N+1)/2;
       q(Q-1)/eps = q sum_{k<N} q^k <= N q^N <= N e^{N eps} <= N e^{4 delta}  (tie bound N eps <= C_E delta, ebound.py);
  so P/(eps^2 N) >= h lam/2 - a1 - a2 e^{4 delta}  with lam = N delta >= LAM0 (Lemma R), h >= 2-D0, 0 < a2 <= 1, a1 <= 1+D0."""
if not __debug__: raise SystemExit('FAIL: refusing to run under python -O (this check relies on assert statements)')
import sys, pickle, sympy as sp
sys.path.insert(0,'../allN')
src=open('../allN/stepA.py').read().split('# numeric validation')[0]
exec(src)                                   # defines q,h,FG
from flint import arb, ctx
ctx.prec=120
N,Q,d,e=sp.symbols('N Q delta epsilon',positive=True)
F0u,G0u=FG(1,0,1,q)
FN,GN=FG(N,0,1,Q)                           # mode of length N at position 0:  F = sigma(0,N),  G = G(N,0)
Gred0=sp.together(GN-(G0u/F0u)*FN)          # sigma(-1,.) = 0
c0=-(h**2*q-h*q+h-q-1)/(1-h+q)
W0=sp.factor(sp.together(2-c0/Gred0*FN))
eN=Q-1-N*(q-1); r2=(h-1)**2
a1=1+d-d**2; a2=1-3*d+d**2
Pform=h*d*(eN+e*(Q-1))-e*(N*e*a1+q*a2*(Q-1))
target=(d+e)*Pform/(h*q**2*r2*eN)
diff=sp.simplify((W0-target).subs({h:2-d,q:1+e}))
assert diff==0, diff
print('identity W0 = (delta+eps) P/(h q^2 r^2 e(N)): exact')
D0=arb(147).log()/73; C0=(1-D0)*(2-D0); LAM0=(1-D0)*(74*C0).log(); CE=4   # as in region_proof.py (Lemma R)
lhs=(2-D0)*LAM0/2
rhs=(1+D0)+(CE*D0).exp()
ok={'a2>0 (1-3D0>0)':1-3*D0>0,'h lam/2 > a1 + a2 e^{4 delta}':lhs>rhs}
print('lhs',lhs.str(6),'rhs',rhs.str(6)); print(ok); assert all(ok.values())
print('XII.18b: w_0 > 0 PROVED for all N>=73 on the band (given Lemma R and the tie bound)')
