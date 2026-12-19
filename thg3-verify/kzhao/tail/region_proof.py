"""Lemma R, rigorous (replaces the sampled check region.py; Sol review 8, finding 2).

Claim. Let N >= 73 and phi_M(h) = M log(h-1) + log(1+M h) on (1,2); hbar_M is its root.
For every h in [hbar_N, hbar_{N+1}], with delta = 2-h, r = 1-delta, R = r^-N, lambda = N delta:
  (a) R_R := r(1+(N+1)h) <= R <= R_L := 1+N h, so theta in [0,1];
  (b) lambda >= 4.5 (mu = 1/lambda <= 2/9);
  (c) 1 <= s := e^lambda / N <= 2.

Proof.
 (a) phi_M'(h) = M/(h-1) + M/(1+Mh) > 0, phi_M -> -inf as h -> 1+, phi_M(2) = log(1+2M) > 0,
     so hbar_M is unique and h >= hbar_N gives phi_N(h) >= 0, i.e. R <= 1+Nh; h <= hbar_{N+1}
     gives phi_{N+1}(h) <= 0, i.e. r^{N+1}(1+(N+1)h) <= 1, i.e. R >= r(1+(N+1)h).
 (b) -log(1-x) >= x gives R >= e^lambda, so e^lambda <= 1+2N, delta <= log(1+2N)/N <= D0 := log(147)/73
     (log(1+2N)/N is decreasing once log(1+2N) > 1). Also -log(1-x) <= x/(1-x) gives
     log R <= lambda/(1-delta), so lambda >= (1-delta) log R >= (1-D0) log(C0 (N+1)) >= (1-D0) log(74 C0),
     with C0 := (1-D0)(2-D0) <= (1-delta)(2-delta) and R >= (1-delta)(1+(N+1)(2-delta)) >= C0 (N+1).
 (c) Upper: e^lambda <= R <= 1+2N-lambda <= 2N because lambda >= 1.
     Lower: lambda >= (1-delta) log(C0(N+1)), so log s >= log C0 + log(N+1) - log N - delta log(C0(N+1))
            >= log C0 - U(N), where U(N) := log(1+2N) log(C0(N+1)) / N >= delta log(C0(N+1)).
     U is decreasing for N >= 73: N^2 U'(N) = N[2 L2/(1+2N) + L1/(N+1)] - L1 L2 <= L1 + L2 - L1 L2 < 0
     since L1 = log(1+2N) > 2 and L2 = log(C0(N+1)) > 2. So log s >= log C0 - U(73) > 0.
The numerical constants are certified below in interval arithmetic.
"""
if not __debug__: raise SystemExit('FAIL: refusing to run under python -O (this check relies on assert statements)')
from flint import arb, ctx
ctx.prec=200
D0=arb(147).log()/73
C0=(1-D0)*(2-D0)
lam0=(1-D0)*(74*C0).log()
L1=arb(147).log(); L2=(C0*74).log(); U73=L1*L2/73
checks={
 'log(1+2N)>1 at N=73 (monotone delta bound)': L1>1,
 'lambda0=(1-D0)log(74 C0) > 4.5': lam0>arb('4.5'),
 'lambda0 >= 1': lam0>1,
 'L1>2 and L2>2 (U decreasing)': (L1>2) and (L2>2),
 'log C0 - U(73) > 0 (s >= 1)': C0.log()-U73>0,
}
print('D0 =',D0.str(10),' C0 =',C0.str(10),' lambda0 =',lam0.str(10),' log C0 - U(73) =',(C0.log()-U73).str(10))
for k,v in checks.items(): print('PASS' if v else 'FAIL',k)
assert all(checks.values())
print('Lemma R: PROVED (analytic argument in docstring; constants certified in arb)')
