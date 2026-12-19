"""T_ell := 2(eps - ell q^-2)/eps^2 with ell = log q, q = 1+eps, lies in [5 - 8.8 eps, 5] for 0 <= eps <= 1/100
(used in Proposition 8.9 and Lemma 8.11; at the tie eps <= 0.00375).  Exact proof:
  T <= 5         <=>  ell >= p_u(eps) := q^2 (eps - 5/2 eps^2)
  T >= 5 - 8.8eps <=> ell <= p_l(eps) := q^2 (eps - 5/2 eps^2 + 22/5 eps^3)
Both sides vanish at eps = 0, and d/deps ell = 1/q, so it suffices that (1+eps) p_u' <= 1 <= (1+eps) p_l' on [0,1/100]:
polynomials with no root in (0,1/100] and the right sign at an interior point (sympy exact real-root isolation)."""
if not __debug__: raise SystemExit('FAIL: refusing to run under python -O (this check relies on assert statements)')
import sympy as sp
e = sp.symbols('epsilon')
q = 1 + e
pu = sp.expand(q**2*(e - sp.Rational(5, 2)*e**2))
pl = sp.expand(q**2*(e - sp.Rational(5, 2)*e**2 + sp.Rational(22, 5)*e**3))
U = sp.expand(1 - q*sp.diff(pu, e))      # must be >= 0
Lw = sp.expand(q*sp.diff(pl, e) - 1)     # must be >= 0
EM = sp.Rational(1, 100)
def nonneg(P):
    P = sp.Poly(P, e)
    roots = [r for r in sp.Poly(P).real_roots() if 0 < r <= EM]
    return len(roots) == 0 and P.eval(EM/2) > 0 and P.eval(0) >= 0
print('1 - q p_u\' =', U); print('q p_l\' - 1 =', Lw)
assert nonneg(U) and nonneg(Lw)
# control: the sharper (false) lower bound 5 - 8.6 eps must fail
pc = sp.expand(q**2*(e - sp.Rational(5, 2)*e**2 + sp.Rational(43, 10)*e**3)); C = sp.expand(q*sp.diff(pc, e) - 1)
assert not nonneg(C)
# series sanity: T = 5 - 26/3 eps + O(eps^2)
T = 2*(e - sp.log(q)*q**-2)/e**2
assert sp.series(T, e, 0, 2).removeO() == 5 - sp.Rational(26, 3)*e
print('TLBOUND: 5 - 8.8 eps <= T_ell <= 5 on [0, 1/100] PROVED (control 8.6 fails as required)')
