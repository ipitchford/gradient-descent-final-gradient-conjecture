"""Independent verifier for band certificates band_N{N}.json (written by band_cert.py).

Shares no code with the generator.  Every constraint and the target are evaluated from their definitions
(gradient-descent trajectory, interpolation inequality) and their coefficients are extracted by polarisation.

What is checked, for each stored box H x K = [h1,h2] x [k1,k2]:
  1. -1 < k1 < k2 <= 0, h1 < h2; boxes are contiguous; the first starts at l with
     1 - (l-1)^N (1+N l) >= 0 (l <= hbar_N), the last ends at u with 1 - (u-1)^{N+1}(1+(N+1)u) <= 0
     (u >= hbar_{N+1}); exact rational arithmetic.
  2. Tie enclosure: F(h,k1) < 0 for all h in H, and F(h,k2) > 0 for all h in H or k2 = 0, where
     F(h,k) = c_k(h) - c_q(h) and c_k, c_q are the (T)-constants of the curvature-k and curvature-1 quadratic
     trajectories (computed by evaluating T on them).  For k2 = 0 we use F(h,0) >= 0 for h >= hbar_N
     (equivalent to (h-1)^N (1+Nh) >= 1).  Hence for every h in H with h >= hbar_N there is a root k*(h) in K.
  3. basis + nonbasic = all ordered pairs (i != j), disjoint; |basis| = |rows| = (#rows) - 3; nonbasic values > 0.
  4. Ball arithmetic: the square system (rows R, basis columns) is nonsingular for every (h,k) in the box and its
     solution (after moving the nonbasic terms to the right) is > 0.
Conclusion (see NOTE Part X): at every h in [hbar_N, hbar_{N+1}], T_quad(h) = sum lam_ij Q^k_ij with lam >= 0,
hence (T) holds on the quadratic branch there.
Usage: verify_band.py N [N ...]   (exit status 0 iff all pass)
"""
if not __debug__: raise SystemExit('FAIL: refusing to run under python -O (this check relies on assert statements)')
import sys, json, os
from fractions import Fraction
from flint import arb, arb_mat, ctx

ctx.prec = 256


def ball(lo, hi):
    lo, hi = Fraction(lo), Fraction(hi)
    m, r = (lo + hi) / 2, (hi - lo) / 2
    return arb(arb(m.numerator) / m.denominator, arb(r.numerator) / r.denominator)


def Q(N, h, k, i, j, f, g):
    """2 * kappa-interpolation inequality for the pair (i,j) on the GD trajectory with gradients g."""
    x = [g[0] * 0]
    for t in range(N):
        x.append(x[-1] - h * g[t])
    dx, dg = x[i] - x[j], g[i] - g[j]
    return 2 * (f[i] - f[j] - g[j] * dx) - (dg * dg + k * dx * dx - 2 * k * dg * dx) / (1 - k)


def T(N, h, c, f, g):
    return 2 * sum(f[i] - f[N] for i in range(N)) + (1 - h) * sum(g[i] * g[i] for i in range(N)) - c * g[N] * g[N]


class P:
    """Tiny polynomial in the symbols f_k, g_k with arb coefficients (monomials: tuples of symbol names)."""
    def __init__(self, d=None):
        self.d = d or {}
    @staticmethod
    def var(name):
        return P({(name,): arb(1)})
    def _c(self, o):
        return o if isinstance(o, P) else P({(): o if isinstance(o, arb) else arb(o)})
    def __add__(self, o):
        o = self._c(o); r = dict(self.d)
        for m, c in o.d.items():
            r[m] = r[m] + c if m in r else c
        return P(r)
    __radd__ = __add__
    def __neg__(self):
        return P({m: -c for m, c in self.d.items()})
    def __sub__(self, o):
        return self + (-self._c(o))
    def __rsub__(self, o):
        return self._c(o) - self
    def __mul__(self, o):
        o = self._c(o); r = {}
        for m1, c1 in self.d.items():
            for m2, c2 in o.d.items():
                m = tuple(sorted(m1 + m2))
                r[m] = r[m] + c1 * c2 if m in r else c1 * c2
        return P(r)
    __rmul__ = __mul__
    def __truediv__(self, o):
        return P({m: c / o for m, c in self.d.items()})


def coeffs(N, fun, one):
    """Coefficients of fun (linear in f, quadratic in g): f_0..f_N, then g_a g_b for a <= b."""
    n = N + 1
    f = [P.var(f'f{t:03d}') for t in range(n)]
    g = [P.var(f'g{t:03d}') for t in range(n)]
    p = fun(f, g)
    out = [p.d.get((f'f{t:03d}',), one * 0) for t in range(n)]
    for a in range(n):
        for b in range(a, n):
            out.append(p.d.get(tuple(sorted((f'g{a:03d}', f'g{b:03d}'))), one * 0))
    extra = set(p.d) - {(f'f{t:03d}',) for t in range(n)} - {tuple(sorted((f'g{a:03d}', f'g{b:03d}'))) for a in range(n) for b in range(a, n)}
    for m in extra:   # any other monomial (constant, f*g, ...) must vanish identically
        assert p.d[m] == 0, f'unexpected monomial {m}'
    return out


def tconst(N, h, rho, one):
    """(T)-constant making T vanish on the quadratic trajectory g_k = rho^k of curvature (1-rho)/h.
    On it 2(f_i - f_N) = (g_i^2 - g_N^2)/c0 = h rho^{2i} (1 + rho + ... + rho^{2(N-i)-1}) (no division by c0)."""
    s = one * 0
    for i in range(N):
        s += h * rho ** (2 * i) * sum(rho ** m for m in range(2 * (N - i))) + (1 - h) * rho ** (2 * i)
    return s / rho ** (2 * N)


def F(N, h, k):
    return tconst(N, h, 1 - k * h, arb(1)) - tconst(N, h, 1 - h, arb(1))


def sign_on(N, h1, h2, k, sgn, depth=0):
    """Prove sgn*F(h,k) > 0 for all h in [h1,h2], bisecting if needed."""
    v = F(N, ball(h1, h2), arb(k.numerator) / k.denominator)
    if (v > 0) if sgn > 0 else (v < 0):
        return True
    if depth >= 12:
        return False
    m = (h1 + h2) / 2
    return sign_on(N, h1, m, k, sgn, depth + 1) and sign_on(N, m, h2, k, sgn, depth + 1)


def _sym_coeffs(n, M):
    """Monomial coefficients (a <= b) of the quadratic form g^T M g."""
    out = []
    for a in range(n):
        for b in range(a, n):
            out.append(M[a][b] if a == b else M[a][b] + M[b][a])
    return out


def q_fast(N, h, k, i, j):
    """Coefficients of Q(N,h,k,i,j,.,.) built with explicit linear forms (cross-checked against coeffs())."""
    n = N + 1
    zero = h * 0
    X = [[zero] * n]
    for t in range(N):
        X.append([X[-1][s] - (h if s == t else zero) for s in range(n)])
    dx = [X[i][s] - X[j][s] for s in range(n)]
    dg = [(1 if s == i else 0) - (1 if s == j else 0) for s in range(n)]
    ej = [1 if s == j else 0 for s in range(n)]
    c = 1 / (1 - k)
    M = [[-2 * ej[a] * dx[b] - c * (dg[a] * dg[b] + k * dx[a] * dx[b] - 2 * k * dg[a] * dx[b])
          for b in range(n)] for a in range(n)]
    fco = [zero + (2 if t == i else 0) - (2 if t == j else 0) for t in range(n)]
    return fco + _sym_coeffs(n, M)


def t_fast(N, h, cq):
    n = N + 1
    zero = h * 0
    fco = [zero + (2 if t < N else -2 * N) for t in range(n)]
    M = [[zero] * n for _ in range(n)]
    for a in range(N):
        M[a][a] = 1 - h
    M[N][N] = -cq
    return fco + _sym_coeffs(n, M)


def solve_pos(N, h1, h2, k1, k2, basis, nonb, rows, nrows, depth=0):
    """Min lower bound of the basic multipliers over the box, or None; bisects the box (h and k together
    are covered: every sub-box keeps the full K, so each (h, k) with h in [h1,h2], k in K is covered)."""
    H, K, one = ball(h1, h2), ball(k1, k2), arb(1)
    cq = tconst(N, H, 1 - H, one)
    rhs = t_fast(N, H, cq)
    for (i, j), v in nonb.items():
        col = q_fast(N, H, K, i, j)
        vv = arb(v.numerator) / v.denominator
        rhs = [rhs[t] - col[t] * vv for t in range(nrows)]
    cols = [q_fast(N, H, K, i, j) for (i, j) in basis]
    M = arb_mat([[cols[c][t] for c in range(len(basis))] for t in rows])
    b = arb_mat([[rhs[t]] for t in rows])
    try:
        x = M.solve(b, algorithm="precond")
        lows = [x[t, 0].lower() for t in range(len(basis))]
        if all(l_ > 0 for l_ in lows):
            return min(lows)
    except ZeroDivisionError:
        pass
    if depth >= int(os.environ.get('VB_DEPTH', '8')):
        return None
    mh = (h1 + h2) / 2
    a1 = solve_pos(N, h1, mh, k1, k2, basis, nonb, rows, nrows, depth + 1)
    if a1 is None:
        return None
    a2 = solve_pos(N, mh, h2, k1, k2, basis, nonb, rows, nrows, depth + 1)
    return None if a2 is None else min(a1, a2)


def verify(N):
    d = json.load(open(f'band_N{N}.json'))
    assert d['N'] == N and d['ok'] is True
    boxes = d['boxes']
    nrows = (N + 1) + (N + 1) * (N + 2) // 2
    pairs = {(i, j) for i in range(N + 1) for j in range(N + 1) if i != j}
    prev = None
    worst = None
    for bx in boxes:
        h1, h2 = map(Fraction, bx['h'])
        k1, k2 = map(Fraction, bx['kappa'])
        assert 1 < h1 < h2 < 2 and -1 < k1 < k2 <= 0
        if prev is None:
            assert 1 - (h1 - 1) ** N * (1 + N * h1) >= 0, 'first box must start at or below hbar_N'
        else:
            assert h1 == prev, 'boxes not contiguous'
        prev = h2
        H = ball(h1, h2)
        assert sign_on(N, h1, h2, k1, -1), 'tie enclosure (k1)'
        if k2 != 0:
            assert sign_on(N, h1, h2, k2, +1), 'tie enclosure (k2)'
        basis = [tuple(p) for p in bx['basis']]
        nonb = {tuple(map(int, s.split(','))): Fraction(v) for s, v in bx['nonbasic'].items()}
        rows = bx['rows']
        assert set(basis) | set(nonb) == pairs and not (set(basis) & set(nonb)) and len(set(basis)) == len(basis)
        assert len(basis) == len(rows) == nrows - 3 and len(set(rows)) == len(rows)
        assert all(0 <= t < nrows for t in rows) and all(v > 0 for v in nonb.values())
        if prev == h2 and bx is boxes[0]:
            Hc, Kc = ball(h1, h1), ball(k1, k1)          # point balls: a sharp check, not a loose overlap
            cqc = tconst(N, Hc, 1 - Hc, arb(1))
            for (i, j) in sorted(pairs):
                a_ = coeffs(N, lambda f, g: Q(N, Hc, Kc, i, j, f, g), arb(1)); b_ = q_fast(N, Hc, Kc, i, j)
                assert all(abs(x_ - y_) < arb(10) ** -60 for x_, y_ in zip(a_, b_)), 'fast/slow coefficient mismatch'
            a_ = coeffs(N, lambda f, g: T(N, Hc, cqc, f, g), arb(1)); b_ = t_fast(N, Hc, cqc)
            assert all(abs(x_ - y_) < arb(10) ** -60 for x_, y_ in zip(a_, b_)), 'fast/slow target mismatch'
        m = solve_pos(N, h1, h2, k1, k2, basis, nonb, rows, nrows)
        assert m is not None, 'basic multiplier not provably positive'
        worst = m if worst is None or m < worst else worst
    u = prev
    assert 1 - (u - 1) ** (N + 1) * (1 + (N + 1) * u) <= 0, 'last box must end at or above hbar_{N+1}'
    return len(boxes), worst


if __name__ == '__main__':
    allok = True
    for N in [int(a) for a in sys.argv[1:]]:
        try:
            nb, w = verify(N)
            print(f"N={N}: band certificate VERIFIED ({nb} boxes, min basic lower bound {float(w):.3e})", flush=True)
        except Exception as ex:
            allok = False
            print(f"N={N}: FAILED: {type(ex).__name__}: {ex}", flush=True)
    sys.exit(0 if allok else 1)
