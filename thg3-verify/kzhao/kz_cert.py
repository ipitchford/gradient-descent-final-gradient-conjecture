"""Rigorous (ball-arithmetic) certification of (T) on the band [hbar_N, hbar_{N+1}] with kappa-deformed Zhao
certificates (NOTE Part XI).  For each box H x K:
  * K brackets a root of F(h,k) = c_k(h) - c_q(h) uniformly in h in H; or, for boxes with h1 <= hbar_N (decided
    exactly), K = [k1, 0] and only F(h,k1) < 0 is checked: a root then exists for h >= hbar_N because
    F(h,0) >= 0 there (the part h < hbar_N of such a box is not needed: Part IX covers it);
  * the dense (2N-1)-square system for the mode weights (preconditioned arb solve) is nonsingular with positive
    solution on all of H x K;
  * separately, Zhao's point (hbar_N, 0) is certified on [h-, h+] x {0} with h- < hbar_N < h+ checked exactly.
Then for every h in the band: (T) holds on the quadratic branch with multipliers
lam = sum_a p_a mode[a,N] + sum_i w_i mode[i,i+1] >= 0 (mode entries are >= min(h-1, q) > 0 for k <= 0).
Usage: kz_cert.py N[,N...] [nbox] [maxdepth]
"""
if not __debug__: raise SystemExit('FAIL: refusing to run under python -O (this check relies on assert statements)')
import sys, time, json
from fractions import Fraction
from flint import arb, ctx
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import kz

ctx.prec = 320


def ball(lo, hi):
    lo, hi = Fraction(lo), Fraction(hi)
    m, r = (lo + hi) / 2, (hi - lo) / 2
    return arb(arb(m.numerator) / m.denominator, arb(r.numerator) / r.denominator)


def A(x):
    x = Fraction(x)
    return arb(x.numerator) / x.denominator


def tconst(N, h, rho):
    s = h * 0
    for i in range(N):
        s += h * rho ** (2 * i) * sum(rho ** m for m in range(2 * (N - i))) + (1 - h) * rho ** (2 * i)
    return s / rho ** (2 * N)


def Ftie(N, h, k):
    return tconst(N, h, 1 - k * h) - tconst(N, h, 1 - h)


def sign_on(N, h1, h2, k, sgn, depth=0):
    v = Ftie(N, ball(h1, h2), A(k))
    if (v > 0) if sgn > 0 else (v < 0):
        return True
    if depth >= 14:
        return False
    m = (h1 + h2) / 2
    return sign_on(N, h1, m, k, sgn, depth + 1) and sign_on(N, m, h2, k, sgn, depth + 1)


def cq_of(N, h):
    return ((h - 1) ** (-2 * N) - 1 - N * h) / h


def hbar_float(n):
    lo, hi = 1.0, 2.0
    for _ in range(200):
        m = (lo + hi) / 2
        if (m - 1) ** n * (1 + n * m) - 1 > 0:
            hi = m
        else:
            lo = m
    return (lo + hi) / 2


def kstar_float(N, h):
    """root of F(h,.) in (-1,0] by bisection in floats (only used to place boxes; the proof re-checks)."""
    import math
    f = lambda k: float(Ftie(N, arb(h), arb(k)).mid())
    if f(0.0) <= 0:
        return 0.0
    lo, hi = -0.999, 0.0
    for _ in range(80):
        m = (lo + hi) / 2
        if f(m) > 0:
            hi = m
        else:
            lo = m
    return (lo + hi) / 2


def system(N, H, K):
    """Square system (rows f_0,g_0,...,f_{N-2},g_{N-2},f_{N-1}; columns p_0..p_{N-1}, w_0..w_{N-2})."""
    n = 2 * N - 1
    rows = []
    for t in range(N - 1):
        rows += [('f', t), ('g', t)]
    rows.append(('f', N - 1))
    ridx = {r: i for i, r in enumerate(rows)}
    M = [[arb(0)] * n for _ in range(n)]
    for a in range(N):
        F, G = kz.outputs(N - a, H, K)
        for t in range(a, N):
            if ('f', t) in ridx: M[ridx[('f', t)]][a] = F[t - a]
            if ('g', t) in ridx: M[ridx[('g', t)]][a] = G[t - a]
    F1, G1 = kz.outputs(1, H, K)
    for i in range(N - 1):
        for s, t in ((0, i), (1, i + 1)):
            if ('f', t) in ridx: M[ridx[('f', t)]][N + i] = F1[s]
            if ('g', t) in ridx: M[ridx[('g', t)]][N + i] = G1[s]
    cq = cq_of(N, H)
    rhs = [(arb(2) if r[0] == 'f' else 1 - H) for r in rows]   # all rows have t <= N-1
    return M, rhs


def below_hbar(N, x):
    """exact: x <= hbar_N  <=>  (x-1)^N (1+Nx) <= 1  (strictly increasing on x > 1)."""
    x = Fraction(x)
    return (x - 1) ** N * (1 + N * x) <= 1


def endpoint_check(N, a):
    """Zhao's point (hbar_N, kappa = 0): positivity on [h-, h+] x {0} with h- < hbar_N < h+ verified exactly."""
    for eps in (1e-12, 1e-10, 1e-8):
        hm = Fraction(a - eps).limit_denominator(10 ** 16)
        hp = Fraction(a + eps).limit_denominator(10 ** 16)
        assert below_hbar(N, hm) and not below_hbar(N, hp)
        ok, mn = box_ok(N, hm, hp, Fraction(0), Fraction(0))
        if ok:
            return hm, hp, mn
    raise AssertionError('endpoint check failed')


def box_ok(N, h1, h2, k1, k2):
    from flint import arb_mat
    H, K = ball(h1, h2), ball(k1, k2)
    M, rhs = system(N, H, K)
    try:
        x = arb_mat(M).solve(arb_mat([[v] for v in rhs]), algorithm="precond")
    except ZeroDivisionError:
        return False, None
    lows = [x[i, 0].lower() for i in range(2 * N - 1)]
    if all(l_ > 0 for l_ in lows):
        return True, min(lows)
    return False, min(lows)


def run(N, nbox=8, maxdepth=20, log=print):
    t0 = time.time()
    a, b = hbar_float(N), hbar_float(N + 1)
    l = Fraction(a - 1e-12).limit_denominator(10 ** 15)
    u = Fraction(b + 1e-12).limit_denominator(10 ** 15)
    assert 1 - (l - 1) ** N * (1 + N * l) >= 0 and 1 - (u - 1) ** (N + 1) * (1 + (N + 1) * u) <= 0
    stack = [(l + (u - l) * Fraction(i + 1, nbox), l + (u - l) * Fraction(i, nbox), 0) for i in range(nbox)][::-1]
    stack = [(lo, hi, d) for (hi, lo, d) in stack][::-1]
    stack.sort(key=lambda x: -x[0])          # process from the left end (pop from the end)
    done, worst = [], None
    while stack:
        h1, h2, d = stack.pop()
        kk1 = kstar_float(N, float(h2))
        left = below_hbar(N, h1)              # exact: h1 <= hbar_N
        kk2 = 0.0 if left else kstar_float(N, float(h1))
        w_ = (abs(kk1 - kk2) + 1e-14) * 0.05 + 1e-13
        k1 = Fraction(kk1 - w_).limit_denominator(10 ** 18)
        k2 = Fraction(0) if left else Fraction(min(kk2 + w_, 0.0)).limit_denominator(10 ** 18)
        ok = sign_on(N, h1, h2, k1, -1) and (k2 == 0 or sign_on(N, h1, h2, k2, +1))
        mn = None
        if ok:
            ok, mn = box_ok(N, h1, h2, k1, k2)
        if ok:
            done.append((h1, h2, k1, k2))
            worst = mn if worst is None or mn < worst else worst
        else:
            if d >= maxdepth:
                log(f"N={N}: FAILED box [{float(h1):.12f},{float(h2):.12f}] depth {d} (min lower {mn})")
                return False, done, None
            m = (h1 + h2) / 2
            stack += [(m, h2, d + 1), (h1, m, d + 1)]
    done.sort()
    assert done[0][0] == l and done[-1][1] == u and all(done[i][1] == done[i + 1][0] for i in range(len(done) - 1))
    ep = endpoint_check(N, a)
    log(f"N={N}: endpoint (hbar_N, 0) certified on h in [{float(ep[0]):.15f},{float(ep[1]):.15f}], min weight {float(ep[2]):.3e}")
    log(f"N={N}: CERTIFIED band [{float(l):.10f},{float(u):.10f}] with {len(done)} boxes; "
        f"min weight lower bound {float(worst):.3e}; {time.time() - t0:.1f}s")
    return True, done, worst


if __name__ == '__main__':
    Ns = [int(x) for x in sys.argv[1].split(',')]
    nbox = int(sys.argv[2]) if len(sys.argv) > 2 else 8
    md = int(sys.argv[3]) if len(sys.argv) > 3 else 20
    allok = True
    for N in Ns:
        ok, boxes, worst = run(N, nbox, md, log=lambda s: print(s, flush=True))
        allok &= ok
        with open(f'kz_N{N}.json', 'w') as fh:
            json.dump({'N': N, 'ok': ok, 'boxes': [[str(x) for x in bx] for bx in boxes]}, fh)
    sys.exit(0 if allok else 1)
