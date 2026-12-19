"""Independent identity check for the kappa-Zhao certificates (NOTE Part XI).

For sample points (h, kappa*(h)) on the tie inside each certified box, rebuild the FULL coefficient vector
(f_0..f_N and every Gram monomial g_a g_b, a <= b) of
    sum_a p_a mode[a,N] + sum_i w_i mode[i,i+1]
directly from the definition of 2C^k_ij (code from huber/verify_band.py, which shares nothing with kz.py's
output formulas), and compare with the target T_quad(h).  Weights come from kz.weights; anchors from kz.anchors.
This independently checks Lemma K1 (off-diagonals vanish), Lemma K2 (outputs) and the leftover-equation claim.
Usage: kz_identity_check.py N[,N...] [samples_per_N]
"""
if not __debug__: raise SystemExit('FAIL: refusing to run under python -O (this check relies on assert statements)')
import sys, os, json
from fractions import Fraction
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, here)
sys.path.insert(0, os.path.join(here, '..', 'huber'))
import mpmath as mp
from flint import arb, ctx
import kz
from verify_band import q_fast, t_fast, tconst

ctx.prec = 400
mp.mp.dps = 110


def kstar_arb(N, h):
    """tie root via mpmath at high precision, returned as arb point."""
    hm = mp.mpf(h.mid().str(100, radius=False))
    tc = lambda rho: sum(hm * rho ** (2 * i) * sum(rho ** m for m in range(2 * (N - i))) + (1 - hm) * rho ** (2 * i)
                         for i in range(N)) / rho ** (2 * N)
    F = lambda k: tc(1 - k * hm) - tc(1 - hm)
    k = mp.findroot(F, (mp.mpf('-0.95'), mp.mpf('-1e-60')), solver='illinois', tol=mp.mpf(10) ** -100)
    return arb(mp.nstr(k, 105))


def check(N, h):
    k = kstar_arb(N, h)
    cq = tconst(N, h, 1 - h, arb(1))
    p, w, _ = kz.weights(N, h, k, cq)
    nrows = (N + 1) + (N + 1) * (N + 2) // 2
    tot = [arb(0)] * nrows
    fams = [(a, N, p[a]) for a in range(N)] + [(i, i + 1, w[i]) for i in range(N - 1)]
    for a, b, wt in fams:
        u, d = kz.anchors(b - a, h, k)
        for i in range(a, b + 1):
            for j in range(a, b + 1):
                if i == j:
                    continue
                lam = u[j - a] if i > j else d[j - a]
                col = q_fast(N, h, k, i, j)
                tot = [x + wt * lam * c for x, c in zip(tot, col)]
    tgt = t_fast(N, h, cq)
    err = max(abs(x - y).upper() for x, y in zip(tot, tgt))
    scale = max(abs(y).upper() for y in tgt)
    return float(err / scale), float(min(x.lower() for x in p + w))


if __name__ == '__main__':
    Ns = [int(x) for x in sys.argv[1].split(',')]
    ns = int(sys.argv[2]) if len(sys.argv) > 2 else 5
    bad = False
    for N in Ns:
        d = json.load(open(os.path.join(here, 'runs_v2', f'kz_N{N}.json')))
        boxes = d['boxes']
        idx = sorted(set(int(round(t * (len(boxes) - 1))) for t in [x / max(ns - 1, 1) for x in range(ns)]))
        worst = 0.0
        for bi in idx:
            h1, h2 = Fraction(boxes[bi][0]), Fraction(boxes[bi][1])
            hm = (h1 + h2) / 2
            h = arb(hm.numerator) / hm.denominator
            hbarN = mp.findroot(lambda x: (x - 1) ** N * (1 + N * x) - 1, (mp.mpf('1.0001'), mp.mpf('1.99999')), solver='illinois')
            if mp.mpf(hm.numerator) / hm.denominator <= hbarN:
                continue
            e, mn = check(N, h)
            worst = max(worst, e)
            if not (e < 1e-60 and mn > 0):
                bad = True
        print(f"N={N}: full-identity relative error at {len(idx)} sampled boxes <= {worst:.1e}", flush=True)
    sys.exit(1 if bad else 0)
