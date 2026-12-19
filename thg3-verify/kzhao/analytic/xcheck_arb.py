"""Independent cross-check of the polynomial sign certificates of pn2cert.py and s1bern.py.

It does not use bern.py or sympy.  Input: the plain-data dump written by those scripts with XDUMP=file
(each entry: name, variable names, box [(lo,hi)] as exact rationals, wanted sign +1/-1, terms (monomial, rational)).
Method: Arb ball arithmetic (python-flint) with adaptive bisection.  On a sub-box every variable is an arb ball
containing its interval; every monomial is enclosed by products of powers of these balls, and the sum encloses the
polynomial.  A sub-box is settled when the enclosure has the wanted strict sign; otherwise it is bisected along its
widest (relative) side.  The claim is confirmed when every leaf is settled.  A different method from Bernstein
enclosures, with a different trust base (Arb instead of exact Fractions), so agreement is evidence against an error
in bern.py or in its use.

Usage: python xcheck_arb.py DUMP [DUMP ...]   (exit 0 iff every entry is confirmed)
"""
if not __debug__: raise SystemExit('FAIL: refusing to run under python -O (this check relies on assert statements)')
import sys, pickle, time
from fractions import Fraction as Fr
import flint
flint.ctx.prec = 256

MAXLEAVES = 2_000_000


def ball(lo, hi):
    lo, hi = flint.arb(flint.fmpq(lo.numerator, lo.denominator)), flint.arb(flint.fmpq(hi.numerator, hi.denominator))
    return (lo + hi) / 2 + flint.arb(0, 1) * ((hi - lo) / 2).abs_upper()   # ball containing [lo,hi]


def check(entry):
    nm, names, box, want, terms = entry
    box = [(Fr(a), Fr(b)) for a, b in box]
    terms = [(m, flint.arb(flint.fmpq(Fr(c).numerator, Fr(c).denominator))) for m, c in terms]
    deg = [max(m[i] for m, _ in terms) for i in range(len(names))]
    width0 = [b - a for a, b in box]

    def enclose(bx):
        pw = []
        for i, (a, b) in enumerate(bx):
            x = ball(a, b)
            p = [flint.arb(1)]
            for _ in range(deg[i]):
                p.append(p[-1] * x)
            pw.append(p)
        s = flint.arb(0)
        for m, c in terms:
            t = c
            for i, e in enumerate(m):
                if e:
                    t = t * pw[i][e]
            s += t
        return s

    stack, leaves, t0, worst = [box], 0, time.time(), None
    while stack:
        bx = stack.pop()
        v = enclose(bx)
        ok = (v > 0) if want > 0 else (v < 0)
        if ok:
            leaves += 1
            edge = v.lower() if want > 0 else -v.upper()
            worst = edge if worst is None or edge < worst else worst
            continue
        mid_pt = [((a + b) / 2, (a + b) / 2) for a, b in bx]
        vm = enclose(mid_pt)
        if (vm < 0) if want > 0 else (vm > 0):
            print(f'{nm}: DISPROVED: wrong sign {vm.str(5)} at the point {[float(a) for a, _ in mid_pt]}')
            return False
        if leaves + len(stack) > MAXLEAVES:
            print(f'{nm}: NOT confirmed (leaf cap {MAXLEAVES} reached)')
            return False
        i = max(range(len(bx)), key=lambda j: (bx[j][1] - bx[j][0]) / width0[j])
        a, b = bx[i]
        mid = (a + b) / 2
        for half in ((a, mid), (mid, b)):
            nb = list(bx); nb[i] = half; stack.append(nb)
    sgn = '>' if want > 0 else '<'
    print(f'{nm}: sign {sgn} 0 CONFIRMED in Arb on {leaves} boxes over {dict(zip(names, [(float(a), float(b)) for a, b in box]))}; '
          f'min |value| bound {flint.arb(worst).str(5)}; {time.time() - t0:.0f}s', flush=True)
    return True


ok = True
for fn in sys.argv[1:]:
    for entry in pickle.load(open(fn, 'rb')):
        ok = check(entry) and ok
print('ARB CROSS-CHECK CONFIRMED' if ok else 'FAIL: Arb cross-check not confirmed')
sys.exit(0 if ok else 1)
