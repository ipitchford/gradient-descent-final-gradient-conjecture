"""kappa-deformed Zhao certificates for (T) on the tie curve (NOTE Part XI).

Interval mode on [0,l] (translation invariant), anchor multipliers lam_ij = u_j (i>j), d_j (i<j), with
  P_a := u_a - k h sum_{j<=a} u_j = q (h(a+1)-1),     R_b := d_b + k h sum_{j>b} d_j = q (h(l-b)+1),   q = 1-kh.
(Lemma K1: with these, the Gram output of sum lam_ij 2C^k_ij is diagonal.)  Division-free recursions below,
valid for every k including 0.  Outputs (Lemma K2):
  F_s = 2[U_{s-1} + D_{s+1} - (l-s) u_s - s d_s]
  G_s = 2h(l-s)u_s - [(l-s)u_s + s d_s + U_{s-1} + D_{s+1}]/(1-k)
        - k h^2 [(l-s) U_s + (s+1) D_{s+1}]/(1-k) + 2 k h [D_{s+1} + (l-s) u_s]/(1-k)
with U_s = sum_{j<=s} u_j, D_s = sum_{j>=s} d_j.  Works for float, mpmath or arb scalars.
"""
if not __debug__: raise SystemExit('FAIL: refusing to run under python -O (this check relies on assert statements)')


def anchors(l, h, k):
    q = 1 - k * h
    u, U = [], []
    Uprev = h * 0
    for a in range(l):                       # u_0..u_{l-1}
        # q U_a = U_{a-1} + q(h(a+1)-1)  and  u_a = U_a - U_{a-1}; division-free form:
        # u_a = P_a + k h U_a with U_a = U_{a-1} + u_a  =>  u_a (1 - k h) = P_a + k h U_{a-1}
        # => u_a = (P_a + k h U_{a-1}) / q ; P_a = q(h(a+1)-1)  =>  u_a = (h(a+1)-1) + k h U_{a-1} / q
        ua = (h * (a + 1) - 1) + k * h * Uprev / q
        u.append(ua)
        Uprev = Uprev + ua
        U.append(Uprev)
    d = [None] * (l + 1)
    Dnext = h * 0
    for b in range(l, 0, -1):                 # d_l..d_1
        db = q * (h * (l - b) + 1) - k * h * Dnext
        d[b] = db
        Dnext = Dnext + db
    return u, d


def outputs(l, h, k):
    """(F_s, G_s) for s = 0..l of the mode on [0,l]."""
    u, d = anchors(l, h, k)
    zero = h * 0
    U = [zero] * (l + 1)                      # U[s] = sum_{j<=s} u_j  (u_l := 0)
    acc = zero
    for s in range(l + 1):
        acc = acc + (u[s] if s < l else zero)
        U[s] = acc
    D = [zero] * (l + 2)                      # D[s] = sum_{j>=s} d_j  (d_0 := 0)
    acc = zero
    for s in range(l, -1, -1):
        acc = acc + (d[s] if s >= 1 else zero)
        D[s] = acc
    F, G = [], []
    for s in range(l + 1):
        us = u[s] if s < l else zero
        ds = d[s] if s >= 1 else zero
        Um1 = U[s - 1] if s >= 1 else zero
        F.append(2 * (Um1 + D[s + 1] - (l - s) * us - s * ds))
        G.append(2 * h * (l - s) * us
                 - ((l - s) * us + s * ds + Um1 + D[s + 1]) / (1 - k)
                 - k * h * h * ((l - s) * U[s] + (s + 1) * D[s + 1]) / (1 - k)
                 + 2 * k * h * (D[s + 1] + (l - s) * us) / (1 - k))
    return F, G


def weights(N, h, k, cq):
    """Forward block-triangular solve.  Unknowns: p_a (mode [a,N]), w_i (mode [i,i+1]).
    Equations at position t: f_t and diag_t.  Uses positions 0..N-2 (both) and f_{N-1}.
    Returns p, w and the three leftover residuals (diag_{N-1}, f_N, diag_N)."""
    tf = [2 * (h * 0 + 1)] * N + [-2 * N * (h * 0 + 1)]
    tg = [1 - h] * N + [-cq]
    tail = {a: outputs(N - a, h, k) for a in range(N)}
    unit = outputs(1, h, k)
    p, w = [], []
    resid = None
    for t in range(N + 1):
        rf, rg = tf[t], tg[t]
        for a, pa in enumerate(p):
            F, G = tail[a]
            rf = rf - pa * F[t - a]
            rg = rg - pa * G[t - a]
        if t >= 1 and len(w) >= t:
            rf = rf - w[t - 1] * unit[0][1]
            rg = rg - w[t - 1] * unit[1][1]
        if t <= N - 2:
            F, G = tail[t]
            a11, a12, a21, a22 = F[0], unit[0][0], G[0], unit[1][0]
            det = a11 * a22 - a12 * a21
            p.append((rf * a22 - a12 * rg) / det)
            w.append((a11 * rg - a21 * rf) / det)
        elif t == N - 1:
            F, G = tail[t]
            pt = rf / F[0]
            p.append(pt)
            resid = [rg - pt * G[0]]
        else:
            resid += [rf, rg]
    return p, w, resid
