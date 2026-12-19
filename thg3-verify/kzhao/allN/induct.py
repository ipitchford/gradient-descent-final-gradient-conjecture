"""Closed form (pclosed) for every N, by exact induction (review item M2).

The reduced triangular system is equivalent (kernel identity, stepA3) to the rows
    ell(t_j) . m_j = Zt_j ,  j = 0..N-2,   m_j = (sum_{a<=j} p_a, sum (j-a) p_a, sum q^{-(j-a)} p_a),
with ell(t) = (t(lam+q), t lam, -t), lam = q(T-1)/t + 1 - q^2, T = q^t, t_j = N-j, and the moments
linked by m_{j-1} = prev(m_j, p_j).  The empty moment m_{-1} = 0 and Zt_{-1} = 0 make a virtual row -1.
Checks, all exact (sympy, symbolic t and T = q^t, free symbols for the Zt):
 (1) four consecutive rows i..i-3 imply det[A|b] = 0 with no invertibility assumption (cofactor expansion);
 (2) det[A|b] = L(t) [ Pi(t) p_i - Pi(t+1) p_{i-1} - Phi(t) sum_m w_m Zt_{i-m} ] identically, L explicit;
 (3) the right-hand side of (pclosed) has exactly these increments, for every i >= 2;
 (4) base cases i = 0, 1: the first two rows give S_0, S_1 equal to (pclosed);
 (5) L and every denominator are products of q, t+k, e(t+k) and B(t+k), all nonzero on the band.
Hence S_i = (pclosed) for 0 <= i <= N-2 by induction, for every N."""
if not __debug__: raise SystemExit('FAIL: refusing to run under python -O (this check relies on assert statements)')
import sympy as sp, pickle, os, sys
here = os.path.dirname(os.path.abspath(__file__))
q, t, T = sp.symbols('q t Q', positive=True)
beta = pickle.load(open(os.path.join(here, 'beta.pkl'), 'rb'))['beta']
w = pickle.load(open(os.path.join(here, '..', 'tail', 'incr.pkl'), 'rb'))['w']
z = sp.symbols('z0:4'); p = sp.symbols('p0:3'); M = sp.symbols('M0 M1 MX')
ee = lambda m: T*q**m - 1 - (t+m)*(q-1)
def Bt(tt, TT):
    return (TT*q**4*tt**2-2*TT*q**3*tt-2*TT*q**3-TT*q**2*tt**2-4*TT*q**2*tt-4*TT*q**2+q**4*tt**3+3*q**4*tt**2+2*q**4*tt
            +2*q**3*tt**2+5*q**3*tt+2*q**3-2*q**2*tt**3-6*q**2*tt**2+4*q**2-2*q*tt**2-3*q*tt+tt**3+3*tt**2+2*tt)
Pi = lambda k: (T*q**k)**-2*ee(k)*ee(k+1)*ee(k+2)*ee(k+3)/Bt(t+k, T*q**k)
Phi = ee(1)*ee(2)*ee(3)/(T**2*q**2*Bt(t, T)*Bt(t+1, q*T))
def ell(tt, TT):
    lam = q*(TT-1)/tt + 1 - q**2; return (tt*(lam+q), tt*lam, -tt)
def prev(m, pp):
    a0, a1, ax = m; b0 = a0-pp; b1 = a1-b0; bx = q*(ax-pp); return (b0, b1, bx)
dot = lambda l, m: sum(x*y for x, y in zip(l, m))
sh = lambda e, k: e.subs({t: t+k, T: q**k*T}, simultaneous=True)

# (1) four rows i, i-1, i-2, i-3 (row k has t+k); moments from m_i = M via prev with p_i, p_{i-1}, p_{i-2}
ms = [tuple(M)]
for k in range(3): ms.append(prev(ms[-1], p[k]))
rows = [sp.expand(dot(ell(t+k, T*q**k), ms[k]) - z[k]) for k in range(4)]
A = sp.Matrix([[sp.diff(r, v) for v in M] for r in rows])
c = sp.Matrix([sp.expand(r - sum(sp.diff(r, v)*v for v in M)) for r in rows])
for r in rows: assert all(sp.diff(sp.diff(r, u), v) == 0 for u in M for v in M)   # rows linear in M
D = sp.Matrix.hstack(A, c).det(method='berkowitz')
cof = [sp.Matrix.hstack(A, c).cofactor(k, 3) for k in range(4)]
assert sp.expand(sp.together(D - sum(cof[k]*rows[k] for k in range(4)))) == 0
print('(1) det[A|b] = sum_k cofactor_k * row_k identically: four rows imply det = 0 (no invertibility used)')

# (2) det = L(t) [Pi(t) p_i - Pi(t+1) p_{i-1} - Phi sum w_m z_m]
Dn = sp.together(D)
assert sp.simplify(sp.diff(D, p[2])) == 0
L = sp.factor(sp.cancel(sp.diff(D, p[0]) / Pi(0)))
assert sp.simplify(sp.diff(D, p[1]) + L*Pi(1)) == 0
for m in range(4): assert sp.simplify(sp.diff(D, z[m]) + L*Phi*w[m]) == 0
assert sp.simplify(D - L*(Pi(0)*p[0] - Pi(1)*p[1] - Phi*sum(w[m]*z[m] for m in range(4)))) == 0
print('(2) det[A|b] = L(t)*[Pi(t)p_i - Pi(t+1)p_{i-1} - Phi sum w_m Zt_{i-m}],  L =', L)

# (3) increments of the closed form: CF_i - CF_{i-1} with t = t_i, Zt_{i-m} = z_m, Y = Zt/t
CF_i = sum(beta[m]*z[m]/(t+m) for m in range(3))
CF_im1 = sum(sh(beta[m], 1)*z[m+1]/(t+1+m) for m in range(3))
geo = (q-1)**4/q * T**-2*q**-6 * z[3]          # the new term q^{-2(N-(i-3))} Zt_{i-3}; zero at i=2 since Zt_{-1}=0
inc = sp.cancel(sp.together(CF_i - CF_im1 + geo - Phi*sum(w[m]*z[m] for m in range(4))))
assert inc == 0
bad = sp.cancel(sp.together(CF_i*(1+1/(t+7)) - CF_im1 + geo - Phi*sum(w[m]*z[m] for m in range(4))))
assert bad != 0   # negative control: a perturbed closed form fails the same identity
print('(3) closed-form increments equal Phi sum w_m Zt_{i-m} identically (valid for i >= 2)')

# (4) base cases.  Row 0 (t_0 = N): ell(N).m_0 = Zt_0 with m_0 = (p_0, 0, p_0).
#     Row 1 (t_1 = N-1 =: t): ell(t).m_1 = Zt_1, m_1 = (p_0+p_1, p_0, p_1 + p_0/q).
P0, P1, Z0, Z1 = sp.symbols('P0 P1 Z0 Z1')
row0 = dot(ell(t+1, q*T), (P0, 0, P0)) - Z0
row1 = dot(ell(t, T), (P0+P1, P0, P1+P0/q)) - Z1
sol = sp.solve([row0, row1], [P0, P1], dict=True)[0]
S0 = sp.together(sh(Pi(0), 1)*sol[P0]); CF0 = sh(beta[0], 1)*Z0/(t+1)
S1 = sp.together(Pi(0)*sol[P1]);         CF1 = beta[0]*Z1/t + beta[1]*Z0/(t+1)
assert sp.cancel(sp.together(S0 - CF0)) == 0
assert sp.cancel(sp.together(S1 - CF1)) == 0
den0 = sp.factor(sp.fraction(sp.together(row0.coeff(P0)))[0])
assert sp.cancel(sp.together(S1 - CF1 - beta[1]*Z0/(t+1)/7)) != 0   # control
print('(4) base cases S_0, S_1 equal (pclosed) identically; diagonal of row 0 =', den0)

# (5) every factor of L and of the denominators of beta_m, w_m is one of the named nonzero factors
named = {'q': q, 'q-1': q-1, 'Q': T}
for k in range(-1, 5): named[f't+{k}'] = t+k
for k in range(0, 5): named[f'e(t+{k})'] = sp.expand(ee(k))
for k in range(0, 3): named[f'B(t+{k})'] = sp.expand(Bt(t+k, T*q**k))
def ident(f):
    for nm, g in named.items():
        if sp.expand(f-g) == 0 or sp.expand(f+g) == 0: return nm
    return None
used = set()
for e in [L] + list(beta) + list(w):
    nu, de = sp.fraction(sp.factor(e))
    parts = [de] + ([nu] if e is L else [])
    for part in parts:
        for f, _ in sp.factor_list(part)[1]:
            nm = ident(f); assert nm is not None, f; used.add(nm)
print('(5) all factors of L and of the denominators of beta_m, w_m are among:', sorted(used))
print('    nonzero on the band: q>1; T>0; t+k>0; e(m)>0 for m>=2; B(t)>0 for 1<=t<=N (Prop. B);')
print('    used at t=t_i, 2<=i<=N-2, i.e. 2<=t<=N-2, so B(t), B(t+1) and e(t+k), k>=0, are covered')
print('INDUCT: closed form (pclosed) holds for 0 <= i <= N-2, for every N  [ALL ASSERTED]')
