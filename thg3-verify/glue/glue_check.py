"""Exact (sympy) checks of the analytic glue of the paper, Sections 2-4.  Gradients are scalars: every identity
below is a quadratic-form identity, and a quadratic-form identity in scalar gradients that holds for symbolic
N-independent coefficients is checked here for N = 1..6 (the paper's proofs are for general N; these checks guard
against algebra slips).  Exits nonzero on any failure.
  (1) kappa-relaxation:  C^kappa_ij - C_ij = |kappa| ||dx - dg||^2 / (2(1+|kappa|))  for kappa < 0.
  (2) reduction (T) => (S_eta):  Phi - (eta^2 h/2) T_c - eta(eta s - 1)(f_N - |g_N|^2/2) - sum_i eta^2 h * star_i == 0,
      with c = (eta^-2 - 1 - N h)/h, star_i = <g_i,x_i> - f_i - g_i^2/2 (>= 0), x* = 0, f* = 0.
  (3) rescaling lemma: LHS_h(f,g) = L' LHS_{h'}(f/L', g/L') + (1-1/L') sum_{i<N}(g_i^2 - g_N^2)   (h' = L' h),
      and g_k^2 - g_{k+1}^2 = (2/h)(C_{k,k+1}+C_{k+1,k}) + (2/h-1)(g_k-g_{k+1})^2 on a step-h trajectory.
  (4) (S_eta) => |g_N| <= eta R: the three lower bounds sum to |g_N|^2/2 exactly.
"""
if not __debug__: raise SystemExit('FAIL: refusing to run under python -O (this check relies on assert statements)')
import sympy as sp, sys
ok = True
def check(name, expr):
    global ok
    z = sp.simplify(sp.expand(expr)) == 0
    print(('PASS ' if z else 'FAIL ') + name); ok &= z

# (1)
k = sp.symbols('k', positive=True); fi, fj, gi, gj, xi, xj = sp.symbols('f_i f_j g_i g_j x_i x_j')
kap = -k; dx, dg = xi - xj, gi - gj
Ck = fi - fj - gj*dx - (dg**2 + kap*dx**2 - 2*kap*dg*dx) / (2*(1 - kap))
C = fi - fj - gj*dx - dg**2/2
check('(1) C^kappa - C = |kappa|(dx-dg)^2/(2(1+|kappa|))', Ck - C - k*(dx - dg)**2/(2*(1 + k)))

h, eta, Lp = sp.symbols('h eta Lp', positive=True)
for N in range(1, 7):
    g = sp.symbols(f'g0:{N+1}'); f = sp.symbols(f'f0:{N+1}'); x0 = sp.Symbol('x0')
    x = [x0]
    for i in range(N): x.append(x[-1] - h*g[i])
    s = 1 + N*h
    # (2)
    c = (eta**-2 - 1 - N*h)/h
    T = 2*sum(f[i] - f[N] for i in range(N)) + (1 - h)*sum(g[i]**2 for i in range(N)) - c*g[N]**2
    Phi = eta**2/2*x[0]**2 - eta**2/2*x[N]**2 - (1 - eta)/2*g[N]**2 - eta*(1 - eta)*f[N]
    star = sum(g[i]*x[i] - f[i] - g[i]**2/2 for i in range(N))
    check(f'(2) reduction identity, N={N}', Phi - eta**2*h/2*T - eta*(eta*s - 1)*(f[N] - g[N]**2/2) - eta**2*h*star)
    # (3)
    hp = Lp*h
    LHS = lambda hh, ff, gg: 2*sum(ff[i] - ff[N] for i in range(N)) + (1 - hh)*sum(gg[i]**2 for i in range(N)) - N*(1 + N*hh)*gg[N]**2
    check(f'(3a) rescaling identity, N={N}',
          LHS(h, f, g) - Lp*LHS(hp, [fi_/Lp for fi_ in f], [gi_/Lp for gi_ in g]) - (1 - 1/Lp)*sum(g[i]**2 - g[N]**2 for i in range(N)))
    if N == 1:
        Cij = lambda i, j: f[i] - f[j] - g[j]*(x[i] - x[j]) - (g[i] - g[j])**2/2
        check('(3b) monotone gradient identity', g[0]**2 - g[1]**2 - (2/h)*(Cij(0, 1) + Cij(1, 0)) - (2/h - 1)*(g[0] - g[1])**2)
# (4)
gN = sp.Symbol('gN')
check('(4) (S_eta) lower bounds sum to |g_N|^2/2', (1 - eta)/2*gN**2 + eta**2/2*gN**2 + eta*(1 - eta)*gN**2/2 - gN**2/2)
print('GLUE: all identities PASS' if ok else 'GLUE: FAILURES'); sys.exit(0 if ok else 1)
