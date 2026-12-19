"""Exact rational forms (in n, d=delta, R=r^{-n}) of the quantities in the p_{N-2} inequality (NOTE XII.11).
Lower bound for the sign-carrying part of p_{N-2} at eps in [0,E]:
  P(eps)/eps^4 >= sum_k a_k eps^k  - Rem(E),
interior: sum_j alpha_j q^{-(m+1)} + gamma_j q^{-m}, m=2(n-j), j=0..n-5 ; (1+e)^{-m} >= 1 - m e + C2 e^2 - C3 e^3.
boundary: sum_{m=0}^2 g_m(q) z_m(q)/(2+m), g_m = beta_m(2)/eps^4 (Taylor to e^2, remainder K_m e^3), z_m linear in e.
Tie upper bound: F(e) <= F0 + F1 e + F2p e^2/2."""
if not __debug__: raise SystemExit('FAIL: refusing to run under python -O (this check relies on assert statements)')
import sympy as sp, pickle
n,d,R,j,x,e=sp.symbols('n delta R j x epsilon')
r=1-d; h=2-d
M=n-5
def S(expr):
    """sum_{j=0}^{M} expr, expr polynomial in j times x^j-powers; returns closed form with x^n -> R^2."""
    expr=sp.expand(expr)
    tot=0
    for term in sp.Add.make_args(expr):
        tot+=sp.summation(term,(j,0,M))
    tot=sp.expand(sp.powsimp(sp.expand_power_exp(sp.expand(tot))))
    tot=tot.replace(lambda a: a.is_Pow and a.base==x and a.exp.has(n),
                    lambda a: R**(2*sp.Poly(a.exp,n).coeff_monomial(n))*x**(a.exp-sp.Poly(a.exp,n).coeff_monomial(n)*n))
    return tot
m=2*(n-j)
al=1+h*j+(h-1)*x**(j+1)
ga=(1+h)+h*j-x**(j+1)
gab=(1+h)+h*j+x**(j+1)
C1=lambda mm: mm; C2=lambda mm: mm*(mm+1)/2; C3=lambda mm: mm*(mm+1)*(mm+2)/6
T0=S(al+ga); T1=S(-(al*C1(m+1)+ga*C1(m))); T2=S(al*C2(m+1)+ga*C2(m)); T3=S(al*C3(m+1)+gab*C3(m))
print('interior sums done',flush=True)
# boundary g_m Taylor coefficients
q=1+e
P5=(q**3+2*q**2+3*q+4); Dn=(2*q**3-q**2+5*q+12)
g=[(q+2)*(q**2+2*q+3)*P5/(q**5*(q+1)*Dn),
   -3*e*(q**2+2*q+3)*P5/(q**7*Dn),
   2*P5*(q**5+2*q**4-4*q**2+4*q+6)/(q**9*(q+1)*Dn)]
gser=[[sp.nsimplify(sp.series(gm,e,0,3).removeO().coeff(e,k)) for k in range(3)] for gm in g]
print('g Taylor coeffs',gser)
A=(2+h)+(1+h)*e; B=2*h+h*e
zs=[];zabs=[]
for mm in range(3):
    jj=n-2-mm
    xp=R**2*(1-d)**(2+2*mm)        # x^{jj+1} = r^{-2(n-1-mm)} = R^2 r^{2+2mm}
    z=A+B*jj-(d+e)*xp
    zs.append(sp.expand(z)); zabs.append(sp.expand(A+B*jj+(d+e)*xp))
bpoly=sp.expand(sum((gser[mm][0]+gser[mm][1]*e+gser[mm][2]*e**2)*zs[mm]/(2+mm) for mm in range(3)))
a=[sp.expand((bpoly.coeff(e,k) if k<=3 else 0)) for k in range(4)]
xr=1/(1-d)**2
a=[a[0]+T0.subs(x,xr), a[1]+T1.subs(x,xr), a[2]+T2.subs(x,xr), a[3]-T3.subs(x,xr)]
# tie sums
i=sp.Symbol('i')
N=n
codd=h*(N-i+1); ceven=h*(N-i)+1      # k=2i-1, k=2i, i=1..N
Sp=lambda p: sp.expand(sp.summation(codd*(2*i-1)**p,(i,1,N))+sp.summation(ceven*(2*i)**p,(i,1,N)))
S0,S1,S2=Sp(0),Sp(1),Sp(2)
cq=(R**2-1-N*h)/h
F0=sp.expand(S0)-cq; F1=-S1; F2p=S2+S1
pickle.dump({'a':a,'zabs':zabs,'F0':F0,'F1':F1,'F2p':F2p,'gser':gser},open('sym.pkl','wb'))
print('saved')
