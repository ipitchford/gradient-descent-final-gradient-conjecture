"""XII.14 interval part: the two-point ("once <=0, stays <0") bound for the increment, for all t, all N>=73.
Variables: delta in (0,D0], sigma = eps/delta^2 in (0,SM], q = 1+sigma*delta^2, rho = (1-delta)^-2."""
if not __debug__: raise SystemExit('FAIL: refusing to run under python -O (this check relies on assert statements)')
import pickle, sympy as sp, itertools
from flint import arb, ctx
ctx.prec=120
M=pickle.load(open('mellin.pkl','rb'))
q,y,rho,A0,b=sp.symbols('q y rho A0 b',positive=True)
d,sg,u=sp.symbols('delta sigma u',nonnegative=True)
I=pickle.load(open('incr.pkl','rb')); t,Q=sp.symbols('t Q',positive=True)
# Phi's factors are B(t) and B(t+1)
taus=pickle.load(open('../allN/tau.pkl','rb'))['taus']
Bp=-I['w'][3]
Bt=sp.fraction(sp.factor(taus[0]))[1]/(Q**2*q); Bt1=sp.fraction(sp.factor(taus[3]))[1]/(Q**2*q**2)
assert sp.expand(Bt-Bp)==0 or sp.expand(Bt+Bp)==0, 'Bt vs B'
sB=1 if sp.expand(Bt-Bp)==0 else -1
B1=sp.expand(Bp.subs(t,t+1).subs(Q,Q*q))
assert sp.expand(Bt1-B1)==0 or sp.expand(Bt1+B1)==0, 'Bt1 vs B(t+1)'
sB1=1 if sp.expand(Bt1-B1)==0 else -1
print('Phi denominators: Bt = %+d B(t), Bt1 = %+d B(t+1)'%(sB,sB1))
D0=arb(147).log()/73; CE=arb(4); LAM0=arb('4.557')
SM=CE/LAM0                        # sigma <= C_E/lambda
EPSM=CE*D0/73                     # eps <= C_E lambda/N^2 = C_E delta/N
NUM=CE*D0                         # nu = N eps <= C_E delta
print('D0',D0.str(6),'sigma_max',SM.str(6),'eps_max',EPSM.str(6),'nu_max',NUM.str(6))
sub0={q:1+sg*d**2, rho:1/(1-d)**2}
def normpoly(expr, extra):
    """expr(d,sg,u) rational; returns (num poly with the monomial d^a sg^c removed, den poly, a, c)."""
    e=sp.together(sp.expand(expr.subs(extra).subs(sub0)))
    n_,dn=sp.fraction(e); P=sp.Poly(sp.expand(n_),d,sg,u); Dp=sp.Poly(sp.expand(dn),d,sg,u)
    a=min(m[0] for m in P.monoms()); c=min(m[1] for m in P.monoms())
    P=sp.Poly(sp.expand(sp.cancel(P.as_expr()/(d**a*sg**c))),d,sg,u)
    return P,Dp,a,c
def ev(P,box):
    D,S,U=box; tot=arb(0)
    for (i,j,k),c in P.terms():
        c=sp.Rational(c); tot+=arb(c.p)/c.q*D**i*S**j*U**k
    return tot
def rng(P,Dp,ulo,uhi,n=(24,12,8)):
    R_=lambda v: arb(sp.Rational(v).p)/sp.Rational(v).q
    ulo,uhi=R_(ulo),R_(uhi)
    lo=None;hi=None
    for i,j,k in itertools.product(range(n[0]),range(n[1]),range(n[2])):
        D=(D0*i/n[0]).union(D0*(i+1)/n[0]); S=(SM*j/n[1]).union(SM*(j+1)/n[1])
        U=(arb(ulo)+(arb(uhi)-arb(ulo))*k/n[2]).union(arb(ulo)+(arb(uhi)-arb(ulo))*(k+1)/n[2])
        dv=ev(Dp,(D,S,U)); assert dv>0, 'denominator sign'
        v=ev(P,(D,S,U))/dv
        lo=v.lower() if lo is None or v.lower()<lo else lo; hi=v.upper() if hi is None or v.upper()>hi else hi
    return lo,hi
gin=M['g_in']/A0; fout=M['f_out']
# g1: Y=(1-u d)/rho, u in [0,2/9]  (window x in [1-1/N,1], 1/N = delta/lambda <= delta*2/9)
P,Dp,a,c=normpoly(gin,{y:(1-u*d)/rho}); print('g1 monomial d^%d sg^%d'%(a,c)); assert (a,c)==(7,2)  # = eps^2 delta^3
g1lo,_=rng(P,Dp,0,sp.Rational(2,9)); print('g1_lo',g1lo.str(6))
# g2: Y=(1+u eps)/rho, u in [0,1]
P,Dp,a,c=normpoly(gin,{y:(1+u*(q-1))/rho}); assert (a,c)==(7,2); _,g2hi=rng(P,Dp,0,1); print('g2_hi',g2hi.str(6))
# f2: |f_out(1+u eps)| / (eps^2 delta^3)
P,Dp,a,c=normpoly(fout,{y:1+u*(q-1)}); print('f2 monomial d^%d sg^%d'%(a,c)); assert a>=7 and c>=2
P=sp.Poly(sp.expand(P.as_expr()*d**(a-7)*sg**(c-2)),d,sg,u); f2lo,f2hi=rng(P,Dp,0,1); f2=max(abs(f2lo),abs(f2hi)); print('f2_abs',f2.str(6))
# g3: Y = 1 - w d, w in [1/2,1]
P,Dp,a,c=normpoly(gin,{y:1-u*d}); assert (a,c)==(7,2); g3lo,_=rng(P,Dp,sp.Rational(1,2),1); print('g3_lo',g3lo.str(6))
# g_out(1+u eps) = A0*Ga + b*Gb
go=sp.expand(M['g_out']); Ga=go.coeff(A0,1); Gb=go.coeff(b,1); assert sp.expand(go-A0*Ga-b*Gb)==0
P,Dp,a,c=normpoly(Ga,{y:1+u*(q-1)}); print('Ga monomial d^%d sg^%d'%(a,c)); assert a>=10 and c>=5
P=sp.Poly(sp.expand(P.as_expr()*d**(a-10)*sg**(c-5)),d,sg,u); l_,h_=rng(P,Dp,0,1); ga=max(abs(l_),abs(h_)); print('|Ga|/eps^5 <=',ga.str(6))
P,Dp,a,c=normpoly(Gb,{y:1+u*(q-1)}); print('Gb monomial d^%d sg^%d'%(a,c)); assert a>=8 and c>=4
P=sp.Poly(sp.expand(P.as_expr()*d**(a-8)*sg**(c-4)),d,sg,u); l_,h_=rng(P,Dp,0,1); gb=max(abs(l_),abs(h_)); print('|Gb|/eps^4 <=',gb.str(6))
# ---- scalar conditions ----
XLO=LAM0*(2-D0)/(2+EPSM)          # X = cR^2/A0 >= lambda h/(1+q)
gam=(arb(72)/73)**73*(-NUM).exp()  # ((1-1/N)/q)^N
# good1 >= Ymin^(t0-1) (X-1) min g_in * int_W (x0-Y) dY,  int_W (x0-Y) dY = (eps/N + 1/(2N^2))/rho = (nu+1/2)/(rho N^2)
# bad2  <= x0^(t0-1) max k_- * int_R2 (x0-Y) dY = x0^(t0-1) max k_- * eps^2/(2 rho^2) = ... nu^2/(2 rho^2 N^2)
# condition (divide by A0 eps^2 delta^3 x0^(t0-1)/(rho N^2), use 1/rho<=1, r^6<=1):  gam (X-1) g1 (nu+1/2) > (nu^2/2)(g2 + X f2)
# LHS-RHS is increasing in X iff gam g1 (nu+1/2) > nu^2 f2/2, and decreasing in nu on [0,NUM] (checked via worst case nu=NUM below:
# LHS uses nu+1/2 >= 1/2 + 0 only through the factor; we bound LHS below with nu=0 and RHS above with nu=NUM)
condA_coef=gam*g1lo*arb('0.5')-NUM**2*f2/2
condA=gam*(XLO-1)*g1lo*arb('0.5')-NUM**2/2*(g2hi+XLO*f2)
print('X_lo',XLO.str(6),'gamma',gam.str(6),'condA coef of X',condA_coef.str(6),'condA at X_lo',condA.str(6))
N0=arb(73)
# ---- R4 vs W3 (s=1), every factor (Sol review 9, finding 4) ----
# good3 = int_{W3} Y^(t0-1) (Y-x0) g_in dY, W3=[1-delta,1-delta/2] subset (q/rho,1] (checked below):
#   Y^(t0-1) >= (1-delta)^(t0-1) >= (1-delta)^N  (t0-1<=N);  Y-x0 >= (1-delta)-q(1-delta)^2 = (1-delta)(delta-eps+eps*delta);
#   (1-delta)^N = 1/R >= 1/R_L = 1/(1+N h) >= 1/(1+2N)  (Lemma R(a));  |W3| = delta/2;  g_in >= A0 eps^2 delta^3 g3 = A0 sg^2 delta^7 g3.
#   => good3 >= A0 sg^2 delta^9 (1-delta)(1-sg delta+sg delta^2) g3 / (2(1+2N)).
# bad4 = int_1^q Y^(t0-1)(Y-x0)(-g_out)_+ dY <= q^(t0-1) (q-x0) eps max|g_out|;  q^(t0-1)<=q^N;  q-x0 = q(1-r^2) <= 2 delta q;
#   max|g_out| <= A0 eps^5 ga + b eps^4 gb = A0 sg^5 delta^10 ga + b sg^4 delta^8 gb.
#   => bad4/(A0 sg^2 delta^9) <= 2 q^(N+1) (sg^4 delta^4 ga + (b/A0) sg^3 delta^2 gb).
# Multiply by N; use b N/A0 <= 1 (A0 = a + bN, a>0), N/(2N+1) >= 73/147, 1-sg*delta+sg*delta^2 >= 1-SM*D0,
#   q^(N+1) <= e^(N eps)(1+eps) <= e^NUM (1+EPSM), and delta^4 N = lambda^4/N^3 <= (log(2N+1))^4/N^3 <= LD3
#   ((log(2N+1))^4/N^3 is decreasing: 8/((2N+1)log(2N+1)) < 3/N for N>=73).
LD3=arb(147).log()**4/arb(73)**3
# monotonicity used for LD3: d/dN log[(log(2N+1))^4/N^3] = 8/((2N+1)log(2N+1)) - 3/N < 0 iff 8N < 3(2N+1)log(2N+1),
# which holds for N>=73 because log(2N+1) >= log(147) > 4/3 (then 3(2N+1)log(2N+1) > 4(2N+1) > 8N).
assert arb(147).log() > arb(4)/3
lhsB=(1-D0)*(1-SM*D0)*g3lo*N0/(2*(2*N0+1))
rhsB=2*NUM.exp()*(1+EPSM)*(SM**4*LD3*ga+SM**3*D0**2*gb)
print('condB lhs',lhsB.str(6),'rhs',rhsB.str(6))
# ---- containments (finding 5) ----
# eps <= C_E delta/N < delta/(1-delta)  <=>  q(1-delta)^2 < 1-delta, i.e. q/rho < 1-delta: W3 subset (q/rho,1], and x0=q/rho<1.
cont1=CE/73<1
# W = [(1-1/N)/rho, 1/rho] lies in the g1 range u in [0,2/9]: 1/N <= 2 delta/9 <=> lambda >= 4.5 (Lemma R).
cont2=LAM0>arb('4.5')
# ---- B(t)>0 for 2<=t<=N (finding 2): the margin condBt>0 is asserted at the end ----
qq,yy,ee,uu=sp.symbols('q y epsilon u',positive=True)
assert sp.expand(M['b_in']-yy**3*(qq-1)**2*(2*qq+1)*(3*qq**2+2*qq+1)/(6*qq))==0, 'b_in form'
bo=sp.expand(sp.cancel(M['b_out'].subs({yy:1+uu*ee,qq:1+ee})/ee**2))      # |b_out| = eps^2 * |bo(u,eps)| on [1,q]
bon,bod=sp.fraction(sp.cancel(bo)); Pn=sp.Poly(bon,uu,ee); Pd=sp.Poly(bod,uu,ee)
def ev2(P,U,E):
    tot=arb(0)
    for (i,j),c in P.terms():
        c=sp.Rational(c); tot+=arb(c.p)/c.q*U**i*E**j
    return tot
BO=arb(0)
for k in range(40):
    U=(arb(k)/40).union(arb(k+1)/40); E=arb(0).union(EPSM)
    dv=ev2(Pd,U,E); assert dv>0
    v=abs(ev2(Pn,U,E)/dv); BO=v if v.upper()>BO.upper() else BO
BO=arb(BO.upper())
# inner = eps^2 (2q+1)(3q^2+2q+1)/(6q(t+3)) >= 3 eps^2/(q(t+3))   [(2q+1)(3q^2+2q+1) >= 18 for q>=1]
# |outer| <= int_1^q y^(t-1)|b_out| <= q^(t-1) * eps * eps^2 BO
# B(t)/(t)_4 > 0  <=  3/(q(t+3)) > eps BO q^(t-1)  <=  3 > BO * eps(t+3) * q^t,  eps(t+3) <= NUM(1+3/73), q^t <= e^NUM
condBt=arb(3)-BO*NUM*(1+arb(3)/73)*NUM.exp()
print('max|b_out|/eps^2 <=',BO.str(6),' B(t) margin',condBt.str(6))
res={'A: coef>0':condA_coef>0,'A: holds at X_lo':condA>0,'B':lhsB>rhsB,'B(t)>0':condBt>0,'eps<=0.01':EPSM<arb('0.01'),
     'containment eps<delta/(1-delta)':cont1,'W in g1 range':cont2}
print(res); assert all(res.values()); print('XII.15 two-point bound: all conditions CERTIFIED')
