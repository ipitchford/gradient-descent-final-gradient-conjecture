"""w-step, exact form (replaces the crossing-lemma route).  From the local formula (wloc.pkl) and the telescoped
closed form of S_i (beta.pkl, eq. (8)) build W_{i-1} as an exact function of t=N-i in the basis {1, X=q^{-2N}, P=rho^{N+1-t}},
then prove (asserting every identity):
  W * common/(q-r) = rho^{N-t} Khat(t) - Mhat(t)      common = h^2 q^4 (q+1)(h+q-1) e(t+1) e(t+2) > 0,  r=h-1,
  Khat = (q+1) q^4 y^2,  y = 1 + (h+eps) e(t+1)/(eps^2 (t+1)),           [after dividing by eps^4 (t+1)^2]
  Mhat = h q^4 (1+r q) mu,   mu = mu_1 + N mu_N + X Q^2/eps^2,
  mu = A0 + A1 k + q^-2 J(k),  k=N-t-1,  J(k) = (q^{-2k}-1+2kL)/eps^2,  A1 = A1r + 2/eps - 2 L q^-2/eps^2,
  q^2 mu(t-1) - mu(t) = N d1(t) + d0(t)   (X cancels).
Writes wblocks_fix.pkl = {A0, A1r, d1, d0, e1=d0+t d1}."""
if not __debug__: raise SystemExit('FAIL: refusing to run under python -O (this check relies on assert statements)')
import sys, pickle, time; sys.path.insert(0,'..')
import sympy as sp
T0=time.time()
q,t,Q,h=sp.symbols('q t Q h',positive=True)
N,X,P=sp.symbols('N X P',positive=True)
beta=pickle.load(open('../allN/beta.pkl','rb'))['beta']
coef=pickle.load(open('../allN/wloc.pkl','rb'))['coef']
def sub(e):
    e=sp.sympify(e); return e.xreplace({x:{'q':q,'t':t,'h':h,'T':Q,'Q':Q}[x.name] for x in e.free_symbols})
z0,z1,z2=sp.symbols('z0 z1 z2')
rho=1/(h-1)**2; kap2=(q-1)**2/h**2
a_=1+q+h*q; b_=h*(1+q); c_=(1-h+q)
# forcing Z_j = (kap2/2q)[a + b j - c rho^{j+1}], evaluated at j = N-t-m  (rho^{N-t-m+1} = P rho^{-m})
Zm=lambda m: kap2/(2*q)*(a_+b_*(N-t-m)-c_*P*rho**(-m))
# I_i = (q-1)^4/q sum_{j=0}^{M} q^{-2(N-j)} Z_j,  M = N-t-3.  Write X*g^{M+1} = C0 := Q^-2 q^-4 (g = q^2).
g=q**2; C0=Q**-2*q**-4; M1=N-t-2                               # M1 = M+1
Xs0=(C0-X)/(g-1)                                             # X * sum_{j<=M} g^j
Xs1=(M1*C0*(g-1)-g*(C0-X))/(g-1)**2                           # X * sum_{j<=M} j g^j
gr=q**2*rho
Xs2=(C0*P*rho**(-3)-X)/(gr-1)                                # X * sum_{j<=M} (q^2 rho)^j   [rho^{M+1}=P rho^-3]
# unit checks of the closed sums against explicit sums (small M, generic g, R)
gg,RR=sp.symbols('gg RR')
for Mv in range(5):
    assert sp.cancel(sum(gg**j for j in range(Mv+1))-(gg**(Mv+1)-1)/(gg-1))==0
    assert sp.cancel(sum(j*gg**j for j in range(Mv+1))-((Mv+1)*gg**(Mv+1)*(gg-1)-gg*(gg**(Mv+1)-1))/(gg-1)**2)==0
# The closed sums are used for M = N-t-3 >= -2.  At M=-2 (t=N-1) the formal sum equals minus the j=-1 term,
# and Z_{-1} = (kap2/2q)(a - b - c) = 0 identically, so the closed form is exact there too:
assert sp.expand(a_-b_-c_)==0
I=(q-1)**4/q*kap2/(2*q)*(a_*Xs0+b_*Xs1-c_*rho*Xs2)
S=I+sum(sub(beta[m])*Zm(m)/(t+m) for m in range(3))
kapW=2*q**2*(t+1)**2*(1-h+q)*Q**2/((q-1)**2*(Q*q-1-(t+1)*(q-1))*(Q*q**2-1-(t+2)*(q-1)))
W=sub(coef['C'])+sum(sub(coef[z])*Zm(m) for m,z in enumerate((z0,z1,z2)))-kapW*S
# W is affine in P and in X (structural): extract coefficients
WP=sp.factor(sp.cancel(sp.diff(W,P))); assert not WP.has(P)
WnoP=W-P*WP
WX=sp.factor(sp.cancel(sp.diff(WnoP,X))); assert not WX.has(X)
W1=sp.factor(sp.cancel(sp.together(WnoP-X*WX))); assert not (W1.has(X) or W1.has(P))
print(f'parts extracted ({time.time()-T0:.0f}s)',flush=True)
ep=q-1; r=h-1
e=lambda m: Q*q**m-1-(t+m)*(q-1)
common=h**2*q**4*(q+1)*(h+q-1)*e(1)*e(2)
# K side
Kcal=sp.cancel(rho*WP*common/(q-r))
y=1+(h+ep)*e(1)/(ep**2*(t+1))
assert sp.cancel(Kcal-ep**4*(t+1)**2*(q+1)*q**4*y**2)==0
print('K identity: rho*WP*common/(q-r) = eps^4 (t+1)^2 (q+1) q^4 y^2   OK',flush=True)
# M side
Mcal=sp.cancel(-(W1+X*WX)*common/(q-r))
mu=sp.cancel(Mcal/(h*q**4*(1+r*q)*ep**4*(t+1)**2))
muX=sp.cancel(sp.diff(mu,X)); assert sp.cancel(muX-Q**2/ep**2)==0
mu0X=sp.cancel(mu-X*muX)
muN=sp.cancel(sp.diff(mu0X,N)); assert not muN.has(N)
mu1=sp.cancel(mu0X-N*muN); assert not mu1.has(N)
print('M identity: mu = mu_1 + N mu_N + X Q^2/eps^2   OK',flush=True)
A0=sp.factor(sp.cancel(mu1+(t+1)*muN+q**-2/ep**2))
A1r=sp.factor(sp.cancel(muN-2/ep))
# symbolic check of mu = A0 + A1 k + q^-2 J(k) with L free and q^{-2k} = X Q^2 q^2
L,k=sp.symbols('L k')
J=(X*Q**2*q**2-1+2*k*L)/ep**2
A1=A1r+2/ep-2*L*q**-2/ep**2
assert sp.cancel((A0+A1*k+q**-2*J).subs(k,N-t-1)-mu)==0
sh=lambda f: f.subs({t:t-1,Q:Q/q},simultaneous=True)
d1=sp.factor(sp.cancel(q**2*sh(muN)-muN))
d0=sp.factor(sp.cancel(q**2*sh(mu1)-mu1))
assert sp.cancel(q**2*sh(mu)-mu-(N*d1+d0))==0
e1=sp.factor(sp.cancel(d0+t*d1))
print('mu = A0 + A1 k + q^-2 J(k) and q^2 mu(t-1) - mu(t) = N d1 + d0   OK',flush=True)
eps=sp.Symbol('epsilon',positive=True)
for nm,f in [('A0',A0),('A1r',A1r),('d1',d1),('e1',e1),('d0',d0)]:
    s_=sp.series(f.subs(Q,(1+eps)**t).subs(q,1+eps),eps,0,1).removeO()
    print(f'  {nm} -> ',sp.factor(sp.simplify(sp.expand_func(s_.coeff(eps,0)))),'   [1/eps part:',sp.simplify(s_.coeff(eps,-1)),']',flush=True)
pickle.dump({'A0':A0,'A1r':A1r,'d1':d1,'d0':d0,'e1':e1,'mu1':mu1,'muN':muN},open('wblocks_fix.pkl','wb'))
print(f'wblocks_fix.pkl written ({time.time()-T0:.0f}s)')
