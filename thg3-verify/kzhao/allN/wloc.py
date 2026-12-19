"""XII.18 (w_i): local formula  W_{i-1} = w_{i-1} F0u = A0*Zi + A1*Z(i-1) + A2*Z(i-2) + B0*p_i + B1*p_{i-1} + C.
Moments at row i: m=(M0,M1,MX)=(sum p_a, sum (i-a)p_a, sum q^{a-i}p_a); Ztilde_j = ell_j . m_j  (ell_j = t_j(lam+q, lam, -1)).
m_{i-1} = Pinv(m_i - e p_i),  e=(1,0,1),  P: M0+=p, M1+=M0_prev, MX = MX_prev/q + p.
W_{i-1} = (H(t).m_i - 2 G0u + F0u (1-h))/(G0u+G1u)   (row-i f/g combination eliminating w_i; checked numerically)."""
if not __debug__: raise SystemExit('FAIL: refusing to run under python -O (this check relies on assert statements)')
import sys; sys.path.insert(0,'..')
exec(open('stepA.py').read().split('# numeric validation')[0])
import sympy as sp, pickle
T=sp.Symbol('T',positive=True)
z0,z1,z2,p0,p1=sp.symbols('z0 z1 z2 p0 p1')
M0,M1,MX=sp.symbols('M0 M1 MX')
def ell(tt,TT):
    lam=q*(TT-1)/tt+1-q**2
    return (tt*(lam+q), tt*lam, -tt)
def prev(m,pp):   # m_{j-1} from m_j and p_j
    a0,a1,ax=m; b0=a0-pp; b1=a1-b0; bx=q*(ax-pp); return (b0,b1,bx)
m0=(M0,M1,MX); mm1=prev(m0,p0); mm2=prev(mm1,p1)
dot=lambda l,m: sum(x*y for x,y in zip(l,m))
eqs=[sp.Eq(dot(ell(t,T),m0),z0), sp.Eq(dot(ell(t+1,q*T),mm1),z1), sp.Eq(dot(ell(t+2,q*q*T),mm2),z2)]
sol=sp.solve(eqs,[M0,M1,MX],dict=True)[0]
F0u,G0u=FG(1,0,1,q); F1u,G1u=FG(1,1,q,1)
X=sp.Symbol('X')
Fk,Gk=FG(s+t,s,S,T)
Hk=sp.expand(sp.together(G0u*Fk-F0u*Gk))
# basis coefficients of H in (1, s, q^-s)
Hn,Hd=sp.fraction(sp.together(Hk.subs(S,1/X)))
Pn=sp.Poly(sp.expand(Hn),s,X)
hc={kk:sp.cancel(v/Hd) for kk,v in zip(Pn.monoms(),Pn.coeffs())}
Hm=hc.get((0,0),0)*M0+hc.get((1,0),0)*M1+hc.get((0,1),0)*MX
W=sp.together((Hm.subs(sol)-2*G0u+F0u*(1-h))/(G0u+G1u))
Wn,Wd=sp.fraction(W)
coef={}
for v in [z0,z1,z2,p0,p1]:
    coef[v]=sp.factor(sp.cancel(sp.diff(Wn,v)/Wd))
coef['C']=sp.factor(sp.cancel(Wn.subs({z0:0,z1:0,z2:0,p0:0,p1:0})/Wd))
for kk,v in coef.items(): print(kk,':',v); print()
# ---- exact assertions of the claimed coefficient forms (Sol review 10, finding 1) ----
ee_=lambda m: T*q**m-1-(t+m)*(q-1)
Bt_=(T*q**4*t**2-2*T*q**3*t-2*T*q**3-T*q**2*t**2-4*T*q**2*t-4*T*q**2+q**4*t**3+3*q**4*t**2+2*q**4*t+2*q**3*t**2+5*q**3*t+2*q**3-2*q**2*t**3-6*q**2*t**2+4*q**2-2*q*t**2-3*q*t+t**3+3*t**2+2*t)
assert coef[p1]==0, 'p_{i-1} coefficient'
A2=2*q**2*(t+1)**2*(1-h+q)*ee_(0)/((q-1)**2*Bt_)
assert sp.simplify(coef[z2]-A2)==0, 'A2 form'
kW=2*q**2*(t+1)**2*(1-h+q)*T**2/((q-1)**2*ee_(1)*ee_(2))
Pi_=T**-2*ee_(0)*ee_(1)*ee_(2)*ee_(3)/Bt_
assert sp.simplify(coef[p0]/Pi_+kW)==0, 'p_i coefficient = -kW*Pi (so the S_i = Pi p_i coefficient is -kW)'
assert sp.simplify(coef['C']-2*(h**2*q-h*q+h-q-1)/(h*(2-h)*(q+1)))==0, 'C form'
print('asserted: p_{i-1} coef = 0; A2 = 2q^2(t+1)^2(1-h+q)e(t)/((q-1)^2 B(t)); p_i coef = -kW*Pi (S_i coef -kW); C form')
# signs: A2, kW > 0 since q>1, 1-h+q = delta+eps > 0, e(m) > 0 (m>=1, eps>0), B(t) > 0 (XII.15/mellin_bounds)
pickle.dump({'coef':coef},open('wloc.pkl','wb'))
# ---- numeric check against the certified solver (N=73, tie, mid-band) ----
import mpmath as mp, kz
mp.mp.dps=60
import os
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'tieprobe.py')).read().split('for N in [73,151]')[0].split('import mpmath as mp, kz')[1])
Nv=73; a_,b_=hb(Nv),hb(Nv+1); hv=a_+(b_-a_)/2; ev,cq=tie(Nv,hv); kv=-ev/hv; qv=1+ev
pp,ww,_=kz.weights(Nv,hv,kv,cq)
Zt=lambda j: kv**2/(2*qv)*((1+qv+hv*qv)+hv*(1+qv)*j-(1-hv+qv)*(hv-1)**(-2*j-2)) if j>=0 else 0
fn={kk:sp.lambdify((q,h,t,T),v,'mpmath') for kk,v in coef.items()}
worst=0
for i in [1,2,3,10,40,Nv-3,Nv-2]:
    tv=Nv-i; Tv=qv**tv
    Wp=fn['C'](qv,hv,tv,Tv)+fn[z0](qv,hv,tv,Tv)*Zt(i)+fn[z1](qv,hv,tv,Tv)*Zt(i-1)+fn[z2](qv,hv,tv,Tv)*Zt(i-2)+fn[p0](qv,hv,tv,Tv)*pp[i]
    Ws=ww[i-1]*2*(1-hv+qv); worst=max(worst,abs(Wp/Ws-1))
print('local formula vs solver, rows 1..N-2: max rel err',mp.nstr(worst,3)); assert worst<mp.mpf(10)**-30
