"""Step A: symbolic derivation of the reduced equations from Lemmas K1/K2, for symbolic (s,t).
Kernel variables: q, h (kappa = (1-q)/h), S = q^s, T = q^t."""
if not __debug__: raise SystemExit('FAIL: refusing to run under python -O (this check relies on assert statements)')
import sympy as sp, sys
sys.path.insert(0,'..')
q,h=sp.symbols('q h',positive=True)
s,t=sp.symbols('s t',integer=True,nonnegative=True)
S,T=sp.symbols('S T',positive=True)   # q^s, q^t
k=(1-q)/h
def FG(l,ss,qs,qlms):
    """F,G of mode length l at position ss; qs=q^ss, qlms=q^(l-ss). Generic formulas valid 0<=ss<=l."""
    us=(h-1)-(1-k)*(1-1/qs)/k
    ds=q-(1-k)*q*(qlms-1)/k
    Um1=ss*(h-1)-(1-k)/k*(ss-(1-1/qs)/(1-1/q))
    Dp1=(l-ss)*q-(1-k)*q/k*((qlms-1)/(q-1)-(l-ss))
    Us=Um1+us
    F=2*(Um1+Dp1-(l-ss)*us-ss*ds)
    G=(2*h*(l-ss)*us-((l-ss)*us+ss*ds+Um1+Dp1)/(1-k)
       -k*h*h*((l-ss)*Us+(ss+1)*Dp1)/(1-k)+2*k*h*(Dp1+(l-ss)*us)/(1-k))
    return F,G
# numeric validation against kz.outputs
import mpmath as mp, kz
mp.mp.dps=40
hv=mp.mpf('1.83'); kv=mp.mpf('-0.07'); qv=1-kv*hv
for l in [1,2,5,9]:
    Fn,Gn=kz.outputs(l,hv,kv)
    for ss in range(l+1):
        Fs,Gs=FG(l,ss,qv**ss,qv**(l-ss))
        sub={q:qv,h:hv}
        assert abs(sp.N(Fs.subs(sub),40)-Fn[ss])<1e-30 and abs(sp.N(Gs.subs(sub),40)-Gn[ss])<1e-30, (l,ss)
print('closed-form F,G match kz.outputs for l in {1,2,5,9}, all s')
F0u,G0u=FG(1,0,1,q); F1u,G1u=FG(1,1,q,1)
Fk,Gk=FG(s+t,s,S,T)                    # long mode at offset s, distance t to right end
Fk1,Gk1=FG(s-1+t+1,s-1,S/q,T*q)        # offset s-1, distance t+1
Gred=sp.together((G0u*Fk-F0u*Gk)+(G1u*Fk1-F1u*Gk1))
rhs=sp.simplify(2*(G0u+G1u)-(1-h)*(F0u+F1u))
r=h-1
Kt=lambda ss,tt,SS,TT: q*(TT-1)*(ss+1)+tt*((1-q**2)*ss+1+q-q**2-1/SS)
D=2-h-k*h
c=sp.Symbol('c')
expr=sp.together(Gred - c*(Kt(s-1,t+1,S/q,T*q)-r**2*Kt(s,t,S,T)))
num=sp.expand(sp.numer(expr))
# solve for c from coefficient matching
combo=Kt(s-1,t+1,S/q,T*q)-r**2*Kt(s,t,S,T)
vals=[]
for sv,tv in [(3,4),(5,2),(2,7)]:
    sub={q:sp.Rational(117,100),h:sp.Rational(17,10),s:sv,t:tv,S:sp.Rational(117,100)**sv,T:sp.Rational(117,100)**tv}
    vals.append(sp.nsimplify(Gred.subs(sub)/combo.subs(sub)))
print('numeric ratios',vals)
# guess c by evaluating at several (q,h)
cands=[]
for qq,hh in [(sp.Rational(117,100),sp.Rational(17,10)),(sp.Rational(11,10),sp.Rational(9,5)),(sp.Rational(13,10),sp.Rational(3,2))]:
    sub={q:qq,h:hh,s:3,t:4,S:qq**3,T:qq**4}
    cands.append((qq,hh,sp.nsimplify(Gred.subs(sub)/combo.subs(sub))))
print(cands)
kk=(1-q)/h
for guess in [-2*q/(h*kk**2*D), 2*q/(h*kk**2*D), -1/(kk**2*h), 1/(h*kk**2), -2/(h**2*kk**2*(1-kk)), -2*q/(h**2*kk**2*(1-kk)*D), 1/((1-kk)*h*kk**2)]:
    ok=all(sp.simplify(guess.subs({q:a,h:b})-v)==0 for a,b,v in cands)
    if ok: print('c found:',sp.factor(guess)); break
cval=guess
chk=sp.simplify(Gred-cval*(Kt(s-1,t+1,S/q,T*q)-r**2*Kt(s,t,S,T)))
print('c =',sp.factor(cval)); print('identity residual (must be 0):',chk)
print('rhs c_i (i>=1) =',sp.factor(rhs))
# s=0 boundary: second term absent; check Gred0 = c*(K(-1,t+1) - r^2 K(0,t)) with K(-1,.)=0
Gred0=sp.together(G0u*FG(t,0,1,T)[0]-F0u*FG(t,0,1,T)[1])
print('s=0 boundary residual:',sp.simplify(Gred0-cval*(0-r**2*Kt(0,t,1,T))))
print('Kt(-1,t) =',sp.simplify(Kt(-1,t+1,1/q,T*q)))
rhs0=sp.simplify(2*G0u-(1-h)*F0u)
print('rhs at i=0 =',sp.factor(rhs0))
