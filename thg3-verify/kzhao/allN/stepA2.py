if not __debug__: raise SystemExit('FAIL: refusing to run under python -O (this check relies on assert statements)')
import sympy as sp, sys
exec(open('stepA.py').read().split('# numeric validation')[0])
j=sp.Symbol('j',integer=True,nonnegative=True)
l=sp.Symbol('l',integer=True,positive=True)
# F(l,j) with explicit powers for summation
Fj,_=FG(l,j,q**j,q**(l-j))
sig_sym=sp.summation(sp.expand(Fj),(j,0,s))      # sigma(s; l)
def sigma(ss,tt,SS,TT):
    e=sig_sym.subs(l,ss+tt).subs(s,ss)
    e=sp.expand(sp.powsimp(sp.expand_power_exp(sp.expand(e))))
    return e.replace(lambda x: x.is_Pow and x.base==q, lambda x: x)  # keep
# numeric check of sigma vs direct sum
import mpmath as mp, kz
mp.mp.dps=40
qv=sp.Rational(117,100); hv=sp.Rational(17,10)
for (sv,tv) in [(0,3),(2,3),(4,5)]:
    Fn,_=kz.outputs(sv+tv,mp.mpf(1.7),mp.mpf(1-1.17)/mp.mpf(1.7))
    direct=sum(Fn[:sv+1])
    val=sp.N(sig_sym.subs({l:sv+tv,s:sv,q:qv,h:hv}),30)
    print('sigma check',sv,tv,mp.nstr(direct,15),val)
# reduced kernel symbolic in S,T
def sigST(ss_shift,tt_shift):
    e=sig_sym.subs({l:s+ss_shift+t+tt_shift}).subs(s,s+ss_shift)
    e=sp.expand(e)
    e=e.subs({q**(s+ss_shift):S*q**ss_shift}) 
    return e
# Safer: build sigma(s,t) by substituting powers explicitly
def to_ST(e,ss,tt):
    e=sp.expand(sp.powdenest(sp.expand_power_exp(e),force=True))
    e=e.replace(lambda x: x.is_Pow and x.base==q and x.exp.has(s) or (x.is_Pow and x.base==q and x.exp.has(t)),
                lambda x: (S**sp.Poly(x.exp,s,t).coeff_monomial(s))*(T**sp.Poly(x.exp,s,t).coeff_monomial(t))*q**(x.exp-sp.Poly(x.exp,s,t).coeff_monomial(s)*s-sp.Poly(x.exp,s,t).coeff_monomial(t)*t))
    return e
sig_st=to_ST(sig_sym.subs(l,s+t),s,t)
sig_m=to_ST(sig_sym.subs(l,s+t).subs(s,s-1).subs(t,t+1),s,t)
assert not sig_st.has(sp.Symbol('l'))
F0u,G0u=FG(1,0,1,q); F1u,G1u=FG(1,1,q,1)
r=h-1
Kt=lambda ss,tt,SS,TT: q*(TT-1)*(ss+1)+tt*((1-q**2)*ss+1+q-q**2-1/SS)
_,Gk=FG(s+t,s,S,T)
Gred=sp.together(Gk-G0u*sig_st/F0u-G1u*sig_m/F0u)
combo=Kt(s-1,t+1,S/q,T*q)-r**2*Kt(s,t,S,T)
cands=[]
for qq,hh in [(sp.Rational(117,100),sp.Rational(17,10)),(sp.Rational(11,10),sp.Rational(9,5))]:
    for sv,tv in [(3,4),(5,2)]:
        sub={q:qq,h:hh,s:sv,t:tv,S:qq**sv,T:qq**tv}
        cands.append(sp.nsimplify(Gred.subs(sub)/combo.subs(sub)))
print('ratios',cands)
kk=(1-q)/h; Dd=2-h-kk*h
cval=2*q/(h*kk**2*Dd)
for c_try in [cval,-cval]:
    res=sp.simplify(sp.together(Gred-c_try*combo))
    print('identity residual for c=',sp.factor(c_try),':',res)
ci=lambda i: (1-h)-G0u*2*(i+1)/F0u-G1u*2*i/F0u
print('c_i =',sp.factor(sp.simplify(ci(sp.Symbol('i')))))
