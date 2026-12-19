"""Exact check of the kernel identity (paper eq. (kernel)) and of c_i, symbolic in (q, h, s, t) with S = q^s, T = q^t
treated as independent symbols.  Uses stepA2.py's construction of G^red up to 'combo', takes the generic (q != 1)
branch of every Piecewise produced by sympy's geometric summation, and asserts that
   G^red(s,t) - (2hq/((q-1)^2(1-h+q))) [Kt(s-1,t+1) - r^2 Kt(s,t)]  cancels to 0 as a rational function,
plus the boundary cases Kt(-1, .) = 0 and sigma(-1, .) = 0, and the closed form of c_i.  Exits nonzero on failure."""
if not __debug__: raise SystemExit('FAIL: refusing to run under python -O (this check relies on assert statements)')
import sympy as sp
exec(open('stepA2.py').read().split("combo=Kt(")[0].replace("print('sigma check'","pass #"))
def generic(e):
    return e.replace(lambda x: isinstance(x, sp.Piecewise), lambda x: [a for a,c in x.args if c==True][0])
cval=2*h*q/((q-1)**2*(1-h+q))
combo=Kt(s-1,t+1,S/q,T*q)-r**2*Kt(s,t,S,T)
res=sp.cancel(sp.together(generic(Gred)-cval*combo))
print('kernel identity residual:',res); assert res==0
assert sp.cancel(Kt(-1,t,1/q,T))==0; print('Kt(-1,t) = 0')
sm=sp.cancel(generic(sig_m).subs(s,0).subs(S,1)); print('sigma(-1,.) =',sm); assert sm==0
i=sp.Symbol('i')
ci=sp.cancel((1-h)-G0u*2*(i+1)/F0u-G1u*2*i/F0u)
target=(i*(q+1)*h*(2-h)-(h**2*q-h*q+h-q-1))/(1-h+q)
assert sp.cancel(ci-target)==0; print('c_i closed form: exact')
print('KERNEL: all identities PASS')
