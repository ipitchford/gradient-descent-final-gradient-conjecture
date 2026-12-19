if not __debug__: raise SystemExit('FAIL: refusing to run under python -O (this check relies on assert statements)')
import sympy as sp
exec(open('stepA2.py').read().split("combo=Kt(")[0].replace("print('sigma check'","pass #"))
kk=(1-q)/h; Dd=1-h+q
cval=2*h*q/((q-1)**2*Dd)
# s=0 boundary: sigma(-1,t+1) should be 0; check Gred at s=0 directly
G0expr=Gred.subs(s,0).subs(S,1)
res0=sp.simplify(sp.together(G0expr-cval*(0-r**2*Kt(0,t,1,T))))
print('s=0 boundary residual:',res0); assert res0==0
_sm=sp.simplify(sig_m.subs(s,0).subs(S,1)); print('sigma(-1,.) =',_sm); assert _sm==0
# forcing: c*(Zh_{i-1} - r^2 Zh_i) = c_i, Zh_{-1}=0
i=sp.Symbol('i')
ci=sp.simplify((1-h)-G0u*2*(i+1)/F0u-G1u*2*i/F0u)
al,be,ga=sp.symbols('alpha beta gamma')
Zh=lambda ii: al+be*ii+ga*r**(-2*ii)
Zlin=lambda ii: al+be*ii
eqA=sp.together(cval*(Zlin(i-1)-r**2*Zlin(i))-ci)
sol=sp.solve([eqA.subs(i,0),eqA.subs(i,1)],[al,be],dict=True)[0]
_lc=sp.simplify(eqA.subs(sol)); print('linear check (must be 0):',_lc); assert _lc==0
gsol=sp.solve(Zh(-1).subs(sol),ga)[0]
Zclosed=sp.simplify(Zh(i).subs(sol).subs(ga,gsol))
# compare with fitted form (k^2/2q)[(1+q+hq)+h(1+q) i - D r^{-2(i+1)}]
fit=kk**2/(2*q)*((1+q+h*q)+h*(1+q)*i-Dd*r**(-2*(i+1)))
_zc=sp.simplify(sp.expand(Zclosed-fit)); print('Z closed form - fitted form =',_zc); assert _zc==0
print('STEPA3: all identities PASS')
