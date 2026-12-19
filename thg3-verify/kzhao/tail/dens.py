if not __debug__: raise SystemExit('FAIL: refusing to run under python -O (this check relies on assert statements)')
import pickle, sympy as sp
q,t,Q=sp.symbols('q t Q',positive=True); rho,y,e=sp.symbols('rho y epsilon',positive=True)
A0,b=sp.symbols('A0 b',positive=True)
D=pickle.load(open('incr.pkl','rb'))
den={0:6,1:-2,2:2,3:-6}
def dens(P):   # P polynomial in t of degree<=3  ->  p(x) with P(t)=(t)_4 int_0^1 x^(t-1) p(x) dx
    return sp.expand(sum(P.subs(t,-j)/den[j]*y**j for j in range(4)))
def split(L):
    L=sp.expand(L); A=L.coeff(Q,0); B=L.coeff(Q,1); return A,B
def fdens(L):
    A,B=split(L); pA=dens(A); pB=dens(B)
    inner=sp.expand(pA+pB.subs(y,y/q)); outer=sp.expand(pB.subs(y,y/q))   # on [0,1] and [1,q]
    return inner,outer
f_in,f_out=fdens(D['L3'])
G=A0*D['L1']+b*(D['L2']-t*D['L1'])
g_in,g_out=fdens(G)
# sanity: reconstruct at t=5
tv=7
chk=lambda L,fi,fo: sp.simplify(sp.expand(L.subs({t:tv,Q:q**tv})) - sp.expand(sp.prod([tv+k for k in range(4)])*(sp.integrate(y**(tv-1)*fi,(y,0,1))+sp.integrate(y**(tv-1)*fo,(y,1,q)))))
_c1,_c2=chk(D['L3'],f_in,f_out),chk(G,g_in,g_out); print('reconstruct L3:',_c1,'  G:',_c2); assert _c1==0 and _c2==0
ser=lambda ex,k=6: sp.expand(sp.series(ex.subs(q,1+e),e,0,k).removeO())
for nm,ex in [('f_in',f_in),('f_out',f_out),('g_in',g_in),('g_out',g_out)]:
    s=ser(ex); lo=min(sp.Poly(s,e).monoms())[0]
    print(nm,' leading e^%d:'%lo, sp.factor(s.coeff(e,lo)))
pickle.dump({'f_in':f_in,'f_out':f_out,'g_in':g_in,'g_out':g_out},open('dens.pkl','wb'))
