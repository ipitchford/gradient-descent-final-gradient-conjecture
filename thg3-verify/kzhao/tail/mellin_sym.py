"""XII.14 symbolic part: Mellin representations of the increment, exact (general t)."""
if not __debug__: raise SystemExit('FAIL: refusing to run under python -O (this check relies on assert statements)')
import pickle, sympy as sp
q,t,Q=sp.symbols('q t Q',positive=True); y,rho,A0,b=sp.symbols('y rho A0 b',positive=True)
I=pickle.load(open('incr.pkl','rb')); D=pickle.load(open('dens.pkl','rb'))
den={0:6,1:-2,2:2,3:-6}
dens=lambda P: sp.expand(sum(P.subs(t,-j)/den[j]*y**j for j in range(4)))
def mellin(L):
    L=sp.expand(L); A=L.coeff(Q,0); B=L.coeff(Q,1)
    assert sp.expand(L-A-B*Q)==0 and sp.degree(A,t)<=3 and sp.degree(B,t)<=3
    fin=sp.expand(dens(A)+dens(B).subs(y,y/q)); fout=sp.expand(dens(B).subs(y,y/q))
    # exact moments: int_0^1 y^(t-1+j) = 1/(t+j); int_1^q y^(t-1+j) = (Q q^j - 1)/(t+j)
    poch=t*(t+1)*(t+2)*(t+3)
    rec=sum(sp.Poly(fin,y).coeff_monomial(y**j)*poch/(t+j) for j in range(sp.degree(fin,y)+1)) \
       +sum(sp.Poly(fout,y).coeff_monomial(y**j)*poch*(Q*q**j-1)/(t+j) for j in range(sp.degree(fout,y)+1))
    assert sp.simplify(sp.cancel(rec-L))==0, 'Mellin reconstruction failed'
    return fin,fout
ok={}
f_in,f_out=mellin(I['L3']); ok['L3']=True
G=A0*I['L1']+b*(I['L2']-t*I['L1']); g_in,g_out=mellin(G); ok['G']=True
assert sp.expand(f_in-D['f_in'])==0 and sp.expand(g_in-D['g_in'])==0 and sp.expand(f_out-D['f_out'])==0 and sp.expand(g_out-D['g_out'])==0
assert sp.simplify(f_in.subs(y,rho*y)-rho**3*g_in/A0)==0; ok['f_in(rho y)=rho^3 g_in/A0']=True
C=sp.cancel(g_in*6*q/(A0*(q-y)*(q-1)**2)); assert sp.Poly(C,y).degree()==2
lc=sp.factor(sp.Poly(C,y).LC()); disc=sp.factor(sp.discriminant(C,y))
assert disc==-12*q*(q-1)**2*(q+1)**2*(q+2)*(2*q+1)
assert lc==(2*q+1)*(3*q**2+2*q+1) and lc.is_positive, 'leading coefficient of C'
ok['C>0 (disc<0, lc>0)']=True
# B(t): the cubic of the chain = -w_3; compare with pipe.py's B
Bp=(Q*q**4*t**2-2*Q*q**3*t-2*Q*q**3-Q*q**2*t**2-4*Q*q**2*t-4*Q*q**2+q**4*t**3+3*q**4*t**2+2*q**4*t+2*q**3*t**2+5*q**3*t+2*q**3-2*q**2*t**3-6*q**2*t**2+4*q**2-2*q*t**2-3*q*t+t**3+3*t**2+2*t)
assert sp.expand(-I['w'][3]-Bp)==0; ok['w_3=-B(t)']=True
b_in,b_out=mellin(Bp); print('B density [0,1]:',sp.factor(b_in)); print('B density [1,q]:',sp.factor(b_out)); ok['B Mellin']=True
print({k:v for k,v in ok.items()}); print('C leading coeff',lc)
pickle.dump({'f_in':f_in,'f_out':f_out,'g_in':g_in,'g_out':g_out,'b_in':b_in,'b_out':b_out,'C':C},open('mellin.pkl','wb'))
