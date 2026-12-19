"""XII.22: the S-increment identity derived directly from four consecutive moment rows (no elimination chain).
Rows j = i, i-1, i-2, i-3 satisfy ell(t_j)·m_j = Ztilde_j.  Solve the first three for m_i, substitute into the fourth:
a(t) p_i + b(t) p_{i-1} + c(t) p_{i-2} = sum_m k_m(t) Ztilde_{i-m}.  Compare with S_i - S_{i-1} = Phi(t) sum_m w_m(t) Ztilde_{i-m} (incr.pkl)."""
if not __debug__: raise SystemExit('FAIL: refusing to run under python -O (this check relies on assert statements)')
import sympy as sp, pickle, os, sys
here=os.path.dirname(os.path.abspath(__file__))
q,t,T=sp.symbols('q t Q',positive=True)
z=sp.symbols('z0:4'); p=sp.symbols('p0:3'); M=sp.symbols('M0 M1 MX')
def ell(tt,TT):
    lam=q*(TT-1)/tt+1-q**2; return (tt*(lam+q), tt*lam, -tt)
def prev(m,pp):
    a0,a1,ax=m; b0=a0-pp; b1=a1-b0; bx=q*(ax-pp); return (b0,b1,bx)
dot=lambda l,m: sum(x*y for x,y in zip(l,m))
def relation(tv,Tv):
    ms=[tuple(M)]
    for k in range(3): ms.append(prev(ms[-1],p[k]))
    eqs=[sp.Eq(dot(ell(tv+k,Tv*q**k),ms[k]),z[k]) for k in range(3)]
    sol=sp.solve(eqs,list(M),dict=True)[0]
    r=sp.together(dot(ell(tv+3,Tv*q**3),ms[3]).subs(sol)-z[3])
    num=sp.numer(r); P=sp.Poly(sp.expand(num),*p,*z)
    return {str(v):sp.factor(P.coeff_monomial(v)) for v in list(p)+list(z)}
mode=sys.argv[1] if len(sys.argv)>1 else 't1'
if mode=='t1':
    R=relation(sp.Integer(1),q)
    for k,v in R.items(): print(k,':',v)
    pickle.dump(R,open(os.path.join(here,'sincr4_t1.pkl'),'wb'))
else:
    R=relation(t,T)
    I=pickle.load(open(os.path.join(here,'incr.pkl'),'rb')); w=I['w']
    ee=lambda m: T*q**m-1-(t+m)*(q-1)
    Bt=lambda tt,TT: (TT*q**4*tt**2-2*TT*q**3*tt-2*TT*q**3-TT*q**2*tt**2-4*TT*q**2*tt-4*TT*q**2+q**4*tt**3+3*q**4*tt**2+2*q**4*tt+2*q**3*tt**2+5*q**3*tt+2*q**3-2*q**2*tt**3-6*q**2*tt**2+4*q**2-2*q*tt**2-3*q*tt+tt**3+3*tt**2+2*tt)
    Pi_t=T**-2*q**0*ee(0)*ee(1)*ee(2)*ee(3)/Bt(t,T)
    Pi_t1=(q*T)**-2*ee(1)*ee(2)*ee(3)*ee(4)/Bt(t+1,q*T)
    Phi=ee(1)*ee(2)*ee(3)/(T**2*q**2*Bt(t,T)*Bt(t+1,q*T))
    print('p_{i-2} coefficient:',R['p2'])
    # relation a p_i + b p_{i-1} = sum k_m z_m  should be proportional to  Pi_t p_i - Pi_t1 p_{i-1} = Phi sum w_m z_m
    lamb=sp.cancel(R['p0']/Pi_t)
    print('a/Pi(t) =',sp.factor(lamb))
    assert R['p2']==0; assert sp.simplify(R['p1']+lamb*Pi_t1)==0; print('b = -lamb*Pi(t+1): asserted')
    for m in range(4):
        assert sp.simplify(R[f'z{m}']+lamb*Phi*w[m])==0
    print('four-row relation = lamb(t) * [S_i - S_{i-1} - Phi sum w_m Z_{i-m}]: asserted for all t')
