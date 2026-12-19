"""p_{N-2} and tie bound without branch-and-bound.
Variables: delta in [0,D0], mu=1/lambda in [0,2/9], theta in [0,1], v in [0,1]; eta=1/N=delta*mu.
E := 4*lambda/N^2 = 4*delta^2*mu.  (T) F_ub(E) < 0.   (P) H(vE) > 0, H := P_lb - F_ub.
Writes polynomials (cleared, sign-normalised) to pn2poly.pkl."""
if not __debug__: raise SystemExit('FAIL: refusing to run under python -O (this check relies on assert statements)')
import pickle, sympy as sp, time, os
T=os.path.join(os.path.dirname(__file__),'..','tail')
D=pickle.load(open(os.path.join(T,'sym.pkl'),'rb')); K=pickle.load(open(os.path.join(T,'K.pkl'),'rb'))
n,d,R,e=sp.symbols('n delta R epsilon')
mu,th,v=sp.symbols('mu theta v',positive=True)
fix=lambda ex: ex.replace(lambda a: isinstance(a,sp.Piecewise), lambda a: a.args[-1][0])
h=2-d; r=1-d
RL=1+n*h; RR=r*(1+(n+1)*h)
def sub(ex):
    ex=fix(ex).subs(R,RL+th*(RR-RL)).subs(n,1/(d*mu))
    return sp.cancel(sp.together(ex))
t0=time.time()
a=[sub(x) for x in D['a']]
F0,F1,F2p=sub(D['F0']),sub(D['F1']),sub(D['F2p'])
zc0=[sub(sp.expand(z).coeff(e,0)) for z in D['zabs']]; zc1=[sub(sp.expand(z).coeff(e,1)) for z in D['zabs']]
print('substituted',f'{time.time()-t0:.0f}s',flush=True)
Kr=[sp.Rational(k.numerator,k.denominator) for k in K]
c3=a[3]-sum(Kr[m]/(2+m)*zc0[m] for m in range(3))
c4=-sum(Kr[m]/(2+m)*zc1[m] for m in range(3))
E=4*d**2*mu
Fub=lambda x: F0+F1*x+F2p*x**2/2
Plb=lambda x: a[0]+a[1]*x+a[2]*x**2+c3*x**3+c4*x**4
def cleared(ex,vars_):
    num,den=sp.fraction(sp.cancel(sp.together(ex)))
    return sp.Poly(num,*vars_),sp.Poly(den,*vars_)
out={}
tn,td=cleared(Fub(E),(d,mu,th)); out['T']=(tn,td)
print('T: num terms',len(tn.terms()),'den',sp.factor(td.as_expr()),flush=True)
Hn,Hd=cleared(Plb(v*E)-Fub(v*E),(d,mu,th,v)); out['H']=(Hn,Hd)
print('H: num terms',len(Hn.terms()),'deg',Hn.degree_list(),'den',sp.factor(Hd.as_expr()),flush=True)
# also P_lb alone at vE and F_ub alone, for the record
pickle.dump(out,open(os.path.join(os.path.dirname(__file__),'pn2poly.pkl'),'wb'))
print('done',f'{time.time()-t0:.0f}s')
