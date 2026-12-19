"""Exact multivariate Bernstein bounds on a box (Fractions). Optional subdivision in one variable."""
if not __debug__: raise SystemExit('FAIL: refusing to run under python -O (this check relies on assert statements)')
import pickle, sympy as sp, sys, itertools
from fractions import Fraction as Fr
from math import comb
def to_unit(P, gens, box):
    """P(gens) with gens_i = lo_i + (hi_i-lo_i)*u_i -> dict monomial->Fraction in u."""
    u=sp.symbols('u0:%d'%len(gens))
    ex=P.as_expr().subs({g:sp.Rational(lo)+(sp.Rational(hi)-sp.Rational(lo))*ui for g,(lo,hi),ui in zip(gens,box,u)},simultaneous=True)
    Q=sp.Poly(sp.expand(ex),*u)
    return {m:Fr(int(c.p),int(c.q)) for m,c in Q.terms()}, Q.degree_list()
def bernstein(coef, degs):
    # power -> Bernstein, variable by variable
    B=dict(coef)
    for k,nk in enumerate(degs):
        newB={}
        keys=set(m[:k]+m[k+1:] for m in B)
        for rest in keys:
            a=[B.get(rest[:k]+(i,)+rest[k:],Fr(0)) for i in range(nk+1)]
            for j in range(nk+1):
                s=sum(Fr(comb(j,i),comb(nk,i))*a[i] for i in range(j+1))
                if s: newB[rest[:k]+(j,)+rest[k:]]=s
        B=newB
    return B
def bound(P,gens,box):
    c,dg=to_unit(P,gens,box); B=bernstein(c,dg)
    vals=list(B.values())+[Fr(0)]*0
    full=1
    for x in dg: full*=x+1
    if len(B)<full: vals.append(Fr(0))
    return min(vals),max(vals)
if __name__=='__main__':
    D=pickle.load(open('pn2poly.pkl','rb'))
    d,mu,th,v=sp.symbols('delta mu theta v',positive=True)
    d_,mu_,th_,v_=sp.symbols('delta mu theta v')
    D0=Fr(684,10000); MU=Fr(2,9)
    for nm,want in (('T',+1),('H',-1)):
        num,den=D[nm]
        gens=num.gens
        box=[{'delta':(0,D0),'mu':(0,MU),'theta':(0,1),'v':(0,1)}[str(g)] for g in gens]
        lo,hi=bound(num,gens,box)
        print(nm,'gens',gens,'Bernstein range [',float(lo),',',float(hi),']','want sign',want)
