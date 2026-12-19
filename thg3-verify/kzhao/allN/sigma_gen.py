"""Writes sigma.pkl for tail/pN1.py: sigma(s,t) = sum_{s'<=s} F(s+t, s'), the cumulated f-outputs of the mode on
[0, s+t] (Lemma K2), by symbolic geometric summation exactly as in stepA2.py.  pN1.py re-checks the closed form it
uses against this expression and against kz.outputs, so this file only supplies the symbolic sum."""
if not __debug__: raise SystemExit('FAIL: refusing to run under python -O (this check relies on assert statements)')
import sympy as sp, pickle, sys
exec(open('stepA.py').read().split('# numeric validation')[0])
j=sp.Symbol('j',integer=True,nonnegative=True)
l=sp.Symbol('l',integer=True,positive=True)
Fj,_=FG(l,j,q**j,q**(l-j))
sig_sym=sp.summation(sp.expand(Fj),(j,0,s))
F0u,_=FG(1,0,1,q)
pickle.dump({'sig':sig_sym.subs(l,s+t),'F0u':F0u},open('sigma.pkl','wb'))
print('sigma.pkl written')
