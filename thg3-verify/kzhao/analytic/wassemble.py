"""w-step assembly in exact rational arithmetic (no floating point in any verdict).
Inputs (Lemma R, tie bound): N>=73, 0<delta<=D0=log(147)/73, lambda=N delta>=4.557, r=1-delta,
 r(1+(N+1)h) <= r^{-N} <= 1+Nh,  0<=eps<=4 delta/N  => xi=N eps<=4 D0, eps<=4 D0/73.
Block bounds (wcert.py): f0(1+eps)^-3 <= f <= f0(1+4 t eps+12 eps) for f in {A0,A1r,d1,e1}.
(V)  2<=t<=N/2: F(t)>0 if Phi^2 > 1+4x+12eps (checked here with an extra, unneeded factor (1+eps)^5), x=t eps<=xi/2, with log Phi concave, so check Phi(2), Phi(N/2).
(I)  N/2<t<=N-1: phi(t-1)>=phi(t) if 2 lambda >= G(u), u=t/N,
     G(u) = 2(1+eps)(1/u+xi) + (2/(2-u))(1+1/148)(1+4u xi+12 eps)/((1-3eps)(1-2(1-u)xi/3))  (increasing in xi, eps).
"""
if not __debug__: raise SystemExit('FAIL: refusing to run under python -O (this check relies on assert statements)')
from fractions import Fraction as Fr
import sys
def exp_lower(x,K=60):          # partial Taylor sum < e^x for x>0
    s=Fr(0); term=Fr(1)
    for k in range(K): s+=term; term=term*x/(k+1)
    return s
LOG147_HI=Fr(49905,10000)
assert exp_lower(LOG147_HI)>147                      # => log 147 < 4.9905
D0=LOG147_HI/73                                      # upper bound for D0
LAM=Fr(sys.argv[1]) if len(sys.argv)>1 else Fr(4557,1000)   # lambda lower bound (Lemma R); override only for the control
NMIN=73
r=1-D0; h=2-D0                                       # worst case (smallest r, h)
XI=4*D0; EPS=4*D0/NMIN
print(f'D0 <= {float(D0):.6f}, xi <= {float(XI):.5f}, eps <= {float(EPS):.6f}')
# ---- (V)
rhsV=(1+EPS)**5*(1+4*XI/2+12*EPS)
Phi2_sq=(r**3*(h+1))**2
Phi_half_sq=r**2*(1+NMIN*h)/9                        # (r (1+Nh)^{1/2}/3)^2, increasing in N
print(f'(V) RHS <= {float(rhsV):.4f};  Phi(2)^2 >= {float(Phi2_sq):.4f};  Phi(N/2)^2 >= {float(Phi_half_sq):.4f}')
okV=Phi2_sq>rhsV and Phi_half_sq>rhsV
# also the 8 delta/(ht+2)^2 correction is absent (Khat is an exact square) -- nothing else to check
# ---- (I)
def Gsup(u1,u2):
    return 2*(1+EPS)*(1/u1+XI)+Fr(2)/(2-u2)*(1+Fr(1,148))*(1+4*u2*XI+12*EPS)/((1-3*EPS)*(1-2*(1-u1)*XI/3))
pieces=[(Fr(1,2)+Fr(i,16),Fr(1,2)+Fr(i+1,16)) for i in range(8)]
worst=Fr(0)
for u1,u2 in pieces:
    g=Gsup(u1,u2); worst=max(worst,g)
    print(f'   u in [{float(u1):.4f},{float(u2):.4f}]: G <= {float(g):.4f}')
print(f'(I) max G <= {float(worst):.4f}  vs  2 lambda >= {float(2*LAM):.4f}')
okI=worst<2*LAM
if okV and okI: print('W-STEP ASSEMBLY CERTIFIED: (V) for 2<=t<=N/2 and (I) for N/2<t<=N-1, all N>=73 on the band')
else: print('FAIL: (V) %s, (I) %s' % (okV, okI)); sys.exit(1)
