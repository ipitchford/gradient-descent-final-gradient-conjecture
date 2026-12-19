if not __debug__: raise SystemExit('FAIL: refusing to run under python -O (this check relies on assert statements)')
# End-to-end check of the scaling lemma: for h <= h' = hbar_N, build an explicit nonnegative certificate for
#   (T_h):  2 sum_{i<N}(f_i-f_N) + (1-h) sum_{i<N} g_i^2 - N(1+Nh) g_N^2 >= 0
# from Zhao's multipliers lam' at h', using only C_ij >= 0 (step h, L=1) and squares:
#   = sum lam'_ij 2C_ij + (1-1/L') sum lam'_ij (g_i-g_j)^2 + (1-1/L') sum_{i<N} sum_{k=i}^{N-1} [ (2/h)(C_{k,k+1}+C_{k+1,k}) + (2/h-1)(g_k-g_{k+1})^2 ]
# with L' = h'/h. Verified as an identity in (f, g) with random numbers (identity is linear in f, quadratic in g).
import sys, mpmath as mp, random
import os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from zhao_check import weights, mode
mp.mp.dps=60
def zhaoC(n):
    r,h,p,q=weights(n)
    C=[[mp.mpf(0)]*(n+1) for _ in range(n+1)]
    for a,w in p.items():
        M=mode(n,a,n,h)
        for i in range(n+1):
            for j in range(n+1): C[i][j]+=w*M[i][j]
    for i,w in q.items():
        M=mode(n,i,i+1,h)
        for a in range(n+1):
            for b in range(n+1): C[a][b]+=w*M[a][b]
    return h,C
def test(N,h,trials=3):
    hp,C=zhaoC(N); Lp=hp/h; assert Lp>=1
    worst=0
    for _ in range(trials):
        f=[mp.mpf(random.uniform(-3,3)) for _ in range(N+1)]; g=[mp.mpf(random.uniform(-3,3)) for _ in range(N+1)]
        x=[mp.mpf(0)]
        for k in range(N): x.append(x[-1]-h*g[k])
        Cij=lambda i,j: f[i]-f[j]-g[j]*(x[i]-x[j])-(g[i]-g[j])**2/2
        lhs=2*sum(f[i]-f[N] for i in range(N))+(1-h)*sum(g[i]**2 for i in range(N))-N*(1+N*h)*g[N]**2
        rhs=sum(C[j][i]*(2*Cij(i,j)+(1-1/Lp)*(g[i]-g[j])**2) for i in range(N+1) for j in range(N+1) if i!=j)
        rhs+=(1-1/Lp)*sum((2/h)*(Cij(k,k+1)+Cij(k+1,k))+(2/h-1)*(g[k]-g[k+1])**2 for i in range(N) for k in range(i,N))
        worst=max(worst,abs(lhs-rhs))
    return float(hp),worst
for N,h in [(1,1.2),(3,1.5),(5,1.55),(9,1.70),(9,1.731),(21,1.8),(51,1.9)]:
    hp,err=test(N,mp.mpf(h)); print(f"N={N} h={h} h'={hp:.6f} identity residual={mp.nstr(err,3)}",flush=True)
