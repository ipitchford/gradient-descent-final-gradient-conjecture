if not __debug__: raise SystemExit('FAIL: refusing to run under python -O (this check relies on assert statements)')
# Independent check of Zhao's (arXiv 2609.11784) certificate for (T) at the switch step h = hbar_n.
# Builds the multipliers from the paper's formulas, then rebuilds sum_{i!=j} C_ji Q_ij from scratch
# and compares with 2 sum_{i<n}(f_i-f_n) - r sum_{i<n} g_i^2 - n R g_n^2 (scalar gradients).
import sys, mpmath as mp
mp.mp.dps=int(sys.argv[2]) if len(sys.argv)>2 else 60
def root(n):
    F=lambda r: r**n*(1+n*(1+r))-1
    return mp.findroot(F,(mp.mpf('0.01'),mp.mpf('0.999999')),solver='illinois') if n>1 else mp.sqrt(2)-1
def weights(n):
    r=root(n); h=1+r; al=1-r; R=1+n*h
    if n==1: return r,h,{0:1/al},{}
    sig=lambda s,t:(s+1)*t*(al+h/2*(t-s-1))
    Z=lambda i:(2*h*i+3+r-al*r**(-2*i-2))/h**2
    Y=lambda i: Z(i)/(n-i) if i>=0 else 0
    W=lambda i: Y(i)-3*Y(i-1)+3*Y(i-2)-Y(i-3)
    p={-1:mp.mpf(0)}
    for i in range(0,n-1): p[i]=(W(i)+(n-i+4)*p[i-1])/(n-i-1)
    del p[-1]
    q={i:(i+1-sum(p[a]*sig(i-a,n-i) for a in range(i+1)))/al for i in range(n-1)}
    p[n-1]=(n-sum(p[a]*(n-a)*(al-h/2*(n-1-a)) for a in range(n-1)))/al
    return r,h,p,q
def mode(n,a,b,h):
    C=[[mp.mpf(0)]*(n+1) for _ in range(n+1)]; l=b-a
    for i in range(a,b+1):
        s=i-a
        for j in range(a,b+1):
            if i<j: C[i][j]=h*(s+1)-1
            elif j<i: C[i][j]=1+h*(l-s)
        C[i][i]=-((l-s)*(h*(s+1)-1)+s*(1+h*(l-s)))
    return C
def check(n):
    r,h,p,q=weights(n); R=1+n*h
    C=[[mp.mpf(0)]*(n+1) for _ in range(n+1)]
    for a,w in p.items():
        M=mode(n,a,n,h)
        for i in range(n+1):
            for j in range(n+1): C[i][j]+=w*M[i][j]
    for i,w in q.items():
        M=mode(n,i,i+1,h)
        for a in range(n+1):
            for b in range(n+1): C[a][b]+=w*M[a][b]
    minlam=min(C[j][i] for i in range(n+1) for j in range(n+1) if i!=j)
    # x_i - x_j in terms of g: x_i = -h sum_{k<i} g_k (x0 cancels)
    fco=[mp.mpf(0)]*(n+1); G=[[mp.mpf(0)]*(n+1) for _ in range(n+1)]
    def dx(i,j):
        v=[mp.mpf(0)]*(n+1)
        for k in range(i): v[k]-=h
        for k in range(j): v[k]+=h
        return v
    for i in range(n+1):
        for j in range(n+1):
            if i==j: continue
            lam=C[j][i]
            fco[i]+=2*lam; fco[j]-=2*lam
            d=dx(i,j)
            for k in range(n+1):   # -2 g_j * d_k g_k
                G[j][k]-=lam*d[k]; G[k][j]-=lam*d[k]
            G[i][i]-=lam; G[j][j]-=lam; G[i][j]+=lam; G[j][i]+=lam
    err=max(abs(fco[i]-(2 if i<n else -2*n)) for i in range(n+1))
    for a in range(n+1):
        for b in range(n+1):
            tgt=(-r if a<n else -n*R) if a==b else 0
            err=max(err,abs(G[a][b]-tgt))
    minw=min(list(p.values())+list(q.values()))
    return float(h),err,minw,minlam
if __name__=='__main__':
    for n in [int(x) for x in sys.argv[1].split(',')]:
        h,err,minw,minlam=check(n)
        print(f"n={n} h={h:.6f} identity_err={mp.nstr(err,3)} min_weight={mp.nstr(minw,5)} min_multiplier={mp.nstr(minlam,5)}",flush=True)
        assert err<mp.mpf(10)**-40 and minw>0 and minlam>0, n
