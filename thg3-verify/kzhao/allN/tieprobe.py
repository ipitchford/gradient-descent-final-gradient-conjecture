if not __debug__: raise SystemExit('FAIL: refusing to run under python -O (this check relies on assert statements)')
import sys, os; sys.path.insert(0,os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import mpmath as mp, kz
mp.mp.dps=60
def hb(n):
    f=lambda h: n*mp.log(h-1)+mp.log(1+n*h); lo,hi=mp.mpf(1.5),mp.mpf(2)-mp.mpf(10)**-50
    for _ in range(300):
        m=(lo+hi)/2
        if f(m)<0: lo=m
        else: hi=m
    return (lo+hi)/2
def tie(N,h):
    R=(h-1)**(-N); cq=(R**2-1-N*h)/h
    def F(eps):
        q=1+eps; s=0
        for i in range(1,N+1):
            s+=h*(N-i+1)*q**(-(2*i-1))+(h*(N-i)+1)*q**(-2*i)
        return s-cq
    return mp.findroot(F,(mp.mpf(10)**-30,mp.mpf(8)*(2-h)/N),solver='anderson'), cq
for N in [73,151]:
  for th in [0.5,1.0]:
    a,b=hb(N),hb(N+1); h=a+th*(b-a); eps,cq=tie(N,h); k=-eps/h
    p,w,res=kz.weights(N,h,k,cq)
    F0u=2*(1-h+1+eps)
    ratio=[w[i]*F0u/(2*(i+1)) for i in range(N-1)]
    print(f'N={N} th={th} eps={mp.nstr(eps,4)} resid={mp.nstr(max(abs(x) for x in res),3)} min w={mp.nstr(min(w),4)} at i={w.index(min(w))}; min w*F0u/(2(i+1))={mp.nstr(min(ratio),4)} at i={ratio.index(min(ratio))}; p_(N-1)={mp.nstr(p[N-1],4)}; ratio first/last: {mp.nstr(ratio[0],4)} {mp.nstr(ratio[-1],4)}')
print('--- p_{N-1} row-sum identity check')
for N in [73]:
    a,b=hb(N),hb(N+1); h=a+(b-a); eps,cq=tie(N,h); k=-eps/h
    p,w,res=kz.weights(N,h,k,cq)
    tot=2*N-sum(p[a_]*sum(kz.outputs(N-a_,h,k)[0][:N-a_]) for a_ in range(N-1))
    print('p_{N-1}*F1_0 =',mp.nstr(p[N-1]*kz.outputs(1,h,k)[0][0],20),' 2N - sum p_a sigma =',mp.nstr(tot,20))
