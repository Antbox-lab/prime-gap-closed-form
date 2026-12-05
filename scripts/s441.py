import numpy as np
C2=0.6601618158468696
a={1:0.0060,2:1.4091,3:0.5394,4:1.0823,5:1.9829,6:0.9082,7:2.3266,8:2.0726,
   9:1.6849,10:0.7983,11:3.5190,12:1.6818,13:2.0393,14:3.6727,15:1.1531,16:1.8123}
def Sfun(j):
    r=1.0;n=j;d=2
    while d*d<=n:
        if n%d==0:
            if d>2: r*=(d-1)/(d-2)
            while n%d==0: n//=d
        d+=1
    if n>2: r*=(n-1)/(n-2)
    return r
def primes_upto(z):
    return [n for n in range(3,z+1,2) if all(n%p for p in range(3,int(n**0.5)+1,2))]
def rj(k,L):
    if k==1: return 1.0
    i=np.arange(1,k); Di=np.array([2*C2*Sfun(t)/L for t in i])
    r=1.0
    for q in primes_upto(2*k):
        aa=np.arange(1,q)[:,None]; inv2=pow(2,-1,q)
        cc=np.where(i[None,:]%q==0,1.0,(q-1)/(q-2))
        cc=np.where(i[None,:]%q==((-aa*inv2)%q),0.0,cc)
        w=np.prod(1-Di[None,:]*cc,axis=1)
        aw=(-2*k)%q
        Pq=w[aw-1]/w.sum() if aw!=0 else 0.0
        beta=1.0 if k%q==0 else (q-2)/(q-1)
        r*=(1-Pq)/beta
    return r
print("  k    L=19.667 的 a_eff    L=21.357 的 a_eff   相对差    a_j 表")
for k in range(1,17):
    a1=19.66665*(rj(k,19.66665)-1) if k>1 else 19.66665*(1-1)
    a2=21.357*(rj(k,21.357)-1) if k>1 else 0.0
    d=(a2-a1)/a2*100 if abs(a2)>1e-9 else 0
    print("%3d     %+8.4f        %+8.4f       %+6.2f%%   %.4f"%(k,a1,a2,d,a[k]),flush=True)
