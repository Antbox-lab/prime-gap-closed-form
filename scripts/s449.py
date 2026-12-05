import numpy as np
C2=0.6601618158468696
QS=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113,127,131,137,139,149,151,157,163,167,173,179,181,191,193,197,199]
def Sfun(k):
    s=1.0
    for p in QS:
        if k%p==0: s*=(p-1)/(p-2)
    return s
A=np.load("s446_A.npy"); Leff=22.66396
def rj(k,L,zmax):
    if k==1: return 1.0
    i=np.arange(1,k); Di=np.array([2*C2*Sfun(t)/L for t in i])
    r=1.0
    for q in [q for q in QS if q<=zmax]:
        aa=np.arange(1,q)[:,None]; inv2=pow(2,-1,q)
        cc=np.where(i[None,:]%q==0,1.0,(q-1)/(q-2))
        cc=np.where(i[None,:]%q==((-aa*inv2)%q),0.0,cc)
        w=np.prod(1-Di[None,:]*cc,axis=1)
        aw=(-2*k)%q
        Pq=w[aw-1]/w.sum() if aw!=0 else 0.0
        beta=1.0 if k%q==0 else (q-2)/(q-1)
        r*=(1-Pq)/beta
    return r
print(" k  a_j(反解)  a_eff=L(r-1)z199  z47   z331  | 反解/z199")
for k in range(1,41):
    r199=rj(k,Leff,199); r47=rj(k,Leff,47); r331=rj(k,Leff,331)
    a199=Leff*(r199-1); a47=Leff*(r47-1); a331=Leff*(r331-1)
    print("%3d  %8.3f  %8.3f  %8.3f  %8.3f | %6.2f"%(k,A[k-1],a199,a47,a331,A[k-1]/a199 if a199 else 0))
