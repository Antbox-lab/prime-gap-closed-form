import numpy as np
C2=0.6601618158468696
QS=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113,127,131,137,139,149,151,157,163,167,173,179,181,191,193,197,199]
def Sfun(k):
    s=1.0
    for p in QS:
        if k%p==0: s*=(p-1)/(p-2)
    return s
A=np.load("s446_A.npy"); Leff=22.66396
tab={1:0.0060,2:1.4091,3:0.5394,4:1.0823,5:1.9829,6:0.9082,7:2.3266,8:2.0726,9:1.6849,10:0.7983,11:3.5190,12:1.6818,13:2.0393,14:3.6727,15:1.1531,16:1.8123}
def aj(k):
    if k<=16: return tab[k]
    return A[k-1]
def rj(k,zmax=199):
    if k==1: return 1.0
    i=np.arange(1,k); Di=np.array([2*C2*Sfun(t)/Leff for t in i])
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
print(" k   rexp     rmult    ln(rexp/rmult)  lnr-1  S(k)   D_k*L   2k=非素?")
rows=[]
for k in range(2,41):
    rexp=1+aj(k)/Leff; rm=rj(k)
    d=np.log(rexp/rm)-0   # 多出的 log
    lnr=np.log(rm)
    rows.append((k,rexp,rm,d,lnr,Sfun(k),2*C2*Sfun(k),k%2==0 and k>1))
    print("%3d  %.5f  %.5f   %+8.5f   %+.5f  %5.3f  %6.4f"%(k,rexp,rm,d,lnr,Sfun(k),2*C2*Sfun(k)))
# 拟合 d 与什么成正比
ks=np.array([r[0] for r in rows]); ds=np.array([r[3] for r in rows]); lnr=np.array([r[4] for r in rows])
Sk=np.array([r[5] for r in rows])
print("\nd 与 ln(rm)（即 -lnr）关系: d = c * (-lnr)^p ?")
for p in [0.5,1.0,1.5,2.0]:
    x=(-lnr)**p
    c=np.sum(x*ds)/np.sum(x*x)
    res=ds-c*x
    print("  p=%.1f  c=%.4f  resid_std=%.5f  R2=%.4f"%(p,c,np.std(res),1-np.var(res)/np.var(ds)))
print("\nd 与 S(k) 关系: d = c*S?")
c=np.sum(Sk*ds)/np.sum(Sk*Sk); print("  c=%.4f resid=%.5f"%(c,np.std(ds-c*Sk)))
print("\n d 原始: ",np.round(ds,4))
print(" -lnr  : ",np.round(-lnr,4))
