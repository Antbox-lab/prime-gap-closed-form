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
def aj(k): return tab[k] if k<=16 else A[k-1]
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
rows=[]
for k in range(2,41):
    d=np.log((1+aj(k)/Leff)/rj(k))
    m=2*k
    # 距最近 q 倍数（q|m 时 dist=0）
    d0=min(min(m%q,q-m%q) for q in QS)
    # 距 1 点（m ≡ ±1 mod q）
    d1=min(min(abs(m%q-1),abs((m%q)-(q-1))) for q in QS)
    # m 与最近素数的距离
    dp=999
    for t in range(max(2,m-30),m+30):
        if t<3 or any(t%p==0 for p in range(2,int(t**0.5)+1)): continue
        dp=min(dp,abs(m-t))
    rows.append((k,d,d0,d1,dp,min(2*k%q for q in QS),Sfun(k)))
print(" k   d_j    近q倍数 近q±1  近素数  S(k)")
for r in rows:
    print("%3d %+.4f   %2d      %2d      %2d    %.2f  %2d"%r)
ds=np.array([r[1] for r in rows]); d0=np.array([r[2] for r in rows]); d1=np.array([r[3] for r in rows]); dp=np.array([r[4] for r in rows])
hi=ds>0.02
print("\n分组：d>0.02 有 %d 个，d<0.01 有 %d 个，中间 %d 个"%(hi.sum(),(ds<0.01).sum(),((ds>=0.01)&(ds<=0.02)).sum()))
print("d>0.02 组: 近q倍数 均值 %.1f  近q±1 均值 %.1f  近素数 均值 %.1f"%(
    d0[hi].mean(),d1[hi].mean(),dp[hi].mean()))
print("d<0.01 组: 近q倍数 均值 %.1f  近q±1 均值 %.1f  近素数 均值 %.1f"%(
    d0[~hi&(ds<0.01)].mean(),d1[~hi&(ds<0.01)].mean(),dp[~hi&(ds<0.01)].mean()))
print("\n相关系数: d vs 近q倍数 %.3f, vs 近q±1 %.3f, vs 近素数 %.3f"%(
    np.corrcoef(ds,d0)[0,1],np.corrcoef(ds,d1)[0,1],np.corrcoef(ds,dp)[0,1]))
print("\n判据测试: (近q±1 <= 1) 预测 d 大：")
pred=d1<=1
print("  判对 %d / %d  (准确率 %.1f%%)"%((pred==hi).sum(),len(hi),(pred==hi).mean()*100))
print("  误判: ", [(rows[i][0],round(ds[i],3),'判大' if pred[i] else '判小') for i in range(len(rows)) if pred[i]!=hi[i]])
