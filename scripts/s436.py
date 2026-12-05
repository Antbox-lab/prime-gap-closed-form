import numpy as np
C2=0.6601618; Leff=19.66665
QS=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,
    101,103,107,109,113,127,131,137,139,149,151,157,163,167,173,179,181,191,193,197,199]
def Sfun(j):
    r=1.0; n=j; d=2
    while d*d<=n:
        if n%d==0:
            if d>2: r*=(d-1)/(d-2)
            while n%d==0: n//=d
        d+=1
    if n>2: r*=(n-1)/(n-2)
    return r
def cdf(GMAX,lam):
    Gs=list(range(2,GMAX+1,2))
    prod=1.0
    out={}
    for j in Gs:
        Djs=2*C2*Sfun(j)/Leff
        # w over i=1..j-1
        i=np.arange(1,j)
        Di=np.array([2*C2*Sfun(t)/Leff for t in i])*lam
        rj=1.0
        for q in QS:
            a=np.arange(1,q)[:,None]
            inv2=pow(2,-1,q)
            cc=np.where(i[None,:]%q==0,1.0,(q-1)/(q-2))
            cc=np.where(i[None,:]%q==((-a*inv2)%q),0.0,cc)
            w=np.prod(1-Di[None,:]*cc,axis=1)
            aw=(-2*j)%q
            Pq=w[aw-1]/w.sum() if aw!=0 else 0.0
            beta=1.0 if j%q==0 else (q-2)/(q-1)
            rj*=(1-Pq)/beta
        prod*= (1-Djs*rj)
        out[j]=1-prod
    return out
d=np.load("s357_cdf100.npz")
G=d["G"]; obs=d["obs"]; mod=d["mod"]; L=float(d["L"]); tot=int(d["tot"])
print("G   obs      mod(旧)    lam=1.0    lam=1.07   |err1|   |err2|")
res={}
for lam in [1.0,1.07]:
    res[lam]=cdf(G.max(),lam)
for g in [2,4,6,8,10,12,16,20,30,40,50,60,80,100]:
    idx=int(np.where(G==g)[0][0])
    o=obs[idx]; m=mod[idx]; c1=res[1.0][g]; c2=res[1.07][g]
    e1=abs(c1-o)/o*100 if o>0 else 0; e2=abs(c2-o)/o*100 if o>0 else 0
    print("%3d %.6f  %.6f  %.6f  %.6f   %5.2f%%  %5.2f%%"%(g,o,m,c1,c2,e1,e2))
# 整体
import math
def rmse(lam):
    s=0;n=0
    for g in G:
        o=obs[list(G).index(g)] if False else None
    return None
print("\nG=2..100 平均绝对相对误差:")
for lam in [1.0,1.07]:
    errs=[]
    Glist=list(G)
    for k,g in enumerate(Glist):
        if obs[k]>0.001:
            errs.append(abs(res[lam][int(g)]-obs[k])/obs[k])
    print("  lam=%.2f : mean rel err = %.3f%%  max=%.3f%%  (n=%d)"%(lam,np.mean(errs)*100,np.max(errs)*100,len(errs)))
