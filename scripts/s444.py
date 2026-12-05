import numpy as np, math
C2=0.6601618158468696
a={1:0.0060,2:1.4091,3:0.5394,4:1.0823,5:1.9829,6:0.9082,7:2.3266,8:2.0726,
   9:1.6849,10:0.7983,11:3.5190,12:1.6818,13:2.0393,14:3.6727,15:1.1531,16:1.8123}
def aj(j): return a[j] if j<=16 else 1.9
def Sfun(j):
    r=1.0;n=j;d=2
    while d*d<=n:
        if n%d==0:
            if d>2: r*=(d-1)/(d-2)
            while n%d==0: n//=d
        d+=1
    if n>2: r*=(n-1)/(n-2)
    return r
QS=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,
    101,103,107,109,113,127,131,137,139,149,151,157,163,167,173,179,181,191,193,197,199]
d=np.load("s443_cdf.npz")
G=d["G"]; obs=d["obs"]; L=float(d["L"]); tot=int(d["tot"])
print("新段 L=%.4f tot=%d"%(L,tot))
def rj(k,zmax):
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
res={}
for zmax in [23,47,97,199]:
    prod=1.0; out={}
    for k in range(1,101):
        rk=rj(k,zmax); Dk=2*C2*Sfun(k)/L
        prod*=(1-Dk*rk); out[2*k]=1-prod
    res[zmax]=out
# a_j 表式
prod=1.0; outa={}
for k in range(1,101):
    Dk=2*C2*Sfun(k)/L
    prod*=(1-Dk*(1+aj(k)/L)); outa[2*k]=1-prod
print("\n G   实测      a_j表式    err   | z=23     z=47     z=97     z=199")
for k,g in enumerate(G):
    gg=int(g)
    if gg in (2,4,6,8,10,12,16,20,30,40,50,60,80,100,140,200):
        o=obs[k]
        ea=(outa[gg]-o)/o*100
        line="%4d  %.6f  %.6f  %+6.2f%%"%(gg,o,outa[gg],ea)
        for zmax in [23,47,97,199]:
            line+="  %+6.2f%%"%((res[zmax][gg]-o)/o*100)
        print(line,flush=True)
def agg(which):
    errs=[]
    for k,g in enumerate(G):
        o=obs[k]
        if o>0.001:
            errs.append(abs(which[int(g)]-o)/o*100)
    return np.mean(errs),np.max(errs)
print("\n全程 mean/max:")
print("  a_j表式 : %.4f%% / %.4f%%"%agg(outa))
for zmax in [23,47,97,199]:
    print("  z=%3d   : %.4f%% / %.4f%%"%(zmax,*agg(res[zmax])))
