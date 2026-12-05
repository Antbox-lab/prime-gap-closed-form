import numpy as np
C2=0.6601618158468696
ALLq=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,
    101,103,107,109,113,127,131,137,139,149,151,157,163,167,173,179,181,191,193,197,199,
    211,223,227,229,233,239,241,251,257,263,269,271,277,281,283,293,307,311,313,317,
    331,337,347,349,353,359,367,373,379,383,389,397,401,409,419,421,431,433,439,443,
    449,457,461,463,467,479,487,491,499]
def Sfun(j):
    r=1.0;n=j;d=2
    while d*d<=n:
        if n%d==0:
            if d>2: r*=(d-1)/(d-2)
            while n%d==0: n//=d
        d+=1
    if n>2: r*=(n-1)/(n-2)
    return r
L=21.357
d=np.load("s357_cdf100.npz")
G=d["G"]; obs=d["obs"]
def run(zmax,verbose=False):
    QS=[q for q in ALLq if q<=zmax]
    prod=1.0; errs=[]; rows=[]
    for k in range(1,51):
        if k==1: rk=1.0
        else:
            i=np.arange(1,k)
            Di=np.array([2*C2*Sfun(t)/L for t in i])
            rk=1.0
            for q in QS:
                aa=np.arange(1,q)[:,None]
                inv2=pow(2,-1,q)
                cc=np.where(i[None,:]%q==0,1.0,(q-1)/(q-2))
                cc=np.where(i[None,:]%q==((-aa*inv2)%q),0.0,cc)
                w=np.prod(1-Di[None,:]*cc,axis=1)
                aw=(-2*k)%q
                Pq=w[aw-1]/w.sum() if aw!=0 else 0.0
                beta=1.0 if k%q==0 else (q-2)/(q-1)
                rk*=(1-Pq)/beta
        Dk=2*C2*Sfun(k)/L
        prod*=(1-Dk*rk)
        c=1-prod
        idx=np.where(G==2*k)[0]
        if idx.size:
            o=obs[idx[0]]
            if o>0.001: errs.append(abs(c-o)/o*100)
            rows.append((2*k,o,c))
    return np.mean(errs),np.max(errs),rows
print("  z     mean err   max err    G=2 err   G=4 err   G=12 err")
for zmax in [13,17,23,29,37,47,61,97,139,199,499]:
    m,mx,rows=run(zmax)
    def g(gv):
        for a,b,c in rows:
            if a==gv: return (c-b)/b*100
        return 0
    print("%4d   %.4f%%   %.4f%%   %+7.3f%%  %+7.3f%%  %+7.3f%%"%(zmax,m,mx,g(2),g(4),g(12)))
