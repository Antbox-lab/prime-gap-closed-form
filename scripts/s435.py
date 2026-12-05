import numpy as np, math
C2=0.6601618; Leff=19.66665
def Sfun(j):
    r=1.0; n=j; d=2
    while d*d<=n:
        if n%d==0:
            if d>2: r*=(d-1)/(d-2)
            while n%d==0: n//=d
        d+=1
    if n>2: r*=(n-1)/(n-2)
    return r
def dev(J,lam):
    D=np.array([2*C2*Sfun(i)/Leff for i in range(1,J)])*lam
    C={}
    for q in (3,7):
        a=np.arange(1,q)[:,None]; i=np.arange(1,J)[None,:]
        inv2=pow(2,-1,q)
        M=np.where(i%q==0,1.0,(q-1)/(q-2))
        M=np.where(i%q==((-a*inv2)%q),0.0,M)
        C[q]=M
    w=np.prod(1.0-D[None,None,:]*C[3][:,None,:]*C[7][None,:,:],axis=2)
    tot=w.sum()
    mx=0
    for a in (1,2):
        for b in range(1,7):
            mx=max(mx,abs(w[a-1,b-1]/tot*12-1))
    return mx*100
targets={17:23.00,22:7.76,25:23.04,29:23.78}
print("  J   实测maxdev   解出lam     J/(J-1)     lam*(J-1)/J")
for J,tg in targets.items():
    lo,hi=0.9,1.30
    for _ in range(60):
        mid=(lo+hi)/2
        if dev(J,mid)<tg: lo=mid
        else: hi=mid
    lam=(lo+hi)/2
    print("%3d   %6.2f%%    %.5f    %.5f     %.5f"%(J,tg,lam,J/(J-1),lam*(J-1)/J),flush=True)
print("\n若 lam 恒为常数 -> 最后一列应随 J 单调变；若 lam=J/(J-1) -> 最后一列恒 ~1")
