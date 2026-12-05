import numpy as np
C2=0.6601618
QS=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,
    101,103,107,109,113,127,131,137,139,149,151,157,163,167,173,179,181,191,193,197,199]
a={1:0.0060,2:1.4091,3:0.5394,4:1.0823,5:1.9829,6:0.9082,7:2.3266,8:2.0726,
   9:1.6849,10:0.7983,11:3.5190,12:1.6818,13:2.0393,14:3.6727,15:1.1531,16:1.8123}
def aj(j): return a[j] if j<=16 else 1.9
def Sfun(j):
    r=1.0; n=j; d=2
    while d*d<=n:
        if n%d==0:
            if d>2: r*=(d-1)/(d-2)
            while n%d==0: n//=d
        d+=1
    if n>2: r*=(n-1)/(n-2)
    return r
def dev(J,L,mode):
    i=np.arange(1,J)
    if mode=="a":
        Di=np.array([2*C2*Sfun(t)/L*(1+aj(t)/L) for t in i])
    elif mode=="const":
        Di=np.array([2*C2*Sfun(t)/L for t in i])*1.070
    else:
        Di=np.array([2*C2*Sfun(t)/L for t in i])
    C={}
    for q in (3,7):
        aa=np.arange(1,q)[:,None]
        inv2=pow(2,-1,q)
        M=np.where(i[None,:]%q==0,1.0,(q-1)/(q-2))
        M=np.where(i[None,:]%q==((-aa*inv2)%q),0.0,M)
        C[q]=M
    w=np.prod(1.0-Di[None,None,:]*C[3][:,None,:]*C[7][None,:,:],axis=2)
    tot=w.sum()
    out={}; mx=0
    for x in (1,2):
        for y in range(1,7):
            r=[z for z in range(1,21) if z%3==x%3 and z%7==y%7][0]
            dv=w[x-1,y-1]/tot*12-1; out[r]=dv; mx=max(mx,abs(dv))
    return out,mx
for L in [19.66665,21.367]:
  print("=== L=%.4f ==="%L)
  for mode in ["raw","const","a"]:
    o,mx=dev(17,L,mode)
    print("  %-6s maxdev=%.2f%%  dev=%s"%(mode,mx*100,{k:round(v*100,1) for k,v in sorted(o.items())}))
print("\n实测 J=17: {1:-5.5,2:-2.6,4:+23.0,5:+0.4,8:+2.5,10:+15.0,11:-20.9,13:-3.2,16:-5.3,17:-4.6,19:+22.3,20:-21.0}")
