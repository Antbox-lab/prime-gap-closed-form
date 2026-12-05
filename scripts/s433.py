import numpy as np, math, json
C2=0.6601618; Leff=19.66665
QS=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,
    101,103,107,109,113,127,131,137,139,149,151,157,163,167,173,179,181,191,193,197,199]
J=17
def Sfun(j):
    r=1.0; n=j; d=2
    while d*d<=n:
        if n%d==0:
            if d>2: r*=(d-1)/(d-2)
            while n%d==0: n//=d
        d+=1
    if n>2: r*=(n-1)/(n-2)
    return r
S16=[Sfun(i) for i in range(1,J)]
def build(lam):
    D=np.array([2*C2*S16[i-1]/Leff for i in range(1,J)])*lam
    CVs={}
    for q in QS:
        a=np.arange(1,q)[:,None]; i=np.arange(1,J)[None,:]
        inv2=pow(2,-1,q)
        M=np.where(i%q==0,1.0,(q-1)/(q-2))
        M=np.where(i%q==((-a*inv2)%q),0.0,M)
        CVs[q]=M
    return D,CVs
def dev12(lam):
    D,CVs=build(lam)
    C1=CVs[3]; C2m=CVs[7]
    w=np.prod(1.0-D[None,None,:]*C1[:,None,:]*C2m[None,:,:],axis=2)
    tot=w.sum()
    out={}; mx=0
    for a in (1,2):
        for b in range(1,7):
            r=[x for x in range(1,21) if x%3==a%3 and x%7==b%7][0]
            dv=w[a-1,b-1]/tot*12-1
            out[r]=dv; mx=max(mx,abs(dv))
    return out,mx
def ln1d(lam,smallonly=True):
    D,CVs=build(lam)
    small=[3,5,7,11,13,17,19,23,29,31]
    s=0.0; n=0
    for x in range(len(QS)):
        for y in range(x+1,len(QS)):
            q1,q2=QS[x],QS[y]
            if smallonly and not(q1 in small and q2 in small): continue
            a=(-2*J)%q1; b=(-2*J)%q2
            if a==0 or b==0: continue
            C1=CVs[q1]; C2m=CVs[q2]
            w=np.prod(1.0-D[None,None,:]*C1[:,None,:]*C2m[None,:,:],axis=2)
            tot=w.sum()
            Pt=w[a-1,b-1]/tot
            P1=(w.sum(axis=1))[a-1]/tot; P2=(w.sum(axis=0))[b-1]/tot
            num=1-P1-P2+Pt; den=(1-P1)*(1-P2)
            if num<=0 or den<=0: continue
            s+=math.log(num/den); n+=1
    return s,n
print(" lam   maxdev12%   sumln1d(小模)   prod")
for lam in [1.00,1.03,1.06,1.09,1.12,1.15,1.20]:
    o,mx=dev12(lam)
    s,n=ln1d(lam)
    print("%.2f   %6.2f      %+.6f    %.5f  (n=%d)"%(lam,mx*100,s,math.exp(s),n),flush=True)
print("\n目标: maxdev12=23.00%,  sumln1d=0.030336 (1.030801)")
