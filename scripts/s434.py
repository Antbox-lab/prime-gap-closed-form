import numpy as np, math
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
D=np.array([2*C2*Sfun(i)/Leff for i in range(1,J)])
CVs={}
for q in QS:
    a=np.arange(1,q)[:,None]; i=np.arange(1,J)[None,:]
    inv2=pow(2,-1,q)
    M=np.where(i%q==0,1.0,(q-1)/(q-2))
    M=np.where(i%q==((-a*inv2)%q),0.0,M)
    CVs[q]=M
def W(q1,q2,mode):
    C1=CVs[q1]; C2m=CVs[q2]
    E=D[None,None,:]*C1[:,None,:]*C2m[None,:,:]
    if mode=="prod":
        return np.prod(1.0-E,axis=2)
    else:
        return np.exp(-E.sum(axis=2))
for mode in ["prod","exp"]:
    w=W(3,7,mode); tot=w.sum()
    out={}; mx=0
    for a in (1,2):
        for b in range(1,7):
            r=[x for x in range(1,21) if x%3==a%3 and x%7==b%7][0]
            dv=w[a-1,b-1]/tot*12-1; out[r]=dv; mx=max(mx,abs(dv))
    print("[%s] maxdev12=%.2f%%"%(mode,mx*100))
    print("   dev:",{k:round(v*100,2) for k,v in sorted(out.items())})
small=[3,5,7,11,13,17,19,23,29,31]
for mode in ["prod","exp"]:
    s=0;n=0
    for x in range(len(QS)):
        for y in range(x+1,len(QS)):
            q1,q2=QS[x],QS[y]
            if not(q1 in small and q2 in small): continue
            a=(-2*J)%q1;b=(-2*J)%q2
            if a==0 or b==0: continue
            w=W(q1,q2,mode); tot=w.sum()
            Pt=w[a-1,b-1]/tot
            P1=(w.sum(axis=1))[a-1]/tot; P2=(w.sum(axis=0))[b-1]/tot
            num=1-P1-P2+Pt; den=(1-P1)*(1-P2)
            if num<=0 or den<=0: continue
            s+=math.log(num/den); n+=1
    print("[%s] sumln1d(小模)=%+.6f  prod=%.5f  (n=%d)  目标0.030336/1.030801"%(mode,s,math.exp(s),n))
print("\n实测 J=17: {1:-5.51,2:-2.61,4:+23.0,5:0.38,8:2.49,10:14.98,11:-20.92,13:-3.22,16:-5.26,17:-4.55,19:22.26,20:-21.03}")
