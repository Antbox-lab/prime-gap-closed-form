import numpy as np, json
C2=0.6601618; Leff=19.66665
def Sfun(j):
    r=1.0; n=j; d=2
    while d*d<=n:
        if n%d==0:
            if d>2: r*= (d-1)/(d-2)
            while n%d==0: n//=d
        d+=1
    if n>2: r*=(n-1)/(n-2)
    return r
def cfun(i,r,q):
    if i%q==0: return 1.0
    inv2=pow(2,-1,q)
    if i%q == ((-r*inv2)%q): return 0.0
    return (q-1)/(q-2)
def model(J,q1,q2,devs):
    adm1=[a for a in range(1,q1)]; adm2=[b for b in range(1,q2)]
    W={}
    for a in adm1:
        for b in adm2:
            w=1.0
            for i in range(1,J):
                Di=2*C2*Sfun(i)/Leff
                c=cfun(i,a,q1)*cfun(i,b,q2)
                w*= (1-Di*c)
            W[(a,b)]=w
    tot=sum(W.values())
    out={}
    for (a,b),w in W.items():
        out[(a,b)]=w/tot
    return out,tot
res={}
for J in [17,22,25,29]:
    P,tot=model(J,3,7,None)
    adm=[(a,b) for a in (1,2) for b in range(1,7)]
    line={}
    mx=0
    for (a,b) in adm:
        # CRT r in 1..20 with r%3==a, r%7==b
        r=[x for x in range(1,21) if x%3==a%3 and x%7==b%7][0]
        line[r]=round(P[(a,b)]*12-1,4)
        mx=max(mx,abs(P[(a,b)]*12-1))
    res[J]={"dev_model":dict(sorted(line.items())),"maxdev":round(mx*100,2),"tot":tot}
    print("J=%d  model dev%%: %s  max=%.2f%%"%(J,{k:round(v*100,2) for k,v in sorted(line.items())},mx*100),flush=True)
json.dump({str(k):v for k,v in res.items()},open("s429_dualw.json","w"),indent=1)
print("---vs 实测---")
print("J=17 实测: {1:-5.51,2:-2.61,4:+23.0,5:0.38,8:2.49,10:14.98,11:-20.92,13:-3.22,16:-5.26,17:-4.55,19:22.26,20:-21.03}")
print("J=22 实测 max=7.76%    J=25 实测: {1:6.93,5:23.04,8:20.42,13:-11.09,17:-7.86}")
print("J=29 实测: {1:13.87,4:20.12,10:12.91,16:17.93,11:-23.2,17:-23.78}")
