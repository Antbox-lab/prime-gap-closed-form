import numpy as np, json, math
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
D=np.array([2*C2*Sfun(i)/Leff for i in range(1,J)])   # i=1..16
def CV(q):
    # c matrix shape (q-1, 16) for a=1..q-1, i=1..16
    a=np.arange(1,q)[:,None]; i=np.arange(1,J)[None,:]
    inv2=pow(2,-1,q)
    M=np.where(i%q==0, 1.0, (q-1)/(q-2))
    M=np.where(i%q==((-a*inv2)%q), 0.0, M)
    return M
CVs={q:CV(q) for q in QS}
def pair_model(q1,q2):
    C1=CVs[q1]; C2m=CVs[q2]
    w=np.prod(1.0 - D[None,None,:]*C1[:,None,:]*C2m[None,:,:], axis=2)  # (q1-1,q2-1)
    tot=w.sum()
    a=(-2*J)%q1; b=(-2*J)%q2
    ia=a-1 if a!=0 else None; ib=b-1 if b!=0 else None
    Ptarget=w[ia,ib]/tot if (ia is not None and ib is not None) else 0.0
    e1=w.sum(axis=1)/tot; e2=w.sum(axis=0)/tot
    Pq1=e1[ia] if ia is not None else 0.0
    Pq2=e2[ib] if ib is not None else 0.0
    return Ptarget,Pq1,Pq2
rows=[]
for x in range(len(QS)):
    for y in range(x+1,len(QS)):
        q1,q2=QS[x],QS[y]
        Pt,P1,P2=pair_model(q1,q2)
        if Pt<=0 or P1<=0 or P2<=0:
            rows.append((q1,q2,Pt,P1,P2,None,None)); continue
        ratio=Pt/(P1*P2)
        rows.append((q1,q2,Pt,P1,P2,ratio,math.log(ratio)))
ok=[r for r in rows if r[6] is not None]
sumd=sum(r[6] for r in ok)
print("pairs total=%d ok=%d"%(len(rows),len(ok)),flush=True)
print("model sum ln(P/ind) = %.6f"%sumd,flush=True)
print("measured sum  = 0.029236 ; measured 1.0297 (小素数层)",flush=True)
print("model prod = %.6f"%(math.exp(sumd)),flush=True)
top=sorted(ok,key=lambda r:-abs(r[6]))[:12]
print("\ntop12 |ln|:")
for q1,q2,Pt,P1,P2,ra,lg in top:
    print("  (%3d,%3d) P=%.6f P1P2=%.6f ratio=%.4f ln=%+.5f"%(q1,q2,Pt,P1*P2,ra,lg),flush=True)
# 与实测 s425 的几个对对照
print("\n对实测: (3,7)=1.1275 (3,13)=1.1022 (3,11)=0.9708 (5,11)=1.0581 (5,7)=1.0354 (7,11)=1.0231 (3,5)=1.0010")
json.dump({"sumd":sumd,"prod":math.exp(sumd),"rows":[[int(a),int(b),float(c),float(d),float(e),float(f) if f else None,float(g) if g else None] for a,b,c,d,e,f,g in rows]},open("s430_dualall.json","w"))
print("saved")
