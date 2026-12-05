import numpy as np, json
X=10**9
s=np.ones(X//2,bool); s[0]=False
for i in range(1,(int(X**0.5)+1)//2):
    if s[i]:
        p=2*i+1; s[(p*p)//2::p]=False
pr=np.concatenate([[2],2*np.nonzero(s)[0]+1]).astype(np.int64)
g=np.diff(pr); p0=pr[:-1]
m0=p0>210
pm=p0[m0]; gm=g[m0]
out={}
print("  J      n      P3      P7      P5    |dev21|max  dev_0(3)  dev_0(7)")
for J in range(13,31):
    mask=gm>=2*J
    n=int(mask.sum())
    if n<200000: 
        print("%3d  %8d  -- too few"%(J,n)); continue
    v=pm[mask]; vj=v+2*J
    P3=float((vj%3==0).mean()); P7=float((vj%7==0).mean()); P5=float((vj%5==0).mean())
    # 窗口计数不平衡（i=1..J-1 各模类计数）
    cnt3=[sum(1 for i in range(1,J) if i%3==a) for a in range(3)]
    cnt7=[sum(1 for i in range(1,J) if i%7==a) for a in range(7)]
    rv=v%21
    adm=[r for r in range(1,21) if r%3 and r%7]
    dev=[abs(float((rv==r).mean())*12-1) for r in adm]
    # 类0（即被3整除的类，非admissible）的偏移只能从余数看：用 v%3==0 与 1/3 比
    d0_3=(P3-1/3)*100; d0_7=(P7-1/7)*100
    out[J]={"n":n,"P3":round(P3,6),"P7":round(P7,6),"P5":round(P5,6),
            "maxdev21":round(max(dev)*100,2),"cnt3":cnt3,"cnt7":cnt7,
            "d0_3":round(d0_3,2),"d0_7":round(d0_7,2)}
    print("%3d %8d  %.5f  %.5f  %.5f   %6.2f%%   %+7.2f   %+7.2f  |c3=%s c7=%s"%(
        J,n,P3,P7,P5,max(dev)*100,d0_3,d0_7,cnt3,cnt7),flush=True)
json.dump(out,open("s428_P3scan.json","w"),indent=1)
print("saved")
