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
print("pool",len(pm),flush=True)
adm=[r for r in range(1,21) if r%3 and r%7]
res={}
for J in [17,21,25,29,34]:
    mask=gm>=2*J
    v=pm[mask]; n=len(v); vj=v+2*J
    rv=v%21
    freq={int(r):float((rv==r).sum())/n for r in adm}
    dev={int(r):round((freq[r]*len(adm)-1)*100,2) for r in adm}
    pairs={}
    for (q,qq) in [(3,7),(3,13),(3,11),(3,5),(5,11),(5,7),(7,11)]:
        a=(vj%q==0); b=(vj%qq==0)
        Pq=a.mean(); Pqq=b.mean(); P2=(a&b).mean()
        pairs["%d,%d"%(q,qq)]={"Pq":round(float(Pq),6),"Pqq":round(float(Pqq),6),
            "P2":round(float(P2),6),"ratio":round(float(P2)/(Pq*Pqq),4),
            "PqPqq":round(float(Pq*Pqq),6),"absvsim":round(float(P2)*qq*q,6)}
    res[J]={"n":n,"freq":{k:round(x,6) for k,x in freq.items()},"dev":dev,"pairs":pairs}
    print("J=%d n=%d"%(J,n),flush=True)
    print("  dev%:",dev,flush=True)
    print("  ratios:",{k:v["ratio"] for k,v in pairs.items()},flush=True)
    # 均匀基准 1/(q-1)/(q'-1) 的比
    print("  vs uniform:",{k:round(v["P2"]/((1/(int(k.split(',')[0])-1))*(1/(int(k.split(',')[1])-1))),4) for k,v in pairs.items()},flush=True)
json.dump(res,open("s427_grid3.json","w"),indent=1)
print("saved",flush=True)
