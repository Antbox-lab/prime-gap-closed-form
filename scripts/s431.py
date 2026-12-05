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
QS=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,
    101,103,107,109,113,127,131,137,139,149,151,157,163,167,173,179,181,191,193,197,199]
J=17
mask=gm>=2*J
v=pm[mask]+2*J
n=len(v)
out={}
print("  q   实测Pq        1/(q-1)      ratio      含义")
for q in QS:
    P=float((v%q==0).mean()); u=1.0/(q-1)
    out[q]={"Pq":P,"unif":u,"ratio":P/u}
    tag = "自由(端点)" if q>2*J else "有中间命中"
    print("%4d  %.6f  %.6f  %.4f   %s"%(q,P,u,P/u,tag),flush=True)
json.dump({str(k):v for k,v in out.items()},open("s431_Pq.json","w"),indent=1)
# 汇总
lo=[q for q in QS if q<=2*J]; hi=[q for q in QS if q>2*J]
import statistics
print("\nq<=34 (有中间命中): 平均 ratio=%.4f  n=%d"%(statistics.mean(out[q]["ratio"] for q in lo),len(lo)))
print("q> 34 (端点自由)  : 平均 ratio=%.4f  n=%d"%(statistics.mean(out[q]["ratio"] for q in hi),len(hi)))
print("q>100            : 平均 ratio=%.4f"%statistics.mean(out[q]["ratio"] for q in QS if q>100))
