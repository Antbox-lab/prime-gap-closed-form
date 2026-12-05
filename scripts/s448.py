import numpy as np
C2=0.6601618158468696
QS=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113,127,131,137,139,149,151,157,163,167,173,179,181,191,193,197,199]
def Sfun(k):
    s=1.0
    for p in QS:
        if k%p==0: s*=(p-1)/(p-2)
    return s
A=np.load("s446_A.npy")  # 100 项反解
tab={1:0.0060,2:1.4091,3:0.5394,4:1.0823,5:1.9829,6:0.9082,7:2.3266,8:2.0726,9:1.6849,10:0.7983,11:3.5190,12:1.6818,13:2.0393,14:3.6727,15:1.1531,16:1.8123}
segs=[]
for f in ["s443_cdf.npz","s445_6.npz","s445_9.npz"]:
    d=np.load(f); segs.append((d["G"],d["obs"],float(d["L"])))
def build(ajfun):
    out=[]
    for G,obs,L in segs:
        prod=1.0; errs=[]
        for k in range(1,101):
            D=2*C2*Sfun(k)/L
            prod*=(1-D*(1+ajfun(k)/L)); cdf=1-prod
            o=obs[k-1]
            if o>0.001: errs.append(abs(cdf-o)/o*100)
        out.append((np.mean(errs),np.max(errs)))
    return out
def show(name,fn):
    r=build(fn)
    tot=np.mean([x[0] for x in r]); mx=max(x[1] for x in r)
    print("%-34s mean=%.4f%% max=%.4f%%  |  %.4f/%.4f %.4f/%.4f %.4f/%.4f"%(name,tot,mx,
        r[0][0],r[0][1],r[1][0],r[1][1],r[2][0],r[2][1]))
print("a_j 方案对比（三段）：\n")
show("原表+1.9(j>16)", lambda k: tab.get(k,1.9))
show("原表+反解(j>16)", lambda k: tab.get(k,A[k-1] if k<=100 else 1.9))
show("原表+反解(只到40,后1.9)", lambda k: tab.get(k,A[k-1] if k<=40 else 1.9))
print("\nj>16 常数扫描（前16用原表）：")
for c in [1.9,2.2,2.4,2.6,2.8,3.0,3.2,3.5]:
    show("前16原表 + %.1f"%c, lambda k,c=c: tab.get(k,c))
print("\nj=17..40 用反解的逐项值：")
print(np.round(A[16:40],2))
print("\nj=41..100 反解（噪声大）:")
print(np.round(A[40:100],2))
