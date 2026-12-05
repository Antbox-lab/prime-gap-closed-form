import numpy as np
C2=0.6601618158468696
QS=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113,127,131,137,139,149,151,157,163,167,173,179,181,191,193,197,199]
def Sfun(k):
    s=1.0
    for p in QS:
        if k%p==0: s*=(p-1)/(p-2)
    return s
A=np.load("s446_A.npy")
tab={1:0.0060,2:1.4091,3:0.5394,4:1.0823,5:1.9829,6:0.9082,7:2.3266,8:2.0726,9:1.6849,10:0.7983,11:3.5190,12:1.6818,13:2.0393,14:3.6727,15:1.1531,16:1.8123}
def aj(k): return tab[k] if k<=16 else (A[k-1] if k<=40 else 1.9)
alld=[np.load("s443_cdf.npz"),np.load("s445_6.npz"),np.load("s445_9.npz")]
tsum=sum(d["tot"] for d in alld); osum=np.zeros(100)
for d in alld: osum+=d["obs"]*d["tot"]
oall=osum/tsum
Leff=sum(d["tot"]*float(d["L"]) for d in alld)/tsum
G=np.array(alld[0]["G"],float)
# 闭式
prod=1.0; mall=[]
for k in range(1,101):
    D=2*C2*Sfun(k)/Leff
    prod*=(1-D*(1+aj(k)/Leff)); mall.append(1-prod)
mall=np.array(mall)
print("合并 n=%d  L_eff=%.4f"%(tsum,Leff))
print("\n G   hazard实测   hazard闭式   差      | CDF差")
hi=[]
for i in range(1,100):
    fo=oall[i]-oall[i-1]; so=1-oall[i-1]; ho=fo/so
    fm=mall[i]-mall[i-1]; sm=1-mall[i-1]; hm=fm/sm
    e=(hm-ho)/ho*100
    cc=(mall[i]-oall[i])/oall[i]*100
    hi.append(abs(e))
    if 2*i+2 in (4,6,8,12,16,20,24,30,40,50,60,80,100,140,200) or i<6:
        print("%4d   %.6f    %.6f  %+7.3f%%  | %+7.3f%%"%(G[i],ho,hm,e,cc))
print("\nhazard 残差: mean %.3f%%  max %.3f%%"%(np.mean(hi),np.max(hi)))
print("CDF    残差: mean %.4f%%  max %.4f%%"%(
    np.mean(np.abs((mall-oall)/oall*100)),np.max(np.abs((mall-oall)/oall*100))))
# 只 G<=100
sel=[i for i in range(1,50)]
eh=[abs((mall[i]-mall[i-1])/(1-mall[i-1])-(oall[i]-oall[i-1])/(1-oall[i-1]))/((oall[i]-oall[i-1])/(1-oall[i-1]))*100 for i in sel]
print("\n仅 G<=100 (25 档): hazard mean %.3f%% max %.3f%%"%(np.mean(eh),np.max(eh)))
