import numpy as np, math, json
X = 10**9
s = np.ones(X//2, bool); s[0] = False
for i in range(1, (int(X**0.5)+1)//2):
    if s[i]:
        p = 2*i+1
        s[(p*p)//2::p] = False
pr = np.concatenate([[2], 2*np.nonzero(s)[0]+1]).astype(np.int64)
g = np.diff(pr); p0 = pr[:-1]
m = p0 > 210
gm = g[m]; pm = p0[m]; N = len(gm)

QS = [3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,
      101,103,107,109,113,127,131,137,139,149,151,157,163,167,173,179,181,191,193,197,199]

J = 17
mask = gm >= 2*J
Pj = pm[mask] + 2*J          # 端点 p+2j
nj = int(mask.sum())
print("存活样本 Nj=%d" % nj, flush=True)

# 精确：不被任何 q<=199 整除
alive = np.ones(nj, bool)
PQ = {}
for q in QS:
    z = (Pj % q) == 0
    PQ[q] = z.mean()
    alive &= ~z
print("Nj=%d variants" % nj)
Psmall_obs = alive.mean()
Psmall_ind = 1.0
for q in QS:
    Psmall_ind *= (1.0 - PQ[q])
print()
print("P(不被任何 q<=199 整除 | 存活) 实测 = %.6f" % Psmall_obs)
print("prod(1-P_q) 独立近似            = %.6f" % Psmall_ind)
print("比值 obs/ind = %.5f   (即 q 间联合的净效应)" % (Psmall_obs/Psmall_ind))

# 对照：模型 fac1 乘积
d = json.load(open("/home/user/Doubao/chats/38457950053665538/s420_rate.json"))
f = d["fac_model"][str(J)]
rmod = 1.0
for q in QS: rmod *= f[str(q)]
# 模型的绝对小素数因子 = prod(1-1/(q-1)) * rmod
pbase = 1.0
for q in QS: pbase *= (1.0 - 1.0/(q-1))
print()
print("prod(1-1/(q-1)) = %.6f ; r_mod = %.6f ; 相乘 = %.6f" % (pbase, rmod, pbase*rmod))
print("实测 / (pbase*rmod) = %.5f" % (Psmall_obs/(pbase*rmod)))

# 也看 q<=23
alive2 = np.ones(nj, bool)
for q in [3,5,7,11,13,17,19,23]:
    alive2 &= ((Pj % q) != 0)
print()
for zc in (23, 47, 97, 199):
    a = np.ones(nj, bool); pi = 1.0
    for q in QS:
        if q <= zc:
            z = (Pj % q) == 0; pi *= (1-z.mean()); a &= ~z
    print("z=%3d  实测 %.6f  独立 %.6f  比 %.5f" % (zc, a.mean(), pi, a.mean()/pi))

json.dump({"Nj": nj, "Psmall_obs": float(Psmall_obs), "Psmall_ind": float(Psmall_ind),
           "ratio": float(Psmall_obs/Psmall_ind), "PQ": {str(k): float(v) for k, v in PQ.items()}},
          open("/home/user/Doubao/chats/38457950053665538/s424_small.json", "w"), indent=1)
