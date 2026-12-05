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
gm = g[m]; pm = p0[m]

QS = [3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,
      101,103,107,109,113,127,131,137,139,149,151,157,163,167,173,179,181,191,193,197,199]
J = 17
mask = gm >= 2*J
v = pm[mask] + 2*J
nj = int(mask.sum())
print("Nj=%d" % nj, flush=True)

# 每位布尔：p+2j 被 q 整除
I = {}
PQ = {}
for q in QS:
    b = ((v % q) == 0)
    I[q] = b
    PQ[q] = b.mean()

n = len(QS)
S1 = sum(PQ[q] for q in QS)
S2 = 0.0
two = []
for a in range(n):
    qa = QS[a]
    Ia = I[qa]
    for b in range(a+1, n):
        qb = QS[b]
        Pab = float(np.count_nonzero(Ia & I[qb]))/nj
        S2 += Pab
        two.append((qa, qb, Pab, PQ[qa]*PQ[qb], Pab/(PQ[qa]*PQ[qb]) if PQ[qa]*PQ[qb] > 0 else 0))

print("S1=%.6f  S2=%.6f" % (S1, S2), flush=True)
# 独立近似
ind = 1.0
for q in QS: ind *= (1-PQ[q])
print("prod(1-Pq) = %.6f" % ind)
# 一阶+二阶截断（union 概率）
print("1-S1+S2      = %.6f  (对 P(至少被一个整除) 的二阶截断)" % (1 - S1 + S2), flush=True)
print("P(至少一个) 实测 = %.6f" % (1 - 0.170215), flush=True)

# 二点累积：ln(obs/ind) 与 sum ln(1+Delta)
two.sort(key=lambda t: -abs(t[3]-t[2]))
print()
print("最大 15 对（按 |Pab-PqPq'|）: qa qb Pab PqPq' Pab/PqPq'")
for t in two[:15]:
    print("  %3d %3d  %.6f  %.6f  %.4f" % t)

lnobs = math.log(0.170215/ind)
sumd = 0.0
for qa,qb,Pab,pqpq,rt in two:
    d = (Pab - pqpq)/((1-PQ[qa])*(1-PQ[qb]))
    sumd += math.log(1+d) if d > -1 else 0
print()
print("ln(obs/ind) = %.6f" % lnobs)
print("sum ln(1+Delta) = %.6f" % sumd)
print("i.e. prod(1+Delta) = %.6f" % math.exp(sumd))

json.dump({"S1": S1, "S2": S2, "ind": float(ind), "lnobs": lnobs, "sumd": sumd,
           "top": [{"qa":a,"qb":b,"Pab":P,"pq":p,"ratio":r} for a,b,P,p,r in two[:40]]},
          open("/home/user/Doubao/chats/38457950053665538/s425_two.json", "w"), indent=1)
