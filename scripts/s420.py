import numpy as np, time, json

t0 = time.time()
X = 10**9
s = np.ones(X//2, bool); s[0] = False
for i in range(1, (int(X**0.5)+1)//2):
    if s[i]:
        p = 2*i+1
        s[(p*p)//2::p] = False
pr = np.concatenate([[2], 2*np.nonzero(s)[0]+1]).astype(np.int64)
del s
g = np.diff(pr); p0 = pr[:-1]
m = p0 > 210
gm = g[m]; pm = p0[m]
N = len(gm)
Leff = gm.mean()
print("N=%d  L_eff=%.5f  用时%.0fs" % (N, Leff, time.time()-t0), flush=True)

C2 = 0.6601618158468696
QS = [q for q in [3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,
                  101,103,107,109,113,127,131,137,139,149,151,157,163,167,173,179,181,
                  191,193,197,199] if q <= 199]
print("q 数 %d, 最大 %d" % (len(QS), QS[-1]), flush=True)

# D(i) 与闭式 Pcond / fac1（与 s419 同口径）
Kk = 200
spf = np.zeros(2*Kk+1, dtype=np.int64)
for i in range(2, 2*Kk+1):
    if spf[i] == 0:
        for jj in range(i, 2*Kk+1, i):
            if spf[jj] == 0: spf[jj] = i
def Sfun(k):
    mm = k; r = 1.0
    while mm > 1:
        p = spf[mm]
        while mm % p == 0: mm //= p
        if p > 2: r *= (p-1)/(p-2)
    return r
D = {i: 2*C2*Sfun(i)/Leff for i in range(0, Kk+1)}

def Pcond(j, q):
    inv2 = pow(2, -1, q); w = []
    for r in range(1, q):
        prod = 1.0; r0 = (-r*inv2) % q
        for i in range(1, j):
            if i % q == 0: c = 1.0
            elif i % q == r0: c = 0.0
            else: c = (q-1)/(q-2)
            prod *= (1.0 - D[i]*c)
        w.append(prod)
    t = sum(w)
    return {r+1: v/t for r, v in enumerate(w)}

def fac1(j, q):
    Pc = Pcond(j, q); r0 = (-2*j) % q
    base = 1.0 if j % q == 0 else (q-2)/(q-1)
    ped = 0.0 if r0 == 0 else Pc[r0]
    return (1.0-ped)/base, ped

Js = [17, 25, 34, 40, 50, 60]
masks = {}
for j in Js:
    masks[j] = gm >= 2*j
    print("j=%2d  N_j=%d (%.1f%%)" % (j, masks[j].sum(), 100*masks[j].sum()/N), flush=True)

hobs = {}
S = 1.0
for j in range(1, max(Js)+1):
    cnt = int((gm == 2*j).sum())
    h = (cnt/N)/S
    hobs[j] = h
    S *= (1-h)
print("h_obs: " + "  ".join("%d:%.5f" % (j, hobs[j]) for j in Js), flush=True)

out = {"N": N, "Leff": Leff, "hobs": {str(j): hobs[j] for j in Js}, "q": QS, "J": Js, "rate": {}, "fac_model": {}}

for j in Js:
    mk = masks[j]
    Pj = pm[mk]
    nj = int(mk.sum())
    ratej = {}; facj = {}
    for q in QS:
        pq = Pj % q
        hit = np.count_nonzero(((pq + 2*j) % q) == 0)
        ratej[q] = hit/nj
        f, ped = fac1(j, q)
        facj[q] = f
    out["rate"][str(j)] = ratej
    out["fac_model"][str(j)] = facj
    print("j=%d done %.0fs" % (j, time.time()-t0), flush=True)

json.dump(out, open("/home/user/Doubao/chats/38457950053665538/s420_rate.json", "w"), indent=1)
print("saved %.0fs" % (time.time()-t0))
