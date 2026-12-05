import numpy as np, time, json
t0 = time.time()
X = 10**9
s = np.ones(X//2, bool); s[0] = False
for i in range(1, (int(X**0.5)+1)//2):
    if s[i]:
        p = 2*i+1
        s[(p*p)//2::p] = False
pr = np.concatenate([[2], 2*np.nonzero(s)[0]+1]).astype(np.int64)
isP = s  # isP[i] = (2i+1 素)
del s
g = np.diff(pr); p0 = pr[:-1]
m = p0 > 210
gm = g[m]; pm = p0[m]; N = len(gm)
Leff = gm.mean()
Lx = 1.03608*np.log(X) - 0.75029
C2 = 0.6601618158468696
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

def isprime_arr(v):
    # v 奇数 int64 数组 -> bool
    idx = v >> 1
    out = np.zeros(len(v), bool)
    ok = idx < len(isP)
    out[ok] = isP[idx[ok]]
    return out

print("N=%d Leff=%.4f Lx=%.4f  %.0fs" % (N, Leff, Lx, time.time()-t0), flush=True)

res = {}
for J in [17, 25, 34, 40, 50, 60]:
    v = pm + 2*J
    ok = isprime_arr(v)
    # p+2J 素 且 中间全合：中间全合 = g>=2J
    surv = gm >= 2*J
    both = ok & surv
    Dobs = both.sum()/N                       # 无条件：p 素, 中间全合, p+2J 素
    Dobs_raw = ok.sum()/N                     # 无条件：p 素, p+2J 素（不管中间）
    for Ln, L in (("Leff", Leff), ("Lx", Lx)):
        Dm = 2*C2*Sfun(J)/L
        res["%d_%s" % (J, Ln)] = {"Dmodel": Dm, "ratio_haz": Dobs/Dm, "ratio_raw": Dobs_raw/Dm,
                                  "Dobs": Dobs, "Dobs_raw": Dobs_raw}
    print("j=%2d S=%.4f  Dobs(含中间)=%.6f Dobs_raw(仅两端)=%.6f  raw/mod(Leff)=%.4f raw/mod(Lx)=%.4f  %.0fs"
          % (J, Sfun(J), Dobs, Dobs_raw, Dobs_raw/(2*C2*Sfun(J)/Leff),
             Dobs_raw/(2*C2*Sfun(J)/Lx), time.time()-t0), flush=True)

json.dump({"N": N, "Leff": Leff, "Lx": Lx, "res": res},
          open("/home/user/Doubao/chats/38457950053665538/s421_D.json", "w"), indent=1)
print("done %.0fs" % (time.time()-t0))
