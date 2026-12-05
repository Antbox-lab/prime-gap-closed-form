import numpy as np, math, json
t0 = 0
X = 10**9
s = np.ones(X//2, bool); s[0] = False
for i in range(1, (int(X**0.5)+1)//2):
    if s[i]:
        p = 2*i+1
        s[(p*p)//2::p] = False
pr = np.concatenate([[2], 2*np.nonzero(s)[0]+1]).astype(np.int64)
isP = s
g = np.diff(pr); p0 = pr[:-1]
m = p0 > 210
gm = g[m]; pm = p0[m]; N = len(gm)
Leff = gm.mean()
logx = math.log(X)

def ispr(v):
    idx = v >> 1
    out = np.zeros(len(v), bool)
    ok = idx < len(isP)
    out[ok] = isP[idx[ok]]
    return out

# 两端素（p 与 p+34）
both = ispr(pm + 34)
Nb = int(both.sum())
print("N=%d  both(p,p+34素)=%d (%.5f)  %.0fs" % (N, Nb, Nb/N, t0), flush=True)

rows = []
Kpred = 1.0
for i in range(1, 17):
    v = pm + 2*i
    ok = ispr(v)
    A = ok.mean()                     # P(p+2i 素 | p 素)
    B = ok[both].mean()               # P(p+2i 素 | p 素, p+34素)
    Kpred *= (1.0 - B)
    rows.append({"i": i, "A": A, "B": B, "BA": B/A if A > 0 else None})
    print("i=%2d  A=%.5f  B=%.5f  B/A=%.4f" % (i, A, B, B/A if A > 0 else 0), flush=True)

print()
print("prod(1-B_i) = %.6f" % Kpred)
print("prod(1-A_i) = %.6f" % np.prod([1-r["A"] for r in rows]))
print("实测 K_17 = 0.196810 ; 0.9034^16 = %.6f" % (0.9034**16))
json.dump({"N": N, "Nb": Nb, "Leff": Leff, "rows": rows, "Kpred": Kpred,
           "KprodA": float(np.prod([1-r["A"] for r in rows]))},
          open("/home/user/Doubao/chats/38457950053665538/s423_bits.json", "w"), indent=1)
