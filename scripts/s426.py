import numpy as np, json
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
surv = gm >= 34

def dist(mod, arr):
    r = arr % mod
    return np.bincount(r, minlength=mod)/len(arr)

print("=== mod 21 ===")
for tag, arr in (("all p", pm), ("g>=34", pm[surv])):
    d = dist(21, arr)
    adm = [r for r in range(1, 21) if r % 3 and r % 7]
    print("%s  admissible=%d  sum=%.5f" % (tag, len(adm), d[adm].sum()))
    line = "  ".join("%2d:%.4f" % (r, d[r]) for r in adm)
    print("  " + line)
    k = 1.0/len(adm)
    print("  偏离(相对 1/12): " + "  ".join("%2d:%+.1f%%" % (r, 100*(d[r]/k-1)) for r in adm))

print()
print("=== mod 39 ===")
for tag, arr in (("all p", pm), ("g>=34", pm[surv])):
    d = dist(39, arr)
    adm = [r for r in range(1, 39) if r % 3 and r % 13]
    k = 1.0/len(adm)
    print("%s  admissible=%d" % (tag, len(adm)))
    print("  偏离: " + "  ".join("%2d:%+.1f%%" % (r, 100*(d[r]/k-1)) for r in adm))

print()
print("=== 用格点分布重算 (3,7) 比 ===")
d = dist(21, pm[surv])
P3 = sum(d[r] for r in range(21) if r % 3 == 2)
P7 = sum(d[r] for r in range(21) if r % 7 == 1)
P37 = d[8]
print("P3(≡2)=%.5f  P7(≡1)=%.5f  P37(r=8)=%.5f" % (P3, P7, P37))
print("比 = %.4f  (s425 实测 %.4f)" % (P37/(P3*P7), 0.085409/(0.4615*0.1642)))

print()
print("=== mod 15 ===")
for tag, arr in (("all p", pm), ("g>=34", pm[surv])):
    d15 = dist(15, arr)
    adm = [r for r in range(1, 15) if r % 3 and r % 5]
    k = 1.0/len(adm)
    print("%s  " % tag + "  ".join("%2d:%+.1f%%" % (r, 100*(d15[r]/k-1)) for r in adm))
