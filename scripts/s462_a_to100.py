"""s462: 把 a_j 从 j<=40 推到 j<=100（零新筛，复用五段已有 CDF 到 G=200）
反解：r_j=(P_{j-1}-P_j)/(D_j P_{j-1}),  a_j=L(r_j-1),  D_j=2C2*S(j)/L
误差：按二项 δN=sqrt(N_j+N_{j-1}) 传到 a_j
"""
import numpy as np, json

C2 = 0.6601618158468696
TWC = 2 * C2
QS = (3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113)

def Sf(k):
    s = 1.0
    for p in QS:
        if p > k:
            break
        if k % p == 0:
            s *= (p-1)/(p-2)
    return s

SEGS = ["s357_cdf100", "s443_cdf", "s445_6", "s445_9", "s457_10"]

def solve(CDF, L, tot, J=100):
    a = np.zeros(J); ea = np.zeros(J)
    Nprev = tot * 1.0
    for j in range(1, J+1):
        Pprev = 1 - CDF[j-2] if j >= 2 else 1.0
        Pj = 1 - CDF[j-1]
        Nprev = tot * Pprev
        Nj = tot * Pj
        dN = np.sqrt(max(Nprev + Nj, 1.0))
        D = TWC * Sf(j) / L
        dP = (Nprev - Nj) / tot
        r = dP / (D * Pprev)
        a[j-1] = L * (r - 1)
        ea[j-1] = L * (dN / tot) / (D * Pprev)     # 只计计数涨落
        Nprev = Nj
    return a, ea

if __name__ == "__main__":
    A = []; E = []; Ls = []; tots = []
    for s in SEGS:
        d = np.load(f"data/{s}.npz")
        L = float(d["L"]); tot = float(d["tot"]); cdf = d["obs"]
        a, ea = solve(cdf, L, tot)
        A.append(a); E.append(ea); Ls.append(L); tots.append(tot)
        print(f"{s:14s} L={L:.4f} n={tot:,.0f}")
    A = np.array(A); E = np.array(E)
    mean = A.mean(0); sd = A.std(0)
    emean = E.mean(0) / np.sqrt(len(SEGS))
    relsd = sd / np.maximum(np.abs(mean), 1e-9)

    print("\n  j   G    mean a   sd a   relsd   e_stat   n_gap")
    for j in range(1, 101):
        G = 2*j
        d = np.load(f"data/{SEGS[1]}.npz"); tot = float(d["tot"]); cdf = d["obs"]
        Ng = tot * ((1-cdf[j-2] if j >= 2 else 1.0) - (1-cdf[j-1]))
        if j <= 40 or j % 5 == 0:
            print(f"{j:4d} {G:4d}  {mean[j-1]:7.3f} {sd[j-1]:6.3f} {relsd[j-1]*100:6.1f}% {emean[j-1]:7.3f} {Ng:9.0f}")

    # 分段汇总
    print("\n[汇总] 段            均值a    段内relsd均  max relsd")
    for lo, hi, name in [(1,16,"j1-16"),(17,40,"j17-40"),(41,60,"j41-60"),(61,80,"j61-80"),(81,100,"j81-100")]:
        sl = slice(lo-1, hi)
        print(f"{name:8s} {mean[sl].mean():8.3f} {relsd[sl].mean()*100:10.1f}% {relsd[sl].max()*100:9.1f}%")

    np.savez("data/s462_a100.npz", A=A, E=E, mean=mean, sd=sd, Ls=np.array(Ls), tots=np.array(tots))
    print("\nsaved data/s462_a100.npz")
