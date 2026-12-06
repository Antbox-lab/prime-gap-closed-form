"""fig4: beta_j = a_j*S(j)/L for five segments (universal curve)"""
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

C2 = 0.6601618158468696; TWC = 2*C2
QS = (3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113)
def Sf(k):
    s = 1.0
    for p in QS:
        if p > k: break
        if k % p == 0: s *= (p-1)/(p-2)
    return s
S = np.array([Sf(j) for j in range(1, 101)])
SEGS = ["s357_cdf100","s443_cdf","s445_6","s445_9","s457_10"]

fig, ax = plt.subplots(figsize=(6.4, 4.0))
B = []
for s in SEGS:
    d = np.load(f"data/{s}.npz"); L = float(d["L"]); c = d["obs"]; h = np.zeros(100)
    for j in range(1, 101):
        Pprev = 1 - (c[j-2] if j >= 2 else 0.0); Pj = 1 - c[j-1]
        h[j-1] = (Pprev - Pj)/Pprev
    b = (h/(TWC*S/L) - 1)*S
    B.append(b)
    ax.plot(np.arange(1, 101), b, lw=0.7, alpha=0.55, color="0.55")
B = np.array(B)
ax.plot(np.arange(1, 101), B.mean(0), lw=1.8, color="C3", label=r"mean of 5 segments")
ax.axhline(0.13, ls="--", lw=1.0, color="C0", label=r"const $a_j=3.0$ ($\beta\approx0.13$)")
ax.set_xscale("log")
ax.set_xlabel("j   (gap $G=2j$)")
ax.set_ylabel(r"$\beta_j=(r_j-1)S(j)$")
ax.set_title(r"$\beta_j$ is a universal curve, not a constant", fontsize=10)
ax.legend(fontsize=8, loc="lower right")
ax.grid(alpha=0.25, which="both", lw=0.4)
ax.set_xlim(1, 100); ax.set_ylim(0, 0.45)
fig.tight_layout()
fig.savefig("paper/figures/fig4_beta.png", dpi=170)
print("saved")
