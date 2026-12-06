"""s463: 留一段交叉验证——r_j 是跨段稳定的量，a_j 不是
   train = 其余四段反解的 r_j 平均；test = 本段
   对照 = 常数口径 a_j=3.0 (j>40)
   输出：G<=200 的逐 G 相对残差 rms / max
"""
import numpy as np

C2 = 0.6601618158468696; TWC = 2*C2
QS = (3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113)
def Sf(k):
    s = 1.0
    for p in QS:
        if p > k: break
        if k % p == 0: s *= (p-1)/(p-2)
    return s

SEGS = ["s357_cdf100","s443_cdf","s445_6","s445_9","s457_10"]
D = {s: np.load(f"data/{s}.npz") for s in SEGS}
Ls = {s: float(D[s]["L"]) for s in SEGS}
tots = {s: float(D[s]["tot"]) for s in SEGS}
J = 100
S = np.array([Sf(j) for j in range(1, J+1)])

def harv(cdf, tot, J=100):
    """逐齿实测 hazard h_j = dP/P_prev"""
    h = np.zeros(J); n = np.zeros(J)
    for j in range(1, J+1):
        Pprev = 1 - (cdf[j-2] if j >= 2 else 0.0)
        Pj = 1 - cdf[j-1]
        h[j-1] = (Pprev - Pj) / Pprev
        n[j-1] = tot * (Pprev - Pj)
    return h, n

R = {}
for s in SEGS:
    h, n = harv(D[s]["obs"], tots[s])
    Dj = TWC * S / Ls[s]
    R[s] = h / Dj            # r_j = h/D
    print(f"{s:12s} L={Ls[s]:.4f}  r_41-60={R[s][40:60].mean():.4f}  r_81-100={R[s][80:100].mean():.4f}")

print("\n[留一段]  test段     口径            rms_pp  max_pp  (绝对百分点, G<=200)")
res = {}
for s in SEGS:
    others = [x for x in SEGS if x != s]
    r_train = np.mean([R[x] for x in others], 0)
    L = Ls[s]; cdf = D[s]["obs"]
    Dj = TWC * S / L
    # 口径A: 搬 r_j（train 平均）
    PA = 1 - np.cumprod(1 - Dj * r_train)
    # 口径B: 常数 a=3.0 for j>40，j<=40 用 train
    rB = r_train.copy()
    rB[40:] = 1 + 3.0 / L
    PB = 1 - np.cumprod(1 - Dj * rB)
    eA = np.abs(PA - cdf) * 100
    eB = np.abs(PB - cdf) * 100
    res[s] = (eA, eB)
    print(f"{s:12s} r_j搬过去      {np.sqrt((eA**2).mean()):6.3f} {eA.max():6.3f}")
    print(f"{'':12s} 常数a=3.0      {np.sqrt((eB**2).mean()):6.3f} {eB.max():6.3f}")

print("\n[逐j] 五段 r_j 均值与离散（j=41..100 每5个）")
for j in list(range(1,41,6))+list(range(45,101,5)):
    v = np.array([R[s][j-1] for s in SEGS])
    print(f"j={j:3d} G={2*j:3d}  r={v.mean():.4f} sd={v.std():.4f} rel={v.std()/v.mean()*100:5.1f}%")
