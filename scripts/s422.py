import numpy as np, math, json

x = 1e9; logx = math.log(x)
J = 17; Rmax = 16   # 中间位置 i=1..16，端点 i=17

def primes_upto(n):
    s = np.ones(n+1, bool); s[:2] = False
    for i in range(2, int(n**0.5)+1):
        if s[i]: s[i*i::i] = False
    return [int(v) for v in np.nonzero(s)[0]]

def K_of_z(z, verbose=False):
    qs = [q for q in primes_upto(z) if q >= 3]
    qs_small = [q for q in qs if q <= 16]      # 需逐类精确
    qs_big   = [q for q in qs if q > 16]       # H=|R|，只依赖 |R|
    delta = math.log(z)/logx

    # 大 q 的乘积：只依赖 m=|R|
    bigprod = {}
    for m in range(Rmax+1):
        p = 1.0
        for q in qs_big:
            D = q-2
            p *= (D - m)/D
        bigprod[m] = p

    # 逐 R 累加，按 m 分组
    acc = {m: 0.0 for m in range(Rmax+1)}
    for mask in range(1 << Rmax):
        bits = [i+1 for i in range(Rmax) if (mask >> i) & 1]
        m = len(bits)
        prod = 1.0; dead = False
        for q in qs_small:
            D = q-1 if q == J else q-2
            tgt = (-2*J) % q
            hits = set()
            for i in bits:
                t = (-2*i) % q
                if t == 0: continue       # q|2i -> 该位置恒不被 q 整除
                if t == tgt: continue     # 与 p+34素 的排除类同 -> 已被排除
                hits.add(t)
            H = len(hits)
            if H >= D: dead = True; break
            prod *= (D-H)/D
        if dead: continue
        acc[m] += (-1)**m * prod

    K = 0.0
    for m in range(Rmax+1):
        K += acc[m] * bigprod[m] * delta**m
    return K

res = {}
for z in (31, 61, 101, 211, 503, 1009, 2003, 5003, 10007):
    K = K_of_z(z)
    res[z] = K
    print("z=%6d  K_17=%.6f" % (z, K), flush=True)

print()
print("实测 K_17 = 0.196810 (来自 §49.129，N=5.08e7, se=0.00021)")
print("模型 ∏fac1 隐含 K_17 = 1.11286*0.16986/1.003 = %.6f" % (1.11286*0.169859/1.003))
json.dump({str(k): v for k, v in res.items()}, open("/home/user/Doubao/chats/38457950053665538/s422_K.json", "w"), indent=1)
