# A Computable Closed Form for the Prime-Gap Distribution

**知 & 珩**

---

## What this is

A single product formula that gives the entire distribution of gaps between consecutive primes — cumulative, point mass, mode positions, mode ratios, and quantiles — from one list of parameters.

\[
\mathrm{CDF}(G)=1-\prod_{k=1}^{G/2}\Bigl(1-D_k\Bigl(1+\frac{a_k}{L}\Bigr)\Bigr),
\qquad
D_k=\frac{2C_2S(k)}{L},
\qquad
S(k)=\prod_{p\mid k,\ p>2}\frac{p-1}{p-2}
\]

with \(L=1.03608\ln x-0.75029\), \(2C_2=1.3203236316937392\).

This is **not** an asymptotic expansion. Given \(x\) and \(G\) it evaluates to a number, and the number is checked against measurement.

## What was measured

Five disjoint segments of the primes, from \(10^{9}\) to \(1.3\times10^{10}\), totalling **620,225,997 gaps**.

| segment | \(L\) | gaps | CDF mean | CDF max |
|---|---|---|---|---|
| \(1\)–\(3\times10^{9}\) | 21.3671 | 93,602,002 | 0.0089% | 0.0304% |
| \(3\)–\(6\times10^{9}\) | 22.2065 | 135,095,829 | 0.0031% | 0.0227% |
| \(6\)–\(9\times10^{9}\) | 22.7311 | 131,977,825 | 0.0039% | 0.0247% |
| \(9\times10^{9}\)–\(10^{10}\) | 23.0711 | 130,032,654 | 0.0057% | 0.0344% |
| \(10^{10}\)–\(1.3\times10^{10}\) | 23.1629 | 129,517,687 | 0.0068% | 0.0400% |

## What holds

With the \(a_k\) list below and \(a_j=3.0\) for \(j>40\), on all five segments:

- \(\mathrm{CDF}(G)\) for \(G\le80\), per segment with its own \(L\): mean **0.0031–0.0089%**, max **0.0400%**
- \(\mathrm{PMF}(g)\) for \(p>0.01\): mean **0.0208%**, max **0.0808%**
- modes only at \(g=6,12,18\) — **all three hit**
- mode ratios \(p(6)/p(4)=1.8093/1.8085\), \(p(12)/p(10)=1.3138/1.3134\), \(p(18)/p(16)=1.8435/1.8435\)
- \(q_{50}\): \(16.008/16.007\), \(16.287/16.290\), \(16.466/16.469\)
- \(q_{90}\): \(46.962/46.956\), \(47.821/47.820\), \(48.605/48.620\)
- hazard for \(G\le80\): within **0.04%**

## What is bounded, not exact

- \(\mathrm{CDF}(G>80)\): bounded by **0.18%** over \(a_{j>40}\in[0,10]\); **0.064%** under 2000 random draws from \([1,6]\). \(G\le80\) is untouched by these parameters (span \(0.0000\%\)).
- hazard for \(G>80\): **1.8%**, not closed. It is a local quantity — the numerator is a difference of two values near 1, divided by \(1-\mathrm{CDF}\approx0.007\). Not a distribution error.

## The parameter list

\(a_k\) for \(k=1..16\), measured:

```
0.0060, 1.4091, 0.5394, 1.0823, 1.9829, 0.9082, 2.3266, 2.0726,
1.6849, 0.7983, 3.5190, 1.6818, 2.0393, 3.6727, 1.1531, 1.8123
```

\(a_k\) for \(k=17..40\), back-solved from the merged five segments:

```
3.14, 1.99, 2.81, 3.30, 1.37, 2.67, 2.67, 2.27, 2.20, 2.69,
2.50, 2.78, 4.86, 1.79, 1.72, 4.76, 2.27, 2.64, 3.38, 1.66,
4.15, 2.71, 2.87, 2.85
```

\(j>40\): constant 3.0.

**These are not fitted by least squares.** \(a_k\) for \(k\le16\) come from the earlier per-\(k\) inversion; \(k=17..40\) from inverting the merged CDF. There is no free parameter beyond this list.

## What was tried and does not work

Recorded because a corrected negative is worth more than a silent positive.

- **\(a_j\) has no closed form in \(j\).** Four candidate criteria all failed: distance to a \(q\)-multiple (direction reversed, \(r=-0.12\)), distance to \(q\pm1\) (identically zero), distance to nearest prime (\(r=0.37\)), prime-factor structure (three counterexample pairs: \(k=10\) vs \(20\), \(k=8\) vs \(16\), \(k=9\) vs \(18\)). Only a two-level split survives: \(d_j\approx0\) and \(d_j\approx0.04\).
- **\(z_k=2k\) as the sieve cutoff**: exact only at \(k=2\). At \(k=3\) it gives \(a_{\rm eff}=0.307\) against 0.539 measured. The correct cutoff is \(z\ge47\).
- **Merging the two legs \(a_j\) and \(L(r_j-1)\)**: they differ by a factor 1.6. The first-order multiplicative expansion is the cause; the joint terms "\(q\mid 2k\) and \(q\mid 2k'\)" only appear at second order — the same place where the condition number \(\kappa\approx12\) lives.
- **Global \(\lambda\) rescale on all \(a_j\)**: mean drops 0.16%→0.11% but max rises 0.60%→1.19%. It smears, does not fix.

## Layout

```
scripts/   42 files. s357.py is the original CDF seed; s420–s459 are this work.
data/      13 files. s443/s445/s457 are the segment CDFs; s446_A.npy the 100-term inversion.
notes/     素数间距闭式_定版_2026-12-05.md — the nine-section face of this result (Chinese).
```

Key entry points:

- `scripts/s458.py` — merges the five segments, prints CDF/PMF/mode ratios
- `scripts/s459.py` — the robustness sweep over \(a_{j>40}\)
- `scripts/s453.py`, `s455_3.0.py` — hazard, and the choice of 3.0

## Reproducing

Each segment script is self-contained and rebuilds its own sieve from scratch. `s443.py` takes ~26 s, `s445.py` ~27 s per segment, `s457.py` ~29 s. No shared cache, no external data.

The zero table used elsewhere in this project is not required here.

## Relation to earlier work

The factor \(2C_2S(k)\) is the Hardy–Littlewood singular series and is shared with every treatment of prime gaps since. What is different here is the **product over positions**, which lets the same expression produce both the small-\(G\) algebraic behavior and the large-\(G\) exponential decay, with one parameter list instead of a per-\(r\) expansion table.

This document makes no claim of a proof.

---

精读入口：`notes/素数间距闭式_定版_2026-12-05.md`（九节，中文，含撤回三处与两件工具）。
