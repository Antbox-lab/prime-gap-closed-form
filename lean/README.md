# Lean files

Two files, two different jobs.

| file | what it is | what it does |
|---|---|---|
| `Contract.lean` | numerical contract | recomputes 7 CDF values and compares with Python |
| `Product.lean`  | proved skeleton + runtime check | the product cannot exceed 1 and strictly shrinks |

    lean --run Contract.lean
    lean --run Product.lean

---

## Contract.lean — numerical

A second implementation of the closed form. It must agree with the Python one.

Expected:

    G=2   lean=0.061810 py=0.061810 diff=0 OK
    ...
    G=200 lean=0.999984 py=0.999984 diff=0 OK
    0 failure(s) out of 7

**What it catches**: any edit to the parameter list, the singular-series product, or the survival recursion that moves the numbers. Verified by perturbing `a_1` from 0.0060 to 0.5000 — six of seven checks turn FAIL.

This is how the parameter precision was found: the first version carried 4 decimals for `a_17..a_40`, and G=40 disagreed with Python by 9e-6. Writing them at full precision from `data/s446_A.npy` closed the gap to zero.

**It proves nothing.** It fixes the implementation against drift.

---

## Product.lean — proved skeleton, plus a runtime check

Exact `Nat` arithmetic on cross-multiplied fractions `p/q`. No floats in the proofs, no `sorry`, no Mathlib.

    numProd_pos   a non-empty product of positive numerators is positive
    denProd_pos   the same for denominators
    prod_lt       if every factor has 0 < p and p < q, the product is < 1
    step_lt       appending one such factor strictly shrinks the product
                  (stated cross-multiplied, so no division is involved)

Read together: **the survival product cannot cross 1 and cannot turn around**, as long as every factor stays in (0,1). That is the structural statement the closed form needs, and the one a numerical check cannot give.

Axiom audit: `numProd_pos` depends on no axioms, `prod_lt` and `step_lt` on `propext` only. Perturbing the hypothesis from `p < q` to `q < p` makes the file fail to compile — the theorems are not vacuous.

**What it does not prove**:

- that each factor really is in (0,1) for the measured `a_k`. That is a numerical fact about `D_k`, checked at run time by `main`.
- that `CDF = 1 - surv` reverses the order. That needs an ordered field, i.e. Mathlib.

Runtime output:

    surv(40) = 0.014266
    0 runtime failure(s)

`surv(40) = 0.014266` ⇒ CDF(80) = 0.985734, matching `Contract.lean`.

---

## On Mathlib

Mathlib was **not** installed. Not because the machine is too small (10 TB disk, 8 GB RAM, 4 cores, GitHub at 4 MB/s) but because `lake exe cache get` only talks to `mathlib.lean-cache.com`, which is unreachable here (proxy CONNECT 502; direct DNS does not resolve either). Without the cache, installing Mathlib means a full local build: roughly 5–8 h on 4 cores, `-j2` to keep peak memory under 8 GB, and a few large files may still OOM.

So the split is deliberate:

- **algebraic facts** (product bounded, product shrinking) — proved here, today;
- **order/limit facts** — left to Mathlib, if and when it is ever built.

Note on Lean 4.9 core: there is no root identifier `Rat`, but `import Lean.Data.Rat` does give `Lean.Rat` (`{num : Int, den : Nat}`) with `LE` and `Decidable` instances — `example : (0 : Lean.Rat) ≤ 1 := by decide` goes through. Its algebraic lemma set is almost empty (`add_mul`, `mul_le_mul`, `le_def` are all absent), which is why the proofs above stay on `Nat` and cross-multiplication instead.

## Boundary

The 7 reference values in `Contract.lean` come from one segment (`L = 21.3671`). Running all five segments through the same check needs the reference values exported per segment; that is a small extension, not yet done. `Product.lean`'s runtime check uses the same single `L`.
