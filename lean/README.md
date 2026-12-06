# Lean contract (not a proof)

`Contract.lean` is a second implementation of the closed form, written in Lean 4, that recomputes seven CDF values and compares them against the Python output. If they disagree, it exits non-zero.

    lean --run Contract.lean

Expected:

    G=2   lean=0.061810 py=0.061810 diff=0 OK
    ...
    G=200 lean=0.999984 py=0.999984 diff=0 OK
    0 failure(s) out of 7

## What it catches

Any edit to the parameter list, the singular-series product, or the survival recursion that changes the numbers. Verified by perturbing `a_1` from 0.0060 to 0.5000 — six of seven checks turn FAIL.

This is how the parameter precision was found: the first version of the table carried 4 decimals for `a_1..a_16` and 4 decimals for `a_17..a_40`, and G=40 disagreed with Python by 9e-6. Writing `a_17..a_40` at full precision from `data/s446_A.npy` closed the gap to zero.

## What it does not do

It does not prove anything. Lean 4.9 ships without `Rat` in core and without `Std`; proving monotonicity of the survival product, or that the sum of the pmf tends to 1, requires Mathlib, which is a multi-hour build on a 7 GB machine and was not attempted here.

So the contract is numerical, not logical:

- it fixes the implementation against drift;
- it does not establish that the formula is true.

## Boundary

The 7 reference values come from one segment (`L = 21.3671`). Running all five segments through the same check would need the reference values exported per segment; that is a small extension, not yet done.
