/-
  Structural skeleton of the closed form, machine-checked.

  WHAT IS PROVED HERE  (no `sorry`, no Mathlib, plain Lean 4.9 core)
    1. a product of factors each in (0,1) stays < 1        -> prod_lt
    2. multiplying by one more such factor shrinks it      -> step_lt
  Together: the survival product  prod_k (1 - D_k(1+a_k/L))
  is strictly decreasing in the number of factors, as long as
  every factor is in (0,1).

  WHAT IS NOT PROVED HERE
    * that each factor really lies in (0,1) for the measured a_k.
      That is a numerical fact about D_k and a_k, not a structural one.
      It is checked at run time by `main` below.
    * that CDF = 1 - surv is order-reversing. That needs an ordered
      field (Mathlib). Left open on purpose; see README.

  Everything below uses exact Nat arithmetic on cross-multiplied
  fractions  p/q,  so no floating point enters the proof.
-/

/-! ## The two products -/

/-- numerator product of a list of fractions `(p, q)` -/
def numProd : List (Nat × Nat) → Nat
  | [] => 1
  | (p, _) :: t => p * numProd t

/-- denominator product of a list of fractions `(p, q)` -/
def denProd : List (Nat × Nat) → Nat
  | [] => 1
  | (_, q) :: t => q * denProd t

/-! ## Positivity -/

theorem numProd_pos : ∀ (l : List (Nat × Nat)), (∀ x ∈ l, 0 < x.1) → 0 < numProd l
  | [], _ => by decide
  | (p, q) :: t, h => by
      have hp : 0 < p := h (p, q) (List.mem_cons_self _ _)
      have ht : 0 < numProd t := numProd_pos t (fun x hx => h x (List.mem_cons_of_mem _ hx))
      exact Nat.mul_pos hp ht

theorem denProd_pos : ∀ (l : List (Nat × Nat)), (∀ x ∈ l, 0 < x.2) → 0 < denProd l
  | [], _ => by decide
  | (p, q) :: t, h => by
      have hq : 0 < q := h (p, q) (List.mem_cons_self _ _)
      have ht : 0 < denProd t := denProd_pos t (fun x hx => h x (List.mem_cons_of_mem _ hx))
      exact Nat.mul_pos hq ht

/-! ## The product stays below 1 -/

/-- If every factor `p/q` has `0 < p` and `p < q`, a non-empty product is `< 1`. -/
theorem prod_lt : ∀ (l : List (Nat × Nat)),
    (∀ x ∈ l, 0 < x.1 ∧ x.1 < x.2) → l ≠ [] → numProd l < denProd l
  | [], _, hne => by exact absurd rfl hne
  | [(p, q)], h, _ => by
      have h1 : 0 < p ∧ p < q := h (p, q) (by simp)
      simpa [numProd, denProd] using h1.2
  | (p, q) :: (p', q') :: t, h, _ => by
      have hhead : 0 < p ∧ p < q := h (p, q) (List.mem_cons_self _ _)
      have hp : 0 < p := hhead.1
      have hpq : p < q := hhead.2
      have hq : 0 < q := Nat.lt_trans hp hpq
      have hrest : ∀ x ∈ ((p', q') :: t), 0 < x.1 ∧ x.1 < x.2 :=
        fun x hx => h x (List.mem_cons_of_mem _ hx)
      have hNpos : 0 < numProd ((p', q') :: t) :=
        numProd_pos _ (fun x hx => (hrest x hx).1)
      have IH : numProd ((p', q') :: t) < denProd ((p', q') :: t) :=
        prod_lt ((p', q') :: t) hrest (by simp)
      have s1 : p * numProd ((p', q') :: t) < q * numProd ((p', q') :: t) :=
        Nat.mul_lt_mul_of_pos_right hpq hNpos
      have s2 : q * numProd ((p', q') :: t) < q * denProd ((p', q') :: t) :=
        Nat.mul_lt_mul_of_pos_left IH hq
      exact Nat.lt_trans s1 s2

/-! ## Adding one more factor strictly shrinks the product -/

/-- Cross-multiplied form of `numProd (x::t)/denProd (x::t) < numProd t/denProd t`. -/
theorem step_lt (x : Nat × Nat) (t : List (Nat × Nat))
    (hlt : x.1 < x.2) (hN : 0 < numProd t) (hD : 0 < denProd t) :
    numProd (x :: t) * denProd t < numProd t * denProd (x :: t) := by
  obtain ⟨p, q⟩ := x
  have key : p * (numProd t * denProd t) < q * (numProd t * denProd t) :=
    Nat.mul_lt_mul_of_pos_right hlt (Nat.mul_pos hN hD)
  show p * numProd t * denProd t < numProd t * (q * denProd t)
  calc p * numProd t * denProd t
      = p * (numProd t * denProd t) := by rw [Nat.mul_assoc]
    _ < q * (numProd t * denProd t) := key
    _ = numProd t * (q * denProd t) := by
          rw [← Nat.mul_assoc, Nat.mul_comm q (numProd t), Nat.mul_assoc]

/-! ## Concrete instantiation: the survival product of the closed form -/

/-- singular series factor over primes 3..199 -/
def Sfun (k : Nat) : Float :=
  let ps : List Nat := [3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,
                        79,83,89,97,101,103,107,109,113,127,131,137,139,149,151,
                        157,163,167,173,179,181,191,193,197,199]
  ps.foldl (fun acc p => if k % p == 0 then acc * (Float.ofNat (p-1)) / (Float.ofNat (p-2)) else acc) 1.0

/-- a_k: 1..16 measured, 17..40 from s446_A.npy, >40 constant 3.0 -/
def tab : List Float :=
  [0.0, 0.0060, 1.4091, 0.5394, 1.0823, 1.9829, 0.9082, 2.3266, 2.0726,
   1.6849, 0.7983, 3.5190, 1.6818, 2.0393, 3.6727, 1.1531, 1.8123,
   3.1439205668, 1.9932915903, 2.8137076764, 3.3034906380, 1.3707007095,
   2.6681729848, 2.6683252628, 2.2737984578, 2.2036099247, 2.6894635632,
   2.5021989057, 2.7805898835, 4.8633270166, 1.7921348865, 1.7244102385,
   4.7627015233, 2.2744476179, 2.6439733949, 3.3806375075, 1.6564765259,
   4.1472699051, 2.7135914977, 2.8736490315, 2.8536913157]

def aj (k : Nat) : Float :=
  if k < tab.length then tab.get! k else 3.0

/-- one factor of the survival product -/
def factor (k : Nat) (L : Float) : Float :=
  let D := 2.0 * 0.6601618158468696 * Sfun k / L
  1.0 - D * (1.0 + aj k / L)

/-- survival product over k = 1..n -/
def surv (n : Nat) (L : Float) : Float :=
  (List.range n).foldl (fun acc i => acc * factor (i + 1) L) 1.0

/-! ## Runtime check -/

def main : IO Unit := do
  let L := 21.3671
  let nMax := 40
  let mut bad := 0
  -- (a) every factor in (0,1)
  for i in List.range nMax do
    let k := i + 1
    let f := factor k L
    let ok := 0.0 < f && f < 1.0
    if !ok then
      bad := bad + 1
      IO.println s!"k={k} factor={f} OUT OF (0,1)"
  -- (b) survival strictly decreasing
  let mut prev := surv 0 L
  for i in List.range nMax do
    let n := i + 1
    let cur := surv n L
    let ok := cur < prev
    if !ok then
      bad := bad + 1
      IO.println s!"n={n} surv={cur} prev={prev} NOT DECREASING"
    prev := cur
  -- (c) survival stays positive
  let fin := surv nMax L
  if !(0.0 < fin) then
    bad := bad + 1
    IO.println s!"surv {nMax} = {fin} NOT POSITIVE"
  IO.println s!"surv({nMax}) = {fin}"
  IO.println s!"{bad} runtime failure(s)"
  IO.println s!"theorems prod_lt / step_lt : checked by the elaborator above"
  if bad > 0 then IO.Process.exit 1
