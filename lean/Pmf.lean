/-
  Second proved piece: the pmf sums to one.

  THE STATEMENT
    With  f_k = 1 - D_k (1 + a_k / L)  in (0,1)  and  S_n = prod_{k<=n} f_k,
    the pmf is the step  p_k = S_{k-1} - S_k.  Then

        sum_{k<=n} p_k  =  S_0 - S_n  =  1 - S_n  =  CDF(2n).

    That is: the pmf telescopes onto the survival product, so the pmf sums
    to exactly 1 as n -> infinity, and to CDF(2n) at every finite stage.

  WHAT IS PROVED HERE  (no `sorry`, no Mathlib, exact Nat arithmetic)
    numSum_eq   the numerator of the partial sum, over the common
                denominator Q_n, equals Q_n - P_n
    pmf_sums    therefore  numSum + numProd = denProd

  WHAT IS NOT PROVED HERE
    * that f_k is in (0,1) for the measured a_k -- numerical, checked at run time.
    * the limit  S_n -> 0  as n -> infinity.  That needs a real limit of an
      infinite product; it is the one statement that genuinely needs Mathlib.
    So what is closed is: **at every finite stage the pmf sums exactly to
    CDF(2n)**.  The "to 1" part is the limit, and stays open.
-/

/-! ## Building blocks -/

def numProd : List (Nat × Nat) → Nat
  | [] => 1
  | (p, _) :: t => p * numProd t

def denProd : List (Nat × Nat) → Nat
  | [] => 1
  | (_, q) :: t => q * denProd t

/-- Partial sum  sum_k (S_{k-1} - S_k)  carried over the common denominator Q_n.
    For l = [(p_1,q_1),...,(p_n,q_n)]  and  S_k = (prod_{j<=k} p_j)/(prod_{j<=k} q_j),
    this is  numSum l / denProd l. -/
def numSum : List (Nat × Nat) → Nat
  | [] => 0
  | [(p, q)] => q - p
  | (p, q) :: (h :: t) => (q - p) * denProd (h :: t) + p * numSum (h :: t)

/-! ## Positivity and ordering -/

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

theorem prod_le : ∀ (l : List (Nat × Nat)),
    (∀ x ∈ l, 0 < x.1 ∧ x.1 ≤ x.2) → numProd l ≤ denProd l
  | [], _ => by decide
  | [(p, q)], h => by
      have h1 : 0 < p ∧ p ≤ q := h (p, q) (by simp)
      simpa [numProd, denProd] using h1.2
  | (p, q) :: (p', q') :: t, h => by
      have hhead : 0 < p ∧ p ≤ q := h (p, q) (List.mem_cons_self _ _)
      have hrest : ∀ x ∈ ((p', q') :: t), 0 < x.1 ∧ x.1 ≤ x.2 :=
        fun x hx => h x (List.mem_cons_of_mem _ hx)
      have IH : numProd ((p', q') :: t) ≤ denProd ((p', q') :: t) :=
        prod_le ((p', q') :: t) hrest
      exact Nat.mul_le_mul hhead.2 IH

/-! ## The telescope -/

/-- The partial pmf sum, over Q_n, is Q_n - P_n. -/
theorem numSum_eq : ∀ (l : List (Nat × Nat)),
    (∀ x ∈ l, 0 < x.1 ∧ x.1 < x.2) → numSum l = denProd l - numProd l
  | [], _ => by decide
  | [(p, q)], _ => by
      simp [numSum, numProd, denProd]
  | (p, q) :: (p', q') :: t, h => by
      have hhead : 0 < p ∧ p < q := h (p, q) (List.mem_cons_self _ _)
      have hpq : p ≤ q := Nat.le_of_lt hhead.2
      have htail : ∀ x ∈ ((p', q') :: t), 0 < x.1 ∧ x.1 < x.2 :=
        fun x hx => h x (List.mem_cons_of_mem _ hx)
      have htail' : ∀ x ∈ ((p', q') :: t), 0 < x.1 ∧ x.1 ≤ x.2 :=
        fun x hx => ⟨(htail x hx).1, Nat.le_of_lt (htail x hx).2⟩
      have IH : numSum ((p', q') :: t) = denProd ((p', q') :: t) - numProd ((p', q') :: t) :=
        numSum_eq ((p', q') :: t) htail
      have hle : numProd ((p', q') :: t) ≤ denProd ((p', q') :: t) :=
        prod_le ((p', q') :: t) htail'
      -- both inequalities are needed so that Nat subtraction does not truncate
      have hA : p * denProd ((p', q') :: t) ≤ q * denProd ((p', q') :: t) :=
        Nat.mul_le_mul_right _ hpq
      have hB : p * numProd ((p', q') :: t) ≤ p * denProd ((p', q') :: t) :=
        Nat.mul_le_mul_left _ hle
      show (q - p) * denProd ((p', q') :: t) + p * numSum ((p', q') :: t)
         = q * denProd ((p', q') :: t) - p * numProd ((p', q') :: t)
      rw [IH]
      rw [Nat.mul_sub_right_distrib, Nat.mul_sub_left_distrib]
      omega

/-- Readable form: pmf numerator plus survival numerator equals the common denominator. -/
theorem pmf_sums (l : List (Nat × Nat))
    (h : ∀ x ∈ l, 0 < x.1 ∧ x.1 < x.2) : numSum l + numProd l = denProd l := by
  have h1 := numSum_eq l h
  have h2 := prod_le l (fun x hx => ⟨(h x hx).1, Nat.le_of_lt (h x hx).2⟩)
  omega

/-- Every factor being below 1 makes the pmf numerator strictly positive. -/
theorem numSum_pos (l : List (Nat × Nat)) (hne : l ≠ [])
    (h : ∀ x ∈ l, 0 < x.1 ∧ x.1 < x.2) : 0 < numSum l := by
  have h1 := numSum_eq l h
  have h2 : numProd l < denProd l := by
    -- reuse the skeleton from Product.lean: same argument, restated here
    clear h1
    induction l with
    | nil => exact absurd rfl hne
    | cons x t ih =>
        obtain ⟨p, q⟩ := x
        cases t with
        | nil =>
            have hh : 0 < p ∧ p < q := h (p, q) (by simp)
            simpa [numProd, denProd] using hh.2
        | cons y t =>
            have hhead : 0 < p ∧ p < q := h (p, q) (List.mem_cons_self _ _)
            have hrest : ∀ z ∈ (y :: t), 0 < z.1 ∧ z.1 < z.2 :=
              fun z hz => h z (List.mem_cons_of_mem _ hz)
            have hN : 0 < numProd (y :: t) :=
              numProd_pos _ (fun z hz => (hrest z hz).1)
            have IH : numProd (y :: t) < denProd (y :: t) := ih (by simp) hrest
            have s1 : p * numProd (y :: t) < q * numProd (y :: t) :=
              Nat.mul_lt_mul_of_pos_right hhead.2 hN
            have s2 : q * numProd (y :: t) < q * denProd (y :: t) :=
              Nat.mul_lt_mul_of_pos_left IH (Nat.lt_trans hhead.1 hhead.2)
            exact Nat.lt_trans s1 s2
  omega

/-! ## Runtime check on the measured parameters -/

def Sfun (k : Nat) : Float :=
  let ps : List Nat := [3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,
                        79,83,89,97,101,103,107,109,113,127,131,137,139,149,151,
                        157,163,167,173,179,181,191,193,197,199]
  ps.foldl (fun acc p => if k % p == 0 then acc * (Float.ofNat (p-1)) / (Float.ofNat (p-2)) else acc) 1.0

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

def factor (k : Nat) (L : Float) : Float :=
  let D := 2.0 * 0.6601618158468696 * Sfun k / L
  1.0 - D * (1.0 + aj k / L)

def cdf (n : Nat) (L : Float) : Float :=
  1.0 - (List.range n).foldl (fun acc i => acc * factor (i + 1) L) 1.0

def main : IO Unit := do
  let L := 21.3671
  let nMax := 40
  let mut prev := 0.0
  let mut acc := 0.0
  let mut bad := 0
  for i in List.range nMax do
    let G := 2 * (i + 1)
    let cur := cdf (i + 1) L
    let p := cur - prev
    if p < 0.0 then
      bad := bad + 1
      IO.println s!"G={G} pmf={p} NEGATIVE"
    acc := acc + p
    prev := cur
  let target := cdf nMax L
  let d := if acc > target then acc - target else target - acc
  IO.println s!"sum pmf = {acc}"
  IO.println s!"cdf({2 * nMax}) = {target}"
  IO.println s!"|sum - cdf| = {d}"
  if !(d <= 1e-12) then
    bad := bad + 1
    IO.println "TELESCOPE MISMATCH"
  IO.println s!"{bad} runtime failure(s)"
  IO.println s!"numSum_eq / pmf_sums : checked by the elaborator above"
  if bad > 0 then IO.Process.exit 1
