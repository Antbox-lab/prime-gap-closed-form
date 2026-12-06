/-
  Executable contract for the prime-gap closed form.
  Not a proof. A second implementation, in a different language,
  whose numbers must agree with the Python one.
-/

structure Ctx where
  L : Float
  c2 : Float := 0.6601618158468696

/-- singular series factor, primes 3..199 only -/
def Sfun (k : Nat) : Float :=
  let ps : List Nat := [3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,
                        79,83,89,97,101,103,107,109,113,127,131,137,139,149,151,
                        157,163,167,173,179,181,191,193,197,199]
  ps.foldl (fun acc p => if k % p == 0 then acc * (Float.ofNat (p-1)) / (Float.ofNat (p-2)) else acc) 1.0

/-- a_k, k=1..16 measured; 17..40 from s446_A.npy; >40 constant 3.0 -/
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

def surv (n : Nat) (L : Float) : Float :=
  (List.range n).foldl (fun acc i =>
    let k := i + 1
    let D := 2.0 * 0.6601618158468696 * Sfun k / L
    acc * (1.0 - D * (1.0 + aj k / L))) 1.0

def cdf (n : Nat) (L : Float) : Float := 1.0 - surv n L

def show1 (G : Nat) (L : Float) : IO Unit :=
  IO.println s!"G={G}  L={L}  CDF={cdf (G/2) L}"

/-- reference values recomputed by the Python implementation (data/seg3_357_cdf100.npz) -/
def ref : List (Nat × Float) :=
  [(2, 0.061810), (4, 0.123606), (6, 0.234649), (20, 0.615288),
   (40, 0.866027), (80, 0.985734), (200, 0.999984)]

def tol : Float := 0.000001

def main : IO Unit := do
  let L := 21.3671
  let mut bad := 0
  for (G, r) in ref do
    let v := cdf (G/2) L
    let d := if v > r then v - r else r - v
    let ok := d <= tol
    if !ok then bad := bad + 1
    IO.println s!"G={G} lean={v} py={r} diff={d} {if ok then "OK" else "FAIL"}"
  IO.println s!"{bad} failure(s) out of {ref.length}"
  if bad > 0 then IO.Process.exit 1
