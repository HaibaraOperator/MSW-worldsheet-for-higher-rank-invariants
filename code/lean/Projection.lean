import Std

/-!
Numerical proofs for the companion hypersurfaces and finite projections.
All comparisons of rational numbers use positive cleared denominators.
The inputs from geometry are explicit in the types of the results.
-/
namespace MSW.Projection

set_option autoImplicit false
set_option maxRecDepth 6000
set_option maxHeartbeats 1200000

private def upto (n : Nat) (p : Nat → Bool) : Bool := (List.range (n+1)).all p

private theorem specializeUpto {n i : Nat} {p : Nat → Bool}
    (h : upto n p = true) (hi : i ≤ n) : p i = true :=
  List.all_eq_true.mp h i (List.mem_range.mpr (by omega))

/-! ### Appendix D.1. Hyperplane sections and the extremal genus -/

inductive Target | quintic | sextic deriving DecidableEq

open Target

def kappa : Target → Nat | .quintic => 5 | .sextic => 3
def degreeLimit : Target → Nat | .quintic => 20 | .sextic => 14
def minCut : Target → Nat | .quintic => 3 | .sextic => 2

/-- The periodic correction multiplied by 2κ. -/
def correction : Target → Nat → Nat
  | .quintic, n => match n % 5 with
    | 0 => 0
    | 1 | 4 => 16
    | _ => 24
  | .sextic, n => if n % 3 = 0 then 0 else 10

/-- P is signed. In particular a line has arithmetic genus zero. -/
def P (X : Target) (n : Nat) : Int :=
  ((↑(kappa X * n + n*n) : Int) - correction X n) / ↑(2 * kappa X)

private def smallSections (X : Target) (t : Int) : Int :=
  if t < 0 then 0 else match X with
  | .quintic => if t < 4 then 1 else if t = 4 then 2 else 3
  | .sextic => if t < 3 then 1 else 2

/-- Riemann–Roch and duality reduce the section bound to degrees at most κ. -/
def sections (X : Target) (t : Int) : Int :=
  let k : Int := kappa X
  if t ≤ k then smallSections X t else t - k + smallSections X (2*k-t)

def planeLoss (X : Target) (n : Nat) : Int :=
  ((List.range (n / kappa X + 3)).map fun (i : Nat) =>
    let t : Int := kappa X * i
    (n : Int) - sections X t + sections X (t-n)).sum

def cutLoss (X : Target) (n : Nat) : Int :=
  match X,n with
  | .quintic,3 => 2
  | .quintic,4 => 3
  | .quintic,5 => 7
  | .sextic,2 => 1
  | .sextic,3 => 3
  | _,_ => n + P X n

/-- Upper certificate indexed by residual length and maximal allowed cut.
Each entry is checked by its incoming recurrence inequalities below. -/
private def U : Target → Nat → Nat → Int
  | .quintic, n, c =>
    match n with
    | 1 => 0
    | 2 => 1
    | 3 => 3
    | 4 => if c < 4 then 3 else 6
    | 5 => if c < 5 then 5 else 10
    | 6 => if c < 6 then 8 else 11
    | 7 => if c < 5 then 9 else if c < 6 then 10 else if c < 7 then 12 else 13
    | 8 => if c < 4 then 12 else if c < 6 then 13 else if c < 8 then 14 else 16
    | 9 => if c < 5 then 16 else if c < 9 then 17 else 20
    | 10 => if c < 5 then 18 else if c < 10 then 22 else 25
    | 11 => if c < 6 then 22 else if c < 11 then 26 else 27
    | 12 => if c < 6 then 27 else if c < 12 then 28 else 30
    | 13 => if c < 8 then 30 else if c < 13 then 31 else 34
    | 14 => if c < 14 then 35 else 39
    | 15 => if c < 15 then 41 else 45
    | 16 => if c < 15 then 45 else if c < 16 then 46 else 48
    | 17 => if c < 17 then 51 else 52
    | 18 => 58
    | 19 => 63
    | 20 => 70
    | _ => 0
  | .sextic, n, c =>
    match n with
    | 1 => 0
    | 2 => 2
    | 3 => if c < 3 then 2 else 6
    | 4 => if c < 4 then 5 else 7
    | 5 => if c < 3 then 6 else if c < 4 then 7 else if c < 5 then 8 else 10
    | 6 => if c < 3 then 10 else if c < 6 then 12 else 15
    | 7 => if c < 4 then 12 else if c < 7 then 16 else 17
    | 8 => if c < 4 then 17 else if c < 5 then 18 else if c < 8 then 19 else 21
    | 9 => if c < 3 then 20 else if c < 6 then 21 else if c < 9 then 24 else 27
    | 10 => if c < 9 then 26 else if c < 10 then 28 else 30
    | 11 => if c < 9 then 30 else if c < 11 then 31 else 35
    | 12 => if c < 12 then 37 else 42
    | 13 => if c < 12 then 42 else if c < 13 then 43 else 46
    | 14 => if c < 14 then 50 else 52
    | _ => 0

private def stepLoss (X : Target) (n j : Nat) : Int :=
  cutLoss X j + ↑(n-j) + U X (n-j) j

private def testPlane (X : Target) (n : Nat) : Bool :=
  decide (planeLoss X n = n + P X n ∧ planeLoss X n ≤ U X n n ∧
    2 * (kappa X : Int) * P X n = ↑(kappa X * n + n*n) - (correction X n : Int))

private def testCut (X : Target) (n j : Nat) : Bool :=
  decide (U X n j ≤ U X n (j+1) ∧
    (minCut X ≤ j → j < n → stepLoss X n j ≤ U X n j ∧
      (n + P X n ≤ stepLoss X n j →
        X = quintic ∧ 18 ≤ n ∧ j = 3 ∧ stepLoss X n j ≤ n + P X n + 1)))

private theorem planes (X : Target) : upto (degreeLimit X) (testPlane X) = true := by
  cases X <;> decide +kernel

private theorem cuts (X : Target) :
    upto (degreeLimit X) (fun n => upto n (testCut X n)) = true := by
  cases X <;> decide +kernel

theorem plane_formula (X : Target) {n : Nat} (hn : n ≤ degreeLimit X) :
    planeLoss X n = n + P X n ∧
    2 * (kappa X : Int) * P X n = ↑(kappa X * n + n*n) - (correction X n : Int) := by
  have h := of_decide_eq_true (show testPlane X n = true from specializeUpto (planes X) hn)
  exact ⟨h.1, h.2.2⟩

private theorem monoU {X : Target} {n i c : Nat} (hn : n ≤ degreeLimit X)
    (hic : i ≤ c) (hc : c ≤ n) : U X n i ≤ U X n c := by
  induction c with
  | zero => have : i = 0 := by omega
            subst i
            exact Int.le_refl _
  | succ c ih =>
    by_cases hh : i = c+1
    · subst i
      exact Int.le_refl _
    have t := specializeUpto (specializeUpto (cuts X) hn) (show c ≤ n by omega)
    exact Int.le_trans (ih (by omega) (by omega)) (of_decide_eq_true t).1

private theorem tails (X : Target) :
    upto (degreeLimit X) (fun n => upto (degreeLimit X) fun j =>
      decide (n ≤ j → U X n n = U X n j)) = true := by
  cases X <;> decide +kernel

/-- A derivation of the loss bound. The first constructor uses a linear
section and the second uses multiplication by the cutting form. -/
inductive Loss (X : Target) : Nat → Nat → Int → Prop
  | plane {n c : Nat} {l : Int} (fits : n ≤ c) (bound : l ≤ planeLoss X n) : Loss X n c l
  | cut {n c j : Nat} {l m : Int} (low : minCut X ≤ j) (cap : j ≤ c) (proper : j < n)
      (residual : Loss X (n-j) j m) (bound : l ≤ cutLoss X j + ↑(n-j) + m) : Loss X n c l

private theorem loss_bound {X : Target} {n c : Nat} {l : Int} (h : Loss X n c l)
    (hn : n ≤ degreeLimit X) : l ≤ U X n (min c n) := by
  induction h with
  | @plane n c l fits bound =>
    rw [Nat.min_eq_right fits]
    exact Int.le_trans bound (of_decide_eq_true (specializeUpto (planes X) hn)).2.1
  | @cut n c j l m low cap proper residual bound ih =>
    have hm := ih (by omega)
    have step := (of_decide_eq_true
      (specializeUpto (specializeUpto (cuts X) hn) (show j ≤ n by omega))).2 low proper
    have hmono := monoU hn (show j ≤ min c n by omega) (by omega)
    have equal : U X (n-j) (min j (n-j)) = U X (n-j) j := by
      by_cases hj : j ≤ n-j
      · rw [Nat.min_eq_left hj]
      rw [Nat.min_eq_right (by omega)]
      have t := specializeUpto (specializeUpto (tails X) (show n-j ≤ degreeLimit X by omega))
        (show j ≤ degreeLimit X by omega)
      exact (of_decide_eq_true t) (by omega)
    rw [equal] at hm
    unfold stepLoss at step
    omega

/-- The off-plane case can attain the plane bound only in three degrees.
The defect budget in these cases is at most one. -/
theorem exceptional_cut {X : Target} {n j : Nat} {m : Int}
    (hn : n ≤ degreeLimit X) (low : minCut X ≤ j) (proper : j < n)
    (residual : Loss X (n-j) j m) (reach : n + P X n ≤ cutLoss X j + ↑(n-j) + m) :
    X = quintic ∧ 18 ≤ n ∧ j = 3 ∧ cutLoss X j + ↑(n-j) + m ≤ n + P X n + 1 := by
  have hm := loss_bound residual (by omega)
  have he : U X (n-j) (min j (n-j)) = U X (n-j) j := by
    by_cases hj : j ≤ n-j
    · rw [Nat.min_eq_left hj]
    rw [Nat.min_eq_right (by omega)]
    exact (of_decide_eq_true
      (specializeUpto (specializeUpto (tails X) (show n-j ≤ degreeLimit X by omega))
        (show j ≤ degreeLimit X by omega))) (by omega)
  rw [he] at hm
  have step := (of_decide_eq_true
      (specializeUpto (specializeUpto (cuts X) hn) (show j ≤ n by omega))).2 low proper
  unfold stepLoss at step
  obtain ⟨hX,h18,h3,hplus⟩ := step.2 (by omega)
  exact ⟨hX,h18,h3,by omega⟩

/-- Two possible numerical outputs of the residual-curve argument on a quadric.
The second uses the smaller-degree genus bounds for the two pieces. -/
def QuadricAlternative (n : Nat) (p : Int) : Prop :=
  20*p ≤ ↑(20*n + n*n) ∨
    ∃ u : Nat, 1 ≤ u ∧ 2*u+5 < n ∧ p ≤ P quintic u + u + P quintic (n-u)

private theorem quadric_small {n : Nat} {p : Int}
    (lo : 18 ≤ n) (hi : n ≤ 20) (alt : QuadricAlternative n p) : p < P quintic n := by
  have table : upto 20 (fun d =>
      decide (18 ≤ d → ↑(20*d+d*d) < (20 : Int)*P quintic d) &&
      upto d (fun u => decide (18 ≤ d → 1 ≤ u → 2*u+5 < d →
         P quintic u + u + P quintic (d-u) < P quintic d))) = true := by
    decide +kernel
  obtain ⟨a,b⟩ := Bool.and_eq_true_iff.mp (specializeUpto table hi)
  rcases alt with h | ⟨u,hu,hle,h⟩
  · have h' := of_decide_eq_true a lo
    omega
  · exact Int.lt_of_le_of_lt h
      (of_decide_eq_true (specializeUpto b (show u ≤ n by omega)) lo hu hle)

/-- Inputs supplied by the hyperplane geometry. Here p is g−1, and H means
that the original curve admits a linear equation. In the second branch the
dimension estimate and the residual test are used only for a first cut of
length three in the exceptional quintic degrees. -/
inductive SectionData (X : Target) (n : Nat) (p : Int) (H : Prop) : Prop
  | onPlane (loss : Int) (le : loss ≤ planeLoss X n)
      (genus : p+n ≤ loss) (saturation : ¬H → p+n+1 ≤ loss)
  | offPlane (j : Nat) (m : Int) (low : minCut X ≤ j) (proper : j < n)
      (residual : Loss X (n-j) j m) (genus : p+n ≤ cutLoss X j + ↑(n-j) + m)
      (quadrics : X = quintic → 18 ≤ n → j = 3 →
        ∃ dim : Int, dim ≤ 5 + 7 + (cutLoss X j + ↑(n-j) + m - (p+n)) ∧
          (dim < 15 → QuadricAlternative n p))

/-- Appendix D.1, conditional only on the displayed geometric inputs.
This covers all admissible cut sequences, including repeated cuts. -/
theorem extremal_genus {X : Target} {n : Nat} {p : Int} {H : Prop}
    (hn : n ≤ degreeLimit X) (input : SectionData X n p H) :
    p ≤ P X n ∧ (p = P X n → H) := by
  cases input with
  | onPlane loss le genus saturation =>
    rw [(plane_formula X hn).1] at le
    refine ⟨by omega, fun hp => ?_⟩
    exact Classical.byContradiction fun h => by have := saturation h; omega
  | offPlane j m low proper residual genus quadrics =>
    by_cases hp : p < P X n
    · exact ⟨Int.le_of_lt hp, fun e => False.elim (by omega)⟩
    obtain ⟨he,h18,hj,hplus⟩ := exceptional_cut hn low proper residual (by omega)
    obtain ⟨dim,hd,hq⟩ := quadrics he h18 hj
    subst X
    have h20 : n ≤ 20 := hn
    have := quadric_small h18 h20 (hq (by omega))
    omega

/-! ### Appendix C. Residual curves, twists and the quartic pairing -/

private def largest (n : Nat) (base : Int) (f : Nat → Int) : Int :=
  (List.range (n+1)).foldl (fun m i => max m (f i)) base

private theorem fold_dominates (f : Nat → Int) (is : List Nat) (a : Int) :
    a ≤ is.foldl (fun m i => max m (f i)) a ∧
    ∀ i ∈ is, f i ≤ is.foldl (fun m j => max m (f j)) a := by
  induction is generalizing a with
  | nil => simp
  | cons j is ih =>
    obtain ⟨ha,hb⟩ := ih (max a (f j))
    rw [List.foldl_cons]
    refine ⟨by omega, ?_⟩
    intro i hi
    rcases List.mem_cons.mp hi with e | h
    · subst i
      omega
    · exact hb i h

theorem largest_bounds (n : Nat) (a : Int) (f : Nat → Int) :
    a ≤ largest n a f ∧ ∀ i ≤ n, f i ≤ largest n a f := by
  obtain ⟨ha,hb⟩ := fold_dominates f (List.range (n+1)) a
  exact ⟨ha, fun i hi => hb i (List.mem_range.mpr (by omega))⟩

/-- The semistable residual bound L_a(x), including the stronger line case. -/
def semistable (X : Target) (a x : Nat) : Int :=
  if x = 1 then -1 else ↑((kappa X*a*a*x + x*x)/(2*kappa X*a))

def quadric (X : Target) (minimal : Bool) (x : Nat) : Int :=
  let base := if minimal then semistable X 2 x else max (semistable X 2 x) (semistable X 1 x)
  largest x base (fun u =>
    if 0 < u ∧ 2*u + kappa X < x then
      semistable X 1 u + (u : Int) + semistable X 1 (x-u)
    else base)

def cubic (X : Target) (x : Nat) : Int :=
  let base := semistable X 3 x
  largest x base (fun u =>
    max (if 0 < u ∧ 6*u+6*kappa X < 2*x then
            semistable X 1 u + 2*(u : Int) + quadric X true (x-u)
          else base)
        (if 1 < u ∧ 6*u+6*kappa X < 4*x then
            semistable X 2 u + (u : Int) + semistable X 1 (x-u)
          else base))

/-- Any of the minimal-quadric residual choices contributes at most B₂. -/
theorem quadric_residual (X : Target) {x u : Nat}
    (pos : 0 < u) (small : 2*u + kappa X < x) :
    semistable X 1 u + (u : Int) + semistable X 1 (x-u) ≤ quadric X true x := by
  unfold quadric
  apply Int.le_trans _ ((largest_bounds _ _ _).2 u (by omega))
  simp [pos,small]

theorem cubic_residual_one (X : Target) {x u : Nat}
    (pos : 0 < u) (small : 6*u+6*kappa X < 2*x) :
    semistable X 1 u + 2*(u : Int) + quadric X true (x-u) ≤ cubic X x := by
  unfold cubic
  apply Int.le_trans _ ((largest_bounds _ _ _).2 u (by omega))
  apply Int.le_trans _ (Int.le_max_left _ _)
  simp [pos,small]

theorem cubic_residual_two (X : Target) {x u : Nat}
    (pos : 1 < u) (small : 6*u+6*kappa X < 4*x) :
    semistable X 2 u + (u : Int) + semistable X 1 (x-u) ≤ cubic X x := by
  unfold cubic
  apply Int.le_trans _ ((largest_bounds _ _ _).2 u (by omega))
  apply Int.le_trans _ (Int.le_max_right _ _)
  simp [pos,small]

/-- The section search is run in three orientations. -/
inductive Twist | negative | neutral | positive deriving DecidableEq
open Twist
def signedDegree : Twist → Int | .negative => -1 | .neutral => 0 | .positive => 1

/-- 2κr times the last energy in the search. -/
def lastEnergy (X : Target) (r : Nat) (b : Twist) : Int :=
  if b = neutral then ↑(2*kappa X*r*(r-2)) else ↑((4+r)*kappa X*r+1)

def fullDegree (X : Target) (r : Nat) (b : Twist) : Nat :=
  ((↑(kappa X*r) : Int) + signedDegree b).toNat

def requiredGenus (X : Target) (r : Nat) (b : Twist) : Int :=
  let x := fullDegree X r b
  ↑(kappa X*r*r*x+x*x) - lastEnergy X r b

def fullTests (X : Target) (r : Nat) (b : Twist) : Prop :=
  let x := fullDegree X r b
  let den : Int := ↑(2*kappa X*r)
  (b ≠ positive → den * quadric X true x < requiredGenus X r b) ∧
  (4 < r → den * cubic X x < requiredGenus X r b) ∧
  (b ≠ negative →
     (↑(kappa X*kappa X*r*(r*r*r-(r-2)*(r-2)*(r-2)-8)) : Int) -
     6 * ↑(r-2) * signedDegree b ^ 2 > 12 * lastEnergy X r b)

instance (X : Target) (r : Nat) (b : Twist) : Decidable (fullTests X r b) := by
  unfold fullTests; infer_instance

private def validRanks (b : Twist) : List Nat :=
  if b = positive then [5,6] else [4,5,6]

private theorem valid_mem {r : Nat} {b : Twist}
    (lo : 4 ≤ r) (hi : r ≤ 6) (extra : b = positive → 5 ≤ r) :
    r ∈ validRanks b := by
  cases b <;> simp [validRanks] at * <;> omega

/-- The full first-twist bound and the exclusion of an (r−2)-surface. -/
theorem first_twist (X : Target) {r : Nat} {b : Twist}
    (lo : 4 ≤ r) (hi : r ≤ 6) (extra : b = positive → 5 ≤ r) :
    fullTests X r b := by
  have check : (validRanks b).all (fun s => decide (fullTests X s b)) = true := by
    cases X <;> cases b <;> decide +kernel
  exact of_decide_eq_true (List.all_eq_true.mp check r (valid_mem lo hi extra))

/-- m_r for positive rank. -/
def m (X : Target) (r : Nat) : Int :=
  let c := if X = quintic then 50 else 42
  ↑((2*kappa X*r*r*r + c*r)/12)

/-- Upper bound on the primitive quotient energy multiplied by 2κr. -/
def allowance (X : Target) (r : Nat) (b : Twist) (l : Nat) : Int :=
  let s := r-1
  let x : Int := fullDegree X r b
  let k : Int := kappa X
  let t := signedDegree b - (l : Int)
  let B := if r = 4 then semistable X 1 l else quadric X false l
  2*k*r * (m X s - ↑(s*l) + B + m X 1 - m X r) +
    k*r*r*x + r*t*(k+t) - x*x + lastEnergy X r b

def gainCap (X : Target) (r : Nat) (b : Twist) : Nat :=
  ((↑(r-1) * ((↑(kappa X*r) : Int) + 2*signedDegree b)) / ↑(2*r)).toNat

/-- Table of surviving Euler allowances, still multiplied by 2κr. -/
def row (X : Target) (r : Nat) (b : Twist) (l : Nat) : Int :=
  let k : Int := kappa X
  if l = 1 then 2*k*r else
    match b with
    | .neutral => 2*k*r*↑(r-2)
    | .negative => (5*k+1)*r
    | .positive => (3*k+1+2*k*r)*r

private def properCheck (X : Target) (b : Twist) (r : Nat) : Bool :=
  upto (gainCap X r b) fun l => decide (0 ≤ allowance X r b l →
    (l = 0 ∨ b = positive ∧ l = 1) ∧ allowance X r b l = row X r b l)

/-- Every allowable gain on the proper first-twist section falls in one of
the four rows of Appendix C. Both the gain and the bound are checked. -/
theorem proper_twist (X : Target) {r l : Nat} {b : Twist}
    (lo : 4 ≤ r) (hi : r ≤ 6) (extra : b = positive → 5 ≤ r)
    (cap : l ≤ gainCap X r b) (ok : 0 ≤ allowance X r b l) :
    (l = 0 ∨ b = positive ∧ l = 1) ∧ allowance X r b l = row X r b l := by
  have check : (validRanks b).all (properCheck X b) = true := by
    cases X <;> cases b <;> decide +kernel
  have h := List.all_eq_true.mp check r (valid_mem lo hi extra)
  exact of_decide_eq_true (specializeUpto h cap) ok

/-- Energy lower bound for a saturated image of surface degree a, scaled by 72κ. -/
def quarticLower (X : Target) (a d : Nat) : Int :=
  let k := kappa X
  3 * ↑(k*k*(216 - a*a*a - (6-a)*(6-a)*(6-a))) -
    ↑(a*(a+1)) * ((↑(3*k*a+d) : Int) - ↑(6*k))^2

private def quarticCheck (X : Target) (d : Nat) : Bool :=
  let x := 12*kappa X - d
  let e := lastEnergy X 6 (if d = 0 then neutral else negative)
  decide (6*e < quarticLower X 2 d ∧ 6*e < quarticLower X 3 d) &&
  upto (4*kappa X) (fun l => decide (0 < l →
    ↑(12*kappa X) * (semistable X 2 (x-l) + semistable X 2 l + 2*(l : Int)) <
      (↑(36*kappa X*x + x*x) : Int) - e))

/-- The two energy exclusions and the terminal residual-curve inequality
of the rank-six quartic pairing. -/
theorem quartic_pairing (X : Target) {d l : Nat}
    (hd : d ≤ 1) (hl : 1 ≤ l) (hu : l ≤ 4*kappa X) :
    let x := 12*kappa X - d
    let e := lastEnergy X 6 (if d = 0 then neutral else negative)
    6*e < quarticLower X 2 d ∧ 6*e < quarticLower X 3 d ∧
      ↑(12*kappa X) * (semistable X 2 (x-l) + semistable X 2 l + 2*(l : Int)) <
        (↑(36*kappa X*x + x*x) : Int) - e := by
  have check : upto 1 (quarticCheck X) = true := by cases X <;> decide +kernel
  obtain ⟨a,b⟩ := Bool.and_eq_true_iff.mp (specializeUpto check hd)
  exact ⟨(of_decide_eq_true a).1, (of_decide_eq_true a).2,
    of_decide_eq_true (specializeUpto b hu) hl⟩

/-! ### Appendix C.1. Dominance and first moments -/

/-- A finite Hilbert vector is extended by zero outside the displayed range. -/
def mass (q : Nat → Nat) : Nat → Nat
  | 0 => 0
  | n+1 => mass q n + q n

def moment (q : Nat → Nat) : Nat → Nat
  | 0 => 0
  | n+1 => moment q n + n * q n

/-- Discrete summation by parts, including the terminal cumulative rank. -/
theorem sum_by_parts (q : Nat → Nat) (n : Nat) :
    moment q n + mass (fun j => mass q (j+1)) n = n * mass q n := by
  induction n with
  | zero => simp [moment, mass]
  | succ n ih =>
    simp only [moment, mass] at ih ⊢
    rw [Nat.succ_mul, Nat.mul_add]
    omega

theorem mass_mono {p q : Nat → Nat} {n : Nat} (h : ∀ i < n, p i ≤ q i) :
    mass p n ≤ mass q n := by
  induction n with
  | zero => exact Nat.le_refl _
  | succ n ih =>
    simp only [mass]
    exact Nat.add_le_add (ih (fun i hi => h i (by omega))) (h n (by omega))

/-- Discarding a vector with larger cumulative ranks preserves feasibility.
The surviving vector has weakly larger first moment at fixed length. -/
theorem dominance {p q cap : Nat → Nat} {n : Nat}
    (eq : mass p n = mass q n)
    (dom : ∀ i ≤ n, mass q i ≤ mass p i)
    (fits : ∀ i ≤ n, mass p i ≤ cap i) :
    (∀ i ≤ n, mass q i ≤ cap i) ∧ moment p n ≤ moment q n := by
  have hs : mass (fun j => mass q (j+1)) n ≤ mass (fun j => mass p (j+1)) n :=
    mass_mono fun j hj => dom _ (by omega)
  have hp := sum_by_parts p n
  have hq := sum_by_parts q n
  rw [eq] at hp
  exact ⟨fun i hi => Nat.le_trans (dom i hi) (fits i hi), by omega⟩

/-- Cross-multiplication of the ratio test on the nonzero support of b.
No division or positivity assumption on the entries of q is necessary. -/
def Falling (q b : Nat → Nat) (n : Nat) : Prop :=
  ∀ i j, i < j → j < n → q j * b i ≤ q i * b j

private theorem weighted_swap {i j u v : Nat} (h : i ≤ j) (s : u ≤ v) :
    i*v + j*u ≤ i*u + j*v := by
  have a := Nat.mul_le_mul_left (v-u) h
  rw [Nat.mul_comm, Nat.mul_comm _ j, Nat.mul_sub, Nat.mul_sub] at a
  have ai := Nat.mul_le_mul_left i s
  have aj := Nat.mul_le_mul_left j s
  omega

private theorem outer_pair {q b : Nat → Nat} {n : Nat} (h : Falling q b (n+1))
    (m : Nat) (hm : m ≤ n) :
    moment q m * b n + n*q n*mass b m ≤ moment b m * q n + n*b n*mass q m := by
  induction m with
  | zero => simp [moment,mass]
  | succ m ih =>
    have e := weighted_swap (show m ≤ n by omega) (h m n (by omega) (by omega))
    have e' := ih (by omega)
    simp only [moment,mass, Nat.add_mul, Nat.mul_add]
    rw [Nat.mul_assoc m (q m), Nat.mul_assoc n (q n) (b m), Nat.mul_assoc m (b m),
        Nat.mul_assoc n (b n) (q m), Nat.mul_comm (b m) (q n), Nat.mul_comm (b n) (q m)]
    omega

/-- The normalized first moment of a Hilbert vector is at most that of
the complete intersection whenever the ratios fall. -/
theorem ratio_moment {q b : Nat → Nat} {n : Nat} (h : Falling q b n) :
    moment q n * mass b n ≤ moment b n * mass q n := by
  induction n with
  | zero => simp [moment,mass]
  | succ n ih =>
    have a := ih fun i j ij jn => h i j ij (by omega)
    have c := outer_pair h n (Nat.le_refl _)
    simp only [moment,mass,Nat.add_mul,Nat.mul_add]
    rw [Nat.mul_assoc n (b n) (q n), Nat.mul_comm (b n) (q n), ← Nat.mul_assoc]
    omega

/-- Specialization to a symmetric complete intersection with middle degree
D/2, specified by its palindromic first-moment identity. -/
theorem ratio_mean {q b : Nat → Nat} {n D : Nat} (h : Falling q b n)
    (hb : 0 < mass b n) (symm : 2 * moment b n = D * mass b n) :
    2 * moment q n ≤ D * mass q n := by
  have t := Nat.mul_le_mul_left 2 (ratio_moment h)
  rw [← Nat.mul_assoc, ← Nat.mul_assoc, symm, Nat.mul_assoc D,
      Nat.mul_comm (mass b n), ← Nat.mul_assoc] at t
  exact Nat.le_of_mul_le_mul_right t hb

/-! ### Appendices A and B. Plane penalties and cyclicity -/

/-- Eight times the Euler characteristic on the weighted plane, after
multiplication by the square of the denominator of the shifted slope.
Here shifted numerator / denominator is α+j+2. The signed trace includes
the parity of j. The final variable is Δ/a multiplied by the same square. -/
def planeEuler (rank num den trace penalty : Int) : Int :=
  rank * (2*num*num - den*den) + trace*den*den - 2*penalty

/-- The three fractional-slope exclusions in Appendix A.
The penalties on the left are 4Δ/2, 9Δ/3 and 4Δ/4, respectively. -/
theorem plane_penalties (p q t r s : Int) (hr : -1 ≤ r) (hs : -4 ≤ s)
    (h2 : planeEuler 2 3 2 0 p ≤ 0) (h3 : planeEuler 3 4 3 r q ≤ 0)
    (h4 : planeEuler 4 3 2 s t ≤ 0) :
    14 ≤ p ∧ 30 ≤ q ∧ 20 ≤ t := by
  unfold planeEuler at *
  omega

/-- The two possible initial blocks in Appendix B cannot stop with ten
or fewer independent powers. The lower degree through t powers is twice
p minus twice the sum from a−1 through t−2. -/
theorem octic_powers {a t : Nat} {p : Int}
    (start : a = 2 ∧ p = -1 ∨ a = 3 ∧ p = -3) (ht : a ≤ t) (hi : t ≤ 10) :
    -47*(t : Int) < 6 * (2*p - ↑((t-a)*(a+t-3))) := by
  have check : upto 10 (fun n => decide
      ((2 ≤ n → -47*(n : Int) < 6 * (-2 - (↑((n-2)*(2+n-3)) : Int))) ∧
       (3 ≤ n → -47*(n : Int) < 6 * (-6 - (↑((n-3)*(3+n-3)) : Int))))) = true := by
    decide +kernel
  have h := of_decide_eq_true (specializeUpto check hi)
  rcases start with ⟨rfl,rfl⟩ | ⟨rfl,rfl⟩
  · exact h.1 ht
  · exact h.2 ht

/-- Abstract elimination using the action of polynomials on a cyclic
vector. The first relation identifies QP with a polynomial A of low degree.
The second identifies P² with the cleared cover polynomial. The hypothesis
on the cover rules out an actual polynomial square after clearing.
For Appendix A use N=11, q=1, m=5. For Appendix B use N=10, q=2, m=5.
The argument takes degree additivity for the nonzero product QP as input. -/
theorem cyclic_elimination {Poly V : Type} (deg : Poly → Nat) (act : Poly → V)
    (mul : Poly → Poly → Poly) {N q m : Nat} (A Q F R : Poly)
    (injective : ∀ a b, deg a ≤ N → deg b ≤ N → act a = act b → a = b)
    (degQR : deg (mul Q R) = q + deg R)
    (degSq : deg (mul R R) ≤ 2 * deg R) (hA : deg A ≤ q+m)
    (hF : deg F ≤ 2*m) (small : q + deg R ≤ N) (hq : q+m ≤ N) (hm : 2*m ≤ N)
    (support : act (mul Q R) = act A)
    (cover : act (mul R R) = act F) (irreducible : ∀ P, mul P P ≠ F) : False := by
  have e := injective _ _ (show deg (mul Q R) ≤ N by omega) (show deg A ≤ N by omega) support
  have eq := congrArg deg e
  have d : deg R ≤ m := by omega
  exact irreducible R (injective _ _ (by omega) (by omega) cover)

/-! ### Appendix B. The rank-six octic -/

def chooseTwo (n : Nat) : Nat := n*(n-1)/2

def genusTerm (d n : Nat) : Int :=
  1 - (d : Int) + ↑(chooseTwo n + chooseTwo (d-n) + 4*(d-n))

/-- The degree range of the section images on the double cover.
The maximum is reached only at the smallest allowed projection length. -/
theorem octic_genus {d n : Nat} (hd : d ≤ 6) (lo : d ≤ 2*n) (hi : n ≤ d) :
    genusTerm d n ≤ genusTerm d ((d+1)/2) ∧
    (n ≠ (d+1)/2 → genusTerm d n + (if d % 2 = 0 then 3 else 2) ≤ genusTerm d ((d+1)/2)) := by
  have check : upto 6 (fun D => upto D (fun i => decide (D ≤ 2*i →
      genusTerm D i ≤ genusTerm D ((D+1)/2) ∧
      (i ≠ (D+1)/2 → genusTerm D i + (if D % 2 = 0 then 3 else 2) ≤ genusTerm D ((D+1)/2))))) = true := by
    decide +kernel
  exact of_decide_eq_true (specializeUpto (specializeUpto check hd) hi) lo

/-- Required lower bound on the full-section genus by charge. -/
def octicRequired (d : Nat) : Int :=
  match d with
  | 0 => 39
  | 1 => 34
  | 2 => 30
  | 3 => 24
  | 4 => 20
  | 5 => 15
  | _ => 12

/-- Four times the Euler upper bound on a P₅ section. -/
def octicProper (d l : Nat) : Int :=
  let u := 1 - (d : Int) - l
  4 * (59 - 5*(l : Int) + genusTerm l ((l+1)/2)) + 15 + u*u -
    (if u % 2 = 0 then 7 else 0)

theorem octic_proper_zero {d l : Nat} (hd : d ≤ 6) (hl : 6*l ≤ 5*(6-d))
    (reach : 4 * (94 - 6*((12 : Int)-d) + octicRequired d - 1) ≤ octicProper d l) :
    l = 0 := by
  have check : upto 6 (fun D => upto 5 (fun i => decide (6*i ≤ 5*(6-D) →
      4 * (94 - 6*((12 : Int)-D) + octicRequired D - 1) ≤ octicProper D i → i = 0))) = true := by
    decide +kernel
  exact of_decide_eq_true (specializeUpto (specializeUpto check hd) (show l ≤ 5 by omega)) hl reach

def octicSlack (d n : Nat) : Int :=
  let D := 12-d
  genusTerm D n - ↑((n-2) * (if 2*n = D then 2 else 1)) - octicRequired d

/-- Exhaustion of the only three remaining lengths and their allowances. -/
theorem octic_full_cases {d n : Nat} (hd : d ≤ 6)
    (lo : 12-d ≤ 2*n) (hi : n ≤ 12-d) (h : 0 ≤ octicSlack d n) :
    (d = 0 ∧ n = 11 ∧ octicSlack d n = 0) ∨
    (d = 0 ∧ n = 12 ∧ octicSlack d n = 6) ∨
    (d = 1 ∧ n = 11 ∧ octicSlack d n = 2) := by
  have check : upto 6 (fun u => upto (12-u) (fun v => decide
     (12-u ≤ 2*v → 0 ≤ octicSlack u v →
      (u = 0 ∧ v = 11 ∧ octicSlack u v = 0) ∨
      (u = 0 ∧ v = 12 ∧ octicSlack u v = 6) ∨
      (u = 1 ∧ v = 11 ∧ octicSlack u v = 2)))) = true := by
    decide +kernel
  exact of_decide_eq_true (specializeUpto (specializeUpto check hd) hi) lo h

/-- The planar bound after multiplying the genus by four. -/
def octicPlanar (k : Nat) : Int :=
  4 + ↑(2*k+k*k) - (if k % 2 = 1 then 7 else 0)

theorem octic_planar_exclusion {d n b : Nat} {g : Int} (hd : d ≤ 6)
    (lo : 12-d ≤ 2*n) (hi : n ≤ 12-d) (h : 0 ≤ octicSlack d n)
    (hb : b = 1 ∨ b = 2)
    (plane : 4*g ≤ octicPlanar (12-d-b) + 16*((b : Int)-1)) :
    g < octicRequired d := by
  rcases octic_full_cases hd lo hi h with ⟨rfl,_,_⟩ | ⟨rfl,_,_⟩ | ⟨rfl,_,_⟩ <;>
    rcases hb with rfl | rfl <;> simp [octicPlanar, octicRequired] at * <;> omega

theorem neutral_separation {j r t : Nat} (window : j+2 ≤ r)
    (positive : 1 ≤ t) (quot : 2*t ≤ j) : t-1+4 ≤ r := by omega

/-! ### Appendix D.4. Degree allowances for the rank-one ambient ideals -/

/-- Twice κr times the energy of a charged ground state. -/
def ground (X : Target) (r d : Nat) : Int :=
  ↑(kappa X*r*r*d+d*d) - ↑(2*kappa X*r)*P X d

/-- The signed degree allowance at N=1. Here D=2κr, B=Db and Q=D²q*.
For a line, the rounded character Z(1,a) is (a−b)²/2 exactly. -/
def idealCap (X : Target) (r d : Nat) (a : Int) : Int :=
  let k : Int := kappa X
  let D := 2*k*r
  let B := 2*(d : Int)-k*r*r
  let Q := (k*r*r)^2 - 12*ground X r d - if X = sextic then 48*(r : Int)^2 else 0
  k*((D*a-B)^2-Q)/(2*D*D)

def primitiveChi (X : Target) (u : Int) : Int :=
  let k : Int := kappa X
  m X 1 + (u*u-k*u-(correction X (u%k).toNat : Int))/(2*k)

/-- Signed excess over the lower bound on χ in the proper-image test. -/
def properExcess (X : Target) (r d x y : Nat) : Int :=
  let s := r-1
  let u : Int := ↑d - ↑(kappa X*s) + x - y
  m X s + P X x + P X y - ↑(s*y) + primitiveChi X u - m X r + ↑(r*d) - P X d

def fullCost (X : Target) (r x y : Nat) : Int :=
  ↑(r*min x y) + P X ((x : Int)-y).natAbs - P X x - P X y

def highRanks : Target → List Nat
  | .quintic => [4,5,6]
  | .sextic => [5,6]

private def properTrial (X : Target) (r d : Nat) : Bool :=
  let L := idealCap X r d 0
  let R := idealCap X r d (1-(r : Int))
  if L < 0 ∨ R < 0 then true else
  upto L.toNat fun x => upto (max x R.toNat) fun y =>
    decide (properExcess X r d x y ≤ 0 ∧
       (properExcess X r d x y = 0 →
         x = 0 ∧ (y = 0 ∨ X = sextic ∧ r = 5 ∧ (d = 4 ∧ y = 1 ∨ d = 5 ∧ y = 2))))

private def fullTrial (X : Target) (r d a : Nat) : Bool :=
  let L := idealCap X r d a
  let R := idealCap X r d ((a : Int)-r)
  upto L.toNat fun x =>
    let y := (x : Int)+d-↑(kappa X*r*a)
    decide ((x : Int) ≤ L → 0 ≤ y → y ≤ R →
      0 ≤ fullCost X r x y.toNat ∧
      (fullCost X r x y.toNat = 0 →
        x = 0 ∨ y = 0 ∨ X = sextic ∧ r = 5 ∧ x = 12 ∧
          (d = 4 ∧ y = 1 ∨ d = 5 ∧ y = 2)))

private theorem fullChecks (X : Target) :
    (highRanks X).all (fun r => upto (kappa X*r/2) fun d =>
      (d == 0) || upto 1 (fullTrial X r d)) = true := by
  cases X <;> decide +kernel

private theorem properChecks (X : Target) :
    (highRanks X).all (fun r => upto (kappa X*r/2) fun d =>
      (d == 0) || properTrial X r d) = true := by
  cases X <;> decide +kernel

theorem full_image {X : Target} {r d a x y : Nat} (hr : r ∈ highRanks X)
    (hd : 1 ≤ d) (he : d ≤ kappa X*r/2) (ha : a ≤ 1)
    (hl : (x : Int) ≤ idealCap X r d a)
    (hy : (y : Int) = (x : Int)+d-↑(kappa X*r*a))
    (hu : (y : Int) ≤ idealCap X r d ((a : Int)-r)) :
    0 ≤ fullCost X r x y ∧
    (fullCost X r x y = 0 → x = 0 ∨ y = 0 ∨ X = sextic ∧ r = 5 ∧ x = 12 ∧
       (d = 4 ∧ y = 1 ∨ d = 5 ∧ y = 2)) := by
  have h := specializeUpto (List.all_eq_true.mp (fullChecks X) r hr) he
  simp only [Bool.or_eq_true, beq_iff_eq] at h
  have hw := specializeUpto (h.resolve_left (by omega)) ha
  have hw' := specializeUpto hw (show x ≤ (idealCap X r d a).toNat by omega)
  simp only [← hy, Int.toNat_natCast, decide_eq_true_eq] at hw'
  obtain ⟨a₁, a₂⟩ := hw' hl (by omega) hu
  exact ⟨a₁, fun heq => by
    rcases a₂ heq with h0 | h0 | ⟨hX,hr',hx',alts⟩
    · exact Or.inl h0
    · exact Or.inr (Or.inl (by omega))
    · exact Or.inr (Or.inr ⟨hX,hr',hx',by omega⟩)⟩

theorem proper_image {X : Target} {r d x y : Nat} (hr : r ∈ highRanks X)
    (hd : 1 ≤ d) (he : d ≤ kappa X*r/2)
    (hl : (x : Int) ≤ idealCap X r d 0) (hR : 0 ≤ idealCap X r d (1-(r : Int)))
    (hy : y ≤ x ∨ (y : Int) ≤ idealCap X r d (1-(r : Int))) :
    properExcess X r d x y ≤ 0 ∧
    (properExcess X r d x y = 0 →
      x = 0 ∧ (y = 0 ∨ X = sextic ∧ r = 5 ∧ (d = 4 ∧ y = 1 ∨ d = 5 ∧ y = 2))) := by
  have h := specializeUpto (List.all_eq_true.mp (properChecks X) r hr) he
  simp only [Bool.or_eq_true, beq_iff_eq] at h
  have hw := h.resolve_left (by omega)
  unfold properTrial at hw
  simp only [if_neg (show ¬ (idealCap X r d 0 < 0 ∨
    idealCap X r d (1-(r : Int)) < 0) by omega)] at hw
  have hw' := specializeUpto hw (show x ≤ (idealCap X r d 0).toNat by omega)
  exact of_decide_eq_true (specializeUpto hw' (show y ≤
    max x (idealCap X r d (1-(r : Int))).toNat by omega))

/-- Integer coordinates for the common-rank wall tests. B is D times the
slope and Q is D² times q*. The quintic and sextic lattice shifts enter Q. -/
structure Wall where
  k : Int
  r : Nat
  D : Int
  B : Int
  Q : Int
  deriving Repr

def wall (X : Target) (r d : Nat) : Wall :=
  let k : Int := kappa X
  ⟨k,r,2*k*r,2*(d : Int)-k*r*r,
    (k*r*r)^2-12*ground X r d-(if X = sextic then 48*(r : Int)^2 else 0)⟩

/-- Rounded character of one factor, including its share of the cutoff.
The scaling factor is 2D². -/
def Wall.single (w : Wall) (j : Nat) (u : Int) : Int :=
  let n : Int := j
  let shift := w.k*(u*u-n*u)/(2*n)
  (w.k*u + 2*shift)*w.D*w.D - 2*w.k*u*w.B*w.D + w.k*n*(w.B*w.B-w.Q)

def Wall.slopeOK (w : Wall) (plus : Bool) (j : Nat) (u : Int) : Bool :=
  if plus then decide (↑j*w.B < w.D*u) else decide (w.D*u ≤ ↑j*w.B)

/-- At ranks two and three every nontrivial partition has a rank-one
summand. Remove one, and maximize over its possible distances from the wall.
The offset runs from zero to r since the total distance is at most r. -/
def Wall.opt (w : Wall) (plus : Bool) : Nat → Int → Int
  | 0,_ => 0
  | 1,a => w.single 1 a
  | n+2,a =>
    let base := w.single (n+2) a
    largest w.r base (fun i =>
      let u := w.B/w.D + (if plus then 1+(i : Int) else -(i : Int))
      if w.slopeOK plus 1 u && w.slopeOK plus (n+1) (a-u) then
        w.single 1 u + w.opt plus (n+1) (a-u)
      else base)

/-- Table of the four exceptional higher-rank allowances, using a common
denominator of 75 for the fractions in the manuscript. -/
def exceptionalWall (w : Wall) (d n : Nat) (a : Int) (width : Nat) : Prop :=
  let L := 75*w.opt true n a
  let R := 75*w.opt false n (a-(width : Int))
  let M := 2*w.D*w.D
  w.k = 3 ∧ w.r = 5 ∧ width = 5 ∧
    ((d = 5 ∧ n = 2 ∧ a = -2 ∧ L = 175*M ∧ R = 100*M) ∨
     (d = 6 ∧ n = 2 ∧ a = -2 ∧ L = 39*M ∧ R = 39*M) ∨
     (d = 7 ∧ n = 2 ∧ a = -2 ∧ L = 181*M ∧ R = 256*M) ∨
     (d = 7 ∧ n = 3 ∧ a = -4 ∧ L = 39*M ∧ R = 39*M))

instance (w : Wall) (d n : Nat) (a : Int) (width : Nat) :
    Decidable (exceptionalWall w d n a width) := by
  unfold exceptionalWall; infer_instance

/-- Necessary conditions. For N ≥ 4 the coarse square bounds alone suffice.
They use that the sum of squared distances divided by ranks is at most
the square of the total distance on one side of the wall. -/
def wallPass (w : Wall) (n off width : Nat) : Prop :=
  let a := (n : Int)*w.B/w.D + 1 + off
  let delta := w.D*a - n*w.B
  let delta' := (width : Int)*w.D - delta
  0 < n ∧ 4*(n : Int)*w.Q ≤ (w.r*w.D)^2 ∧
    0 < delta ∧ 0 ≤ delta' ∧ (n : Int)*w.Q ≤ delta^2 ∧ (n : Int)*w.Q ≤ delta'^2 ∧
    (n ≤ 3 → 0 ≤ w.opt true n a ∧ 0 ≤ w.opt false n (a-(width : Int)))

instance (w : Wall) (n off width : Nat) : Decidable (wallPass w n off width) := by
  unfold wallPass; infer_instance

def wallResult (w : Wall) (d n off width : Nat) : Prop :=
  let a := (n : Int)*w.B/w.D + 1 + off
  (n = 1 ∧ ((width = w.r ∧ (a = 0 ∨ a = 1)) ∨ (width+1 = w.r ∧ a = 0))) ∨
    exceptionalWall w d n a width

instance (w : Wall) (d n off width : Nat) : Decidable (wallResult w d n off width) := by
  unfold wallResult; infer_instance

private def wallTest (X : Target) (r d : Nat) : Bool :=
  let w := wall X r d
  let rem := w.B % w.D
  decide (rem * (w.D - rem) < w.Q ∧ (w.r*w.D)^2 < 20*w.Q) &&
    upto 4 (fun n => upto r (fun i => upto r (fun s =>
      decide (wallPass w n i s → wallResult w d n i s))))

private theorem wallChecks (X : Target) :
    (highRanks X).all (fun r => upto (kappa X*r/2) fun d =>
      (d == 0) || wallTest X r d) = true := by
  cases X <;> decide +kernel

/-- Finite wall calculation in the ground-state windows. The common rank
is bounded by the cutoff, and the degree is encoded by its offset i from
the first integer strictly above Nb. The width is s−t. -/
theorem wall_cases {X : Target} {r d n i s : Nat} (hr : r ∈ highRanks X)
    (hd : 1 ≤ d) (he : d ≤ kappa X*r/2) (hi : i ≤ r) (hs : s ≤ r)
    (hp : wallPass (wall X r d) n i s) : wallResult (wall X r d) d n i s := by
  have h := specializeUpto (List.all_eq_true.mp (wallChecks X) r hr) he
  simp only [Bool.or_eq_true, beq_iff_eq] at h
  obtain ⟨u,t⟩ := Bool.and_eq_true_iff.mp (h.resolve_left (by omega))
  have e := (of_decide_eq_true u).2
  have hn : n ≤ 4 := by
    have hk := hp.2.1
    apply Classical.byContradiction
    intro hl
    have h5 : (20 : Int) ≤ 4*(n : Int) := by omega
    have h0 : 0 ≤ (wall X r d).Q := by
      let v := ((↑(wall X r d).r : Int)*(wall X r d).D)
      have sq : 0 ≤ v^2 := by
        rw [show v^2 = v*v by grind]
        by_cases h : 0 ≤ v
        · exact Int.mul_nonneg h h
        · have h' : 0 ≤ -v := by omega
          rw [show v*v = (-v)*(-v) by grind]
          exact Int.mul_nonneg h' h'
      change v^2 < _ at e
      omega
    have hmul := Int.mul_le_mul_of_nonneg_right h5 h0
    omega
  exact of_decide_eq_true (specializeUpto (specializeUpto (specializeUpto t hn) hi) hs) hp

/-! ### Appendix D.3. Quintic restriction penalties -/

/-- 30 N δ_S(a/N). The variables are integral after clearing common
denominators. The formula also handles zero-length endpoints. -/
def surfacePenalty (N a : Int) : Int :=
  let v := min a (N-a)
  min (30*v) (min (6*N+8*v) (9*N))

theorem surface_chord {N x D : Int} (hx : 0 ≤ x) (half : 2*x ≤ N)
    (penalty : 30*D = surfacePenalty N x) :
    5*D ≤ 3*(N-x) ∧ 7*N + max 0 (5*D-4*x) ≤ 10*N-10*D ∧ (5*D < N-x → 4*N ≤ 5*N-5*D) := by
  simp only [surfacePenalty, show min x (N-x) = x by omega] at penalty
  omega

/-- The restriction inequality for all rational x on the left half
interval. The coordinates are scaled by N. The two homogeneous terms are
30 x δ_S(1−D/x) and 30 (N−x) δ_S(D/(N−x)). -/
theorem threefold_chord {N x D : Int} (hx : 0 ≤ x) (half : 2*x ≤ N)
    (penalty : 280*D = min (280*x) (min (35*N+112*x) (80*N))) :
    30*D ≤ surfacePenalty x (x-D) + surfacePenalty (N-x) D := by
  simp only [surfacePenalty]
  omega

/-- The proper image test at d=6,7 and the dual obstruction at d=8. -/
theorem quintic_nine_lists {d x y : Nat} (hd : 6 ≤ d) (hu : d ≤ 8)
    (degrees : y ≤ x ∧ x ≤ 1) (strict : d < 8 → y < x) :
    let gain := 15 + P quintic x + P quintic y - 2*(y : Int) +
      primitiveChi quintic ((d : Int) - 10 + x - y)
    let target := 35 - 3*(d : Int) + P quintic d
    (target ≤ gain → d = 8 ∧ x = 0 ∧ y = 0) ∧
    0 < 3 + P quintic d - P quintic 1 - P quintic (d+1) := by
  have check : upto 8 (fun D => upto 1 (fun X => upto X (fun Y =>
    let gain := 15 + P quintic X + P quintic Y - 2*(Y : Int) +
      primitiveChi quintic ((D : Int) - 10 + X - Y)
    let target := 35 - 3*(D : Int) + P quintic D
    decide (6 ≤ D → (D < 8 → Y < X) →
      (target ≤ gain → D = 8 ∧ X = 0 ∧ Y = 0) ∧
      0 < 3 + P quintic D - P quintic 1 - P quintic (D+1))))) = true := by
    decide +kernel
  exact of_decide_eq_true (specializeUpto (specializeUpto
    (specializeUpto check hu) degrees.2) degrees.1) hd strict

end MSW.Projection
