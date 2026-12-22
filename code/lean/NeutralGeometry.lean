import Separation
import Evaluation
import MainResults
import Worldsheet

/-!
# Theorem 8.1 from evaluation, fibre charts and weighted pushforward

n is the number of independent support coefficients after imposing j
point conditions. Thus m_r = n+j. The evaluation image is described
on the finite coordinate algebra before choosing target coordinates.
-/
namespace MSW.NeutralGeometry

open Incidence
open Lean.Grind

section Point
variable {K F A : Type} [Field K] [Field F] [CommRing A]
variable {r n j : Nat}

theorem fieldLocal (K : Type) [Field K] : Evaluation.Local K := by
  constructor
  · grind
  · intro a b u
    by_cases h : a = 0
    · right
      rw [h,show (0:K) + b = b by grind] at u
      exact u
    · left
      exact ⟨a⁻¹,by grind⟩

structure Restriction (K A F : Type) [Field K] [CommRing A] [Field F]
    (r n j : Nat) where
  sys : Separation.System K A F
  length : sys.length.len (Separation.zeroIdeal A) = j
  value : Evaluation.Vec K (n+j) → A
  image : ∀ a, sys.E r a ↔ ∃ s, value s = a
  coord : A → Evaluation.Vec K j
  basis : ∀ y, ∃ a, coord a = y
  linear : Evaluation.Linear (fun v => coord (value v))

def matrix (z : Restriction K A F r n j) := fun v => z.coord (z.value v)

theorem onto (z : Restriction K A F r n j) (hj : j+3 ≤ r) :
    Evaluation.Onto (matrix z) := by
  intro y
  obtain ⟨a,h⟩ := z.basis y
  have aeval := Separation.evaluation z.sys r (by rw [z.length]; exact hj) a
  obtain ⟨b,e⟩ := (z.image a).mp aeval
  exact ⟨b,by unfold matrix; rw [e,h]⟩

theorem chart (z : Restriction K A F r n j) (hj : j+3 ≤ r)
    (eul : Evaluation.Euler K) :
    ∃ c : Evaluation.Chart n (fun x => matrix z x = Evaluation.nilv K j),
      eul.χ (n+j) (Evaluation.Rep c) = (n : Int) :=
  Evaluation.evaluationEuler (fieldLocal K) eul z.linear (onto z hj)

end Point

/-- A uniform description of the Euler value on one stratum. The chart
can vary between strata, as can the finite algebra and the pencil. -/
def Fibre (r n j : Nat) (value : Int) : Prop :=
  ∃ (K A F : Type) (_ : Field K) (_ : CommRing A) (_ : Field F)
    (z : Restriction K A F r n j) (eul : Evaluation.Euler K),
    ∀ c : Evaluation.Chart n (fun x => matrix z x = Evaluation.nilv K j),
      value = eul.χ (n+j) (Evaluation.Rep c)

theorem fibreValue {r n j : Nat} {v : Int} (hj : j+3 ≤ r) (e : Fibre r n j v) :
    v = n := by
  obtain ⟨_,_,_,_,_,_,z,eul,count⟩ := e
  obtain ⟨c,h⟩ := chart z hj eul
  exact (count c).trans h

/-- A finite common refinement of the point-counting stratification.
Here w is the Hilbert weight, not the Euler number of the underlying set. -/
def upstairs {S : Type} (n : Nat) (χ w fibre : S → Int) (strata : List S) :=
  integral χ (fun a => fibre a * (Neutral.sign ((n:Int)-1)*w a)) strata

theorem push {r n j : Nat} {S : Type} (χ w fibre : S → Int)
    (strata : List S) (short : j+3 ≤ r)
    (projective : ∀ a, Fibre r n j (fibre a)) :
    upstairs n χ w fibre strata =
      Neutral.incidence ((n:Int)+j) j (integral χ w strata) := by
  unfold upstairs Neutral.incidence
  rw [show (n:Int)+j-j = n by omega]
  induction strata with
  | nil => simp [integral]
  | cons a l ih =>
    simp only [integral]
    rw [ih,fibreValue short (projective a)]
    grind

/-- Proper multicover summands vanish one by one in the strict window.
g is the shifted charge gcd. lower k is the numerator of the lower energy
in units of 1/(24 k³). Only nonnegative levels can carry a nonzero index. -/
def lower (r j k : Int) := 24*j*(k*k)-r^3*(k*k-1)

theorem primitive {r j g : Nat} (hr : 3 ≤ r) (hj : j+3 ≤ r)
    (f : Nat → Rat)
    (spectrum : ∀ k ∈ Worldsheet.divisors g, lower r j k < 0 → f (g/k) = 0) :
    Worldsheet.cover f g = f g := by
  have every (k) (h : k ∈ Worldsheet.divisors g) : f (g/k) = 0 := by
    apply spectrum k h
    have a : 2 ≤ k := by simp [Worldsheet.divisors] at h; omega
    have b : (24:Int)*j*(k*k) < (r:Int)^3*((k:Int)*k-1) :=
      Int.lt_of_not_ge (Neutral.noMulticover (by omega) (by omega) (by omega))
    unfold lower
    omega
  unfold Worldsheet.cover
  have all (l : List Nat) (h : ∀ k ∈ l, f (g/k) = 0) :
      (l.map fun k => f (g/k)/(k:Rat)^2).sum = 0 := by
    induction l with
    | nil => rfl
    | cons a l ih =>
      have head := h a (by simp)
      have tail := ih (fun k hk => h k (by simp [hk]))
      rw [List.map_cons,List.sum_cons,tail,head]
      grind
  rw [all _ every]
  grind

/-- Every degree-r evaluation among the short tests has a nonempty
projectivized kernel. Here 6 m_r = r³+17r. -/
theorem positiveFibre {r n j : Nat} (short : j+3 ≤ r)
    (poly : 6*(n+j) = r^3 + 17*r) : 0 < n := by omega

/-- A two-ideal argument only needs x < r-1 in the strict range,
including the short ranks when that degree bound is available. -/
theorem noCurves {r x a b ell q j : Int}
    (small : j < r-2) (mx : x ≤ r-2)
    (c : MainResults.Curve x a) (u : MainResults.Curve x b)
    (len : 0 ≤ ell) (pts : 0 ≤ q)
    (budget : j = Neutral.cost r x a b ell q) :
    x = 0 ∧ a = 0 ∧ b = 0 ∧ j = ell+q := by
  have := MainResults.deficit c
  have := MainResults.deficit u
  unfold Neutral.cost at budget
  by_cases hz : x = 0
  · rw [hz] at budget
    omega
  · have h := Int.mul_nonneg (show 0 ≤ x-1 by omega) (show 0 ≤ r-2-x by omega)
    have e : (x-1)*(r-2-x) = x*(r-1-x)-(r-2) := by grind
    omega

/-- Theorem 8.1, in terms of the actual divisor sum and the finite Euler
integral. The identification is the remaining moduli comparison and
smooth pullback law. The value of the fibre and absence of covers are
proved here. No hypothesis supplies the simplified incidence count. -/
theorem neutralIndex {r n j g : Nat} {S : Type} (short : j+3 ≤ r)
    (z : MainResults.NeutralTest r j) (f : Nat → Rat)
    (χ w fibre : S → Int) (strata : List S)
    (spectrum : ∀ k ∈ Worldsheet.divisors g, lower r j k < 0 → f (g/k) = 0)
    (projective : ∀ a, Fibre r n j (fibre a))
    (identification : z.x = 0 → z.q = j →
      Worldsheet.cover f g = (upstairs n χ w fibre strata : Rat))
    (hilbert : integral χ w strata = Neutral.sign j * Neutral.p j) :
    f g = Worldsheet.cover f g ∧
    Worldsheet.cover f g =
      ((Neutral.sign ((n:Int)+j-1)*n*Neutral.p j : Int) : Rat) := by
  have hr : 3 ≤ (r:Int) := by omega
  have hj : (j:Int) < (r:Int)-2 := by omega
  have z' : z.x = 0 ∧ z.q = j :=
    Neutral.below hr hj (z.toHull hr (by omega) (fun _ => hj))
      (fun h l => z.low h l hj)
  refine ⟨(primitive (by omega) short f spectrum).symm,?_⟩
  rw [identification z'.1 z'.2,push χ w fibre strata short projective,hilbert]
  unfold Neutral.incidence
  rw [← Neutral.signs ((n:Int)+j) j]
  congr 1
  grind

end MSW.NeutralGeometry
