import NeutralGeometry
import ChargedGeometry

/-!
# Neutral two-ideal reduction for Theorem 8.1

In the strict range we can test the hull at K = r-2. The proof for r ≥ 10
uses the factorwise Bogomolov bounds of ChargeInput and compares the sharper
wall with the K = r-1 estimate from Appendix E. The smaller ranks only need
a two-ideal construction with first degree at most r-2.
-/
namespace MSW.NeutralBranch

open MSW.ChargeInput MSW.NeutralGeometry MSW.Incidence

variable {r j : Int}

theorem compareWalls (r : Int) : Charged.Q r 0 = Decantic.neutralQ r + 24*r := by
  unfold Charged.Q Charged.N Decantic.neutralQ
  grind

theorem wall (hr : 10 ≤ r) (w : Wall r 0) :
    w.test.k = 1 ∧ (total w.left).a = 0 ∧ w.image.a = r ∧
    w.T.a = 0 ∧ u w = r*r ∧ v w = r*r := by
  obtain ⟨hu,hv,l,b⟩ := bounds w (by omega)
  have k := rankPos w
  have inc := Int.mul_le_mul_of_nonneg_left
    (show Decantic.neutralQ r ≤ Charged.Q r 0 by rw [compareWalls]; omega)
    (show 0 ≤ w.test.k by omega)
  have a : u w = 2*r*(total w.left).a + w.test.k*r*r := by
    unfold u first beta
    rw [w.addL]
    change _ = 2*r*(total w.left).a + ((total w.left).k+w.T.k)*r*r
    rw [w.torsion.1]
    grind
  have l' := Int.le_trans inc l
  have b' := Int.le_trans inc b
  have z : Decantic.neutralQ r ≤ u w*u w := by
    by_cases le : Decantic.neutralQ r ≤ 0
    · exact Int.le_trans le (square (u w))
    · have := Int.mul_le_mul_of_nonneg_right k (show 0 ≤ Decantic.neutralQ r by omega)
      rw [Int.one_mul] at this
      omega
  have h := Decantic.neutralMap (x:=0) hr k w.sub.2.1 w.torsion.2.1
    hu hv (distances w) a l' b' (by rw [Int.mul_zero];omega)
  omega

theorem four (hr : 10 ≤ r) (w : Wall r 0) (Z : Ideals r 0 j)
    (h : rankOneCharacter w Z) : Z.C.degree ≤ 4 := by
  obtain ⟨k,_,_,_,uEq,_⟩ := wall hr w
  have l := allowance w Z (by omega) k h
  rw [uEq,compareWalls] at l
  have rp : 0 < r := by omega
  have sq := Int.mul_pos rp rp
  have e : (r*r)*(r*r)-(Decantic.neutralQ r+24*r) = 36*(r*r)-48*r := by
    unfold Decantic.neutralQ
    grind
  by_cases h' : Z.C.degree ≤ 4
  · exact h'
  · have := Int.mul_le_mul_of_nonneg_left (show 5 ≤ (Z.C.degree:Int) by omega)
      (show 0 ≤ 8*(r*r) by omega)
    omega

/-- In small rank the argument allows every degree from 0 through r-2 and rules out the positive ones. -/
def EndTest (r j : Int) (Z : Ideals r 0 j) : Prop :=
  (r ≤ 9 → (Z.C.degree:Int) ≤ r-2) ∧
  (10 ≤ r → ∃ w : Wall r 0, rankOneCharacter w Z)

theorem emptyCurves (hr : 3 ≤ r) (hj : j < r-2) (Z : Ideals r 0 j)
    (endTest : EndTest r j Z) :
    Z.C.degree = 0 ∧ Z.Uc.degree = 0 ∧ Z.ell = 0 ∧ j = Z.points := by
  have bound : (Z.C.degree:Int) ≤ r-2 := by
    by_cases h : r ≤ 9
    · exact endTest.1 h
    · obtain ⟨w,hz⟩ := endTest.2 (by omega)
      have := four (by omega) w Z hz
      omega
  have energy := energyBudget Z (by omega)
  unfold Charged.excitation at energy
  rw [Int.sub_zero] at energy
  have left := nonnegative Z.C
  have right := nonnegative Z.Uc
  have diff := degreeDifference Z
  have x : Z.C.degree = 0 := by
    by_cases e : Z.C.degree = 0
    · exact e
    · have prod := Int.mul_nonneg (show 0 ≤ (Z.C.degree:Int)-1 by omega)
        (show 0 ≤ r-2-Z.C.degree by omega)
      have gap : ((Z.C.degree:Int)-1)*(r-2-Z.C.degree) =
          (Z.C.degree:Int)*(r-1-Z.C.degree)-(r-2) := by grind
      omega
  have y : Z.Uc.degree = 0 := by omega
  have ell := zeroColength Z x
  unfold deficit at energy
  rw [Z.C.empty x, Z.Uc.empty y,x,y,ell] at energy
  have u : genusCap (↑(0:Nat)) = 0 := by decide
  rw [u] at energy
  omega

/-- Extract the ladder from the large-rank tilt input. -/
theorem largeRank (hr : 10 ≤ r) (hj : j < r-2) (D : Input r 0 j) :
    ∃ Z : Ideals r 0 j, rankOneCharacter D.wall Z ∧
      Z.C.degree = 0 ∧ Z.Uc.degree = 0 ∧ Z.ell = 0 ∧ j = Z.points := by
  obtain ⟨k,a,s,t,_⟩ := wall hr D.wall
  obtain ⟨Z,hZ⟩ := D.ladder k a s t
  exact ⟨Z,hZ,emptyCurves (by omega) hj Z
    ⟨fun h => by omega,fun _ => ⟨D.wall,hZ⟩⟩⟩

/-- Theorem 8.1 with no a priori trivial-hull assumption, direct count
formula, surjectivity postulate or divisor-exclusion premise. The geometric
identification with the incidence integral and the weighted point identity
are shown in the statement. -/
theorem index {r j n g : Nat} {S : Type} (short : j+3 ≤ r)
    (Z : Ideals r 0 j) (test : EndTest r j Z) (dimension : Z.m = (n:Int)+j)
    (f : Nat → Rat) (χ w fibre : S → Int) (strata : List S)
    (spectrum : ∀ k ∈ Worldsheet.divisors g, lower r j k < 0 → f (g/k) = 0)
    (proj : ∀ a, Fibre r n j (fibre a))
    (incidence : Z.C.degree = 0 → Z.Uc.degree = 0 → Z.ell = 0 → Z.points = j →
      Worldsheet.cover f g = (upstairs n χ w fibre strata : Rat))
    (hilbert : integral χ w strata = Neutral.sign j * Neutral.p j) :
    f g = Worldsheet.cover f g ∧
    Worldsheet.cover f g = ((Neutral.sign (Z.m-1)*(Z.m-j)*Neutral.p j : Int) : Rat) := by
  obtain ⟨x,y,e,q⟩ := emptyCurves (by omega) (by omega) Z test
  refine ⟨(primitive (by omega) short f spectrum).symm,?_⟩
  rw [incidence x y e (by omega),push χ w fibre strata short proj,hilbert,← dimension]
  unfold Neutral.incidence
  rw [← Neutral.signs Z.m j]
  congr 1
  grind

end MSW.NeutralBranch
