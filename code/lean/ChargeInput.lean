import Charged
import Genus
import Hull

/-!
# From Chern characters to the numerical certificate in Theorem 8.4

The two torsion-free factors of the test have opposite centered signs.
The discriminant and the signs are imposed on individual slope factors.
Numerical bounds for the whole filtration are conclusions. The two-ideal
input consists of Hilbert polynomials and additive Euler characteristics.
-/
namespace MSW.ChargeInput
open MSW.Charged

/-- Character entries are rank, first degree, and twice the second character. -/
structure Ch where
  k : Int
  a : Int
  z : Int

def plus (A B : Ch) : Ch := ⟨A.k+B.k,A.a+B.a,A.z+B.z⟩

def total : List Ch → Ch
  | [] => ⟨0,0,0⟩
  | A::As => plus A (total As)

/-- B = 2rb, so the two centered components are scaled by 2r and 8r². -/
def beta (r d : Int) := 2*d-r*r
def first (r d : Int) (X : Ch) := 2*r*X.a - X.k*beta r d
def second (r d : Int) (X : Ch) :=
  4*(r*r)*X.z - 4*r*beta r d*X.a + X.k*beta r d*beta r d

theorem firstAdd (r d : Int) (A B : Ch) :
    first r d (plus A B) = first r d A + first r d B := by
  unfold first plus
  dsimp
  grind

theorem secondAdd (r d : Int) (A B : Ch) :
    second r d (plus A B) = second r d A + second r d B := by
  unfold second plus
  dsimp
  grind

structure Factor (r d σ : Int) (A : Ch) : Prop where
  positive : 1 ≤ A.k
  bogomolov : A.k*A.z ≤ A.a*A.a
  side : 0 ≤ σ*first r d A

variable {r d σ : Int}

theorem square (x : Int) : 0 ≤ x*x := by
  by_cases h : 0 ≤ x
  · exact Int.mul_nonneg h h
  · have := Int.mul_pos (show 0 < -x by omega) (show 0 < -x by omega)
    rw [Int.neg_mul_neg] at this
    omega

theorem factorBound {A : Ch} (h : Factor r d σ A) :
    second r d A ≤ first r d A * first r d A := by
  have id : first r d A*first r d A - A.k*second r d A =
      4*(r*r)*(A.a*A.a-A.k*A.z) := by unfold first second; grind
  have rr := square r
  have a := h.bogomolov
  have p := h.positive
  have pos := Int.mul_nonneg (show 0 ≤ 4*(r*r) by omega) (show 0 ≤ A.a*A.a-A.k*A.z by omega)
  have sq := square (first r d A)
  by_cases z : 0 ≤ second r d A
  · have := Int.mul_le_mul_of_nonneg_right p z
    rw [Int.one_mul] at this
    omega
  · omega

theorem filtration {xs : List Ch} (s : σ = 1 ∨ σ = -1)
    (good : ∀ X ∈ xs, Factor r d σ X) :
    0 ≤ σ*first r d (total xs) ∧
    second r d (total xs) ≤ first r d (total xs)*first r d (total xs) ∧
    0 ≤ (total xs).k := by
  induction xs with
  | nil => simp [total,first,second]
  | cons A xs ih =>
    have ha := good A (List.mem_cons_self ..)
    obtain ⟨f,g,k⟩ := ih (fun X hx => good X (List.mem_cons_of_mem _ hx))
    have a := ha.side
    have b := factorBound ha
    have p := ha.positive
    have cross := Int.mul_nonneg a f
    have id : σ*first r d A * (σ*first r d (total xs)) =
        first r d A * first r d (total xs) := by
      rcases s with h | h <;> rw [h] <;> grind
    rw [id] at cross
    rw [total,firstAdd,secondAdd,Int.mul_add]
    refine ⟨by omega,?_,show 0 ≤ A.k+(total xs).k by omega⟩
    grind

theorem torsionBound {Z : Ch} (hr : 0 < r)
    (rankZero : Z.k = 0) (slope : r*Z.z ≤ beta r d * Z.a) : second r d Z ≤ 0 := by
  have h := Int.mul_le_mul_of_nonneg_left slope (show 0 ≤ 4*r by omega)
  have e : second r d Z = 4*r*(r*Z.z) - 4*r*(beta r d*Z.a) := by
    unfold second
    rw [rankZero]
    grind
  omega

/-- The rational test point is Q - gap/den in the scaled coordinate.
The chosen test is close enough to the wall to preserve the integer floor. -/
structure Wall (r d : Int) where
  left : List Ch
  right : List Ch
  T : Ch
  image : Ch
  test : Ch
  nonempty : left ≠ []
  goodL : ∀ X ∈ left, Factor r d 1 X
  goodR : ∀ X ∈ right, Factor r d (-1) X
  addL : test = plus (total left) T
  addR : test = plus (total right) image
  torsion : T.k = 0 ∧ 0 ≤ T.a ∧ r*T.z ≤ beta r d * T.a
  sub : image.k = 0 ∧ image.a ≤ r ∧ r*image.z ≤ beta r d * image.a
  den : Int
  gap : Int
  positive : 0 < den ∧ 0 < gap
  close : test.k*gap ≤ den
  strict : test.k*(den*Q r d-gap) < den*second r d test

variable (w : Wall r d)

theorem wallFloor : w.test.k*Q r d ≤ second r d w.test := by
  have h := w.strict
  have e : w.test.k*(w.den*Q r d-w.gap) =
      w.den*(w.test.k*Q r d) - w.test.k*w.gap := by grind
  have c := w.close
  have m := w.positive.1
  apply Int.le_of_mul_le_mul_left (a:=w.den) _ m
  by_cases b : second r d w.test < w.test.k*Q r d
  · have l := Int.mul_le_mul_of_nonneg_left (Int.add_one_le_iff.mpr b) (Int.le_of_lt m)
    rw [Int.mul_add,Int.mul_one] at l
    omega
  · exact Int.mul_le_mul_of_nonneg_left (by omega) (Int.le_of_lt m)

def u := first r d (total w.left)
def v := -first r d (total w.right)

theorem rankPos : 1 ≤ w.test.k := by
  rw [w.addL]
  change 1 ≤ (total w.left).k + w.T.k
  rw [w.torsion.1,Int.add_zero]
  have h := w.nonempty
  have g := w.goodL
  cases hl : w.left with
  | nil => exact (h hl).elim
  | cons a l =>
    rw [hl] at g
    have ha := (g a (List.mem_cons_self ..)).positive
    have hb := (filtration (r:=r) (d:=d) (.inl rfl)
      (xs:=l) (fun X hx => g X (List.mem_cons_of_mem _ hx))).2.2
    change 1 ≤ a.k+(total l).k
    omega

theorem distances : u w + v w = 2*r*(w.image.a-w.T.a) := by
  have e := congrArg (first r d) (w.addL.symm.trans w.addR)
  rw [firstAdd,firstAdd] at e
  have h1 : first r d w.T = 2*r*w.T.a := by unfold first; rw [w.torsion.1]; grind
  have h2 : first r d w.image = 2*r*w.image.a := by unfold first; rw [w.sub.1]; grind
  rw [h1,h2] at e
  unfold u v
  rw [Int.mul_sub]
  omega

theorem twist (hk : w.test.k = 1) :
    u w = U r d (total w.left).a := by
  rw [w.addL] at hk
  change (total w.left).k + w.T.k = 1 at hk
  rw [w.torsion.1, Int.add_zero] at hk
  unfold u first beta U
  rw [hk]
  grind

theorem bounds (hr : 0 < r) :
    0 ≤ u w ∧ 0 ≤ v w ∧ w.test.k*Q r d ≤ u w*u w ∧
      w.test.k*Q r d ≤ v w*v w := by
  have fl := filtration (.inl rfl) w.goodL
  have fr := filtration (.inr rfl) w.goodR
  have l := torsionBound hr w.torsion.1 w.torsion.2.2
  have b := torsionBound hr w.sub.1 w.sub.2.2
  have a := wallFloor w
  have c := a
  rw [w.addL,secondAdd] at a
  rw [w.addR,secondAdd] at c
  rw [show (plus (total w.left) w.T).k = w.test.k by rw [←w.addL]] at a
  rw [show (plus (total w.right) w.image).k = w.test.k by rw [←w.addR]] at c
  unfold u v
  rw [Int.neg_mul_neg]
  omega

theorem forced (hd : 0 < d) (hr : 3*d+11 ≤ r) :
    w.test.k = 1 ∧ (total w.left).a = 0 ∧ w.image.a = r ∧ w.T.a = 0 := by
  obtain ⟨l,b,p,q⟩ := bounds w (by omega)
  have f := distances w
  have hs := w.sub.2.1
  have ht := w.torsion.2.1
  have c := Int.mul_le_mul_of_nonneg_left (show w.image.a-w.T.a ≤ r by omega)
    (show 0 ≤ 2*r by omega)
  rw [show 2*r*r = 2*(r*r) by grind] at c
  obtain ⟨k,lu,lv⟩ := rankTest hd hr (rankPos w) l b (by omega) p q
  rw [twist w k] at lu f
  exact ⟨k,fullDegree hd hr hs ht f lu lv⟩

def genusCap (x : Int) := x*(x+1)/2

theorem twiceCap (x : Int) : 2*genusCap x = x*(x+1) := by
  unfold genusCap
  have h : x*(x+1)%2 = 0 := by
    have e : x*(x+1) = 2*(x/2)*(x+1) + x%2*(x+1) := by
      rw [← Int.add_mul,Int.mul_ediv_add_emod]
    have f : 2*(x/2)*(x+1) = 2*((x/2)*(x+1)) := by grind
    rcases (show x%2=0 ∨ x%2=1 by omega) with b | b <;> rw [b] at e <;> omega
  omega

structure Curve where
  degree : Nat
  p : Int
  empty : degree = 0 → p = 0
  cut : 0 < degree → Nonempty (Genus.HilbertCut degree p)

def deficit (c : Curve) := genusCap c.degree - c.p

theorem nonnegative (c : Curve) : 0 ≤ deficit c := by
  by_cases z : c.degree = 0
  · unfold deficit
    rw [c.empty z,z]
    decide
  obtain ⟨h⟩ := c.cut (by omega)
  have := Genus.genus_bound h
  have := twiceCap c.degree
  unfold deficit
  omega

/-- At zero first degree the ladder embeds the hull into the dual ideal.
At a point of a positive-length cokernel this inclusion cannot be onto. -/
structure Stalk where
  R : Type
  inst : Lean.Grind.CommRing R
  F : @Hull.Mod R inst
  I : @Hull.Mod R inst
  x : R
  y : R
  j : letI := inst
      Hull.Hom (Hull.dual (Hull.dual F)) (Hull.dual I)
  depth : letI := inst
          Hull.Depth (Hull.ring R) x y
  tower : letI := inst
          Hull.Tower x y j

def localizedOnto (S : Stalk) : Prop :=
  letI := S.inst
  Hull.Onto S.j

theorem noDefect (S : Stalk) : localizedOnto S := by
  letI := S.inst
  exact (Hull.cmComparison S.depth S.tower).2

/-- Numerical records of the two exact sequences once the map has been
forced to have full degree and zero twist. The function χ is evaluated
on F, before removal of point defects. The Euler identities are doubled.
The entry m is χ(O_P). -/
structure Ideals (r d i : Int) where
  C : Curve
  Uc : Curve
  points : Nat
  ell : Nat
  m : Int
  χ : Int → Int
  D : Int
  contained : (C.degree:Int) ≤ D
  pointsOfSupport : Type
  localLadder : C.degree = 0 → pointsOfSupport → Stalk
  detectsLength : ∀ h, (∀ z, localizedOnto (localLadder h z)) → ell = 0
  surface : ∀ n, 2*χ n = r*n*n + (2*d-r*r)*n + 2*χ 0
  q0x24 : Int
  q1x2 : Int
  supportRR : 12*m = 2*r*r*r+34*r
  chargeRR : q0x24 = 24*χ 0 - 34*r
  residue : q1x2 = r*r-2*d
  level : r*(r*r*r+34*r-q0x24) + 3*q1x2*q1x2 = 12*((r-1)*d*(r-d)+2*r*i)
  χHull : Int → Int
  χIdeal : Int → Int
  χImage : Int → Int
  pointsEuler : ∀ n, χ n + points = χHull n
  intersectEuler : ∀ n, 2*(χIdeal n + ((C.degree:Int)*n-C.p)) = r*n*n-r*r*n+2*m
  imageEuler : ∀ n, χImage n + ell = (Uc.degree:Int)*(n-r)+Uc.p
  hullEuler : ∀ n, χHull n = χIdeal n + χImage n

variable {i : Int} (Y : Ideals r d i)

theorem zeroColength (hx : Y.C.degree = 0) : Y.ell = 0 := by
  exact Y.detectsLength hx (fun z => noDefect (Y.localLadder hx z))

theorem exactEuler (n : Int) :
    2*Y.χ n + 2*Y.points + 2*((Y.C.degree:Int)*n-Y.C.p) + 2*Y.ell =
    r*n*n-r*r*n+2*Y.m + 2*((Y.Uc.degree:Int)*(n-r)+Y.Uc.p) := by
  have := Y.pointsEuler n
  have := Y.intersectEuler n
  have := Y.imageEuler n
  have := Y.hullEuler n
  omega

/-- Taking the first difference of the Euler identities determines the
difference of curve degrees. -/
theorem degreeDifference : (Y.Uc.degree:Int)-Y.C.degree = d := by
  have z := exactEuler Y 0
  have o := exactEuler Y 1
  have f := Y.surface 1
  grind

/-- Recover the Euler relation from Riemann–Roch and the reduced D0 charge. -/
theorem charge : 2*r*(Y.m-Y.χ 0)-r*r*d+d*d = (r-1)*d*(r-d)+2*r*i := by
  have l := Y.level
  rw [Y.chargeRR,Y.residue] at l
  have h := Y.supportRR
  have e : 12*(2*r*(Y.m-Y.χ 0)-r*r*d+d*d) =
      12*((r-1)*d*(r-d)+2*r*i) := by grind
  omega

theorem energyBudget (hr : 0 < r) :
    i = excitation r d Y.C.degree (deficit Y.C) (deficit Y.Uc) Y.ell Y.points := by
  have e := exactEuler Y 0
  have c := charge Y
  have t := twiceCap Y.C.degree
  have u := twiceCap Y.Uc.degree
  have dy := degreeDifference Y
  have eq : (Y.Uc.degree:Int) = (Y.C.degree:Int)+d := by omega
  have h : 2*r*(i-excitation r d Y.C.degree (deficit Y.C) (deficit Y.Uc) Y.ell Y.points) = 0 := by
    unfold excitation deficit
    grind
  have p : 0 < 2*r := by omega
  by_cases lt : i < excitation r d Y.C.degree (deficit Y.C) (deficit Y.Uc) Y.ell Y.points
  · have n := Int.mul_lt_mul_of_pos_left lt p
    rw [Int.mul_sub] at h
    omega
  · have g := Int.mul_le_mul_of_nonneg_left
      (show excitation r d Y.C.degree (deficit Y.C) (deficit Y.Uc) Y.ell Y.points ≤ i by omega)
      (Int.le_of_lt p)
    rw [Int.mul_sub] at h
    apply Int.le_antisymm _ (by omega)
    apply Int.le_of_mul_le_mul_left _ p
    omega

/-- In rank one A/T is an ideal of a curve of degree D twisted by a. -/
def rankOneCharacter : Prop :=
  (total w.left).z = (total w.left).a * (total w.left).a - 2*Y.D

theorem allowance (hr : 0 < r) (hk : w.test.k = 1) (ideal : rankOneCharacter w Y) :
    8*(r*r)*(Y.C.degree:Int) ≤ u w*u w - Q r d := by
  have pos := square r
  have upper := Int.mul_le_mul_of_nonneg_left Y.contained (show 0 ≤ 8*(r*r) by omega)
  have t := torsionBound hr w.torsion.1 w.torsion.2.2
  have lower := wallFloor w
  rw [hk, Int.one_mul, w.addL, secondAdd] at lower
  have one : (total w.left).k = 1 := by
    rw [w.addL] at hk
    change (total w.left).k + w.T.k = 1 at hk
    have := w.torsion.1
    omega
  have e : second r d (total w.left) = u w*u w - 8*(r*r)*Y.D := by
    unfold second u first
    unfold rankOneCharacter at ideal
    rw [one,ideal]
    grind
  omega

/-- The two ideals need only be supplied after the rank, twist and degree
have been determined. -/
structure Input (r d i : Int) where
  wall : Wall r d
  ladder : wall.test.k = 1 → (total wall.left).a = 0 →
    wall.image.a = r → wall.T.a = 0 →
    {Z : Ideals r d i // rankOneCharacter wall Z}

def certificate (hd : 0 < d) (hr : 3*d+11 ≤ r) (D : Input r d i) :
    Certificate r d i := by
  let f := forced D.wall hd hr
  let a := f.2.1
  let ladder := D.ladder f.1 a f.2.2.1 f.2.2.2
  let Z := ladder.val
  have ideal := ladder.property
  let e := bounds D.wall (by omega)
  exact {
    k := D.wall.test.k, u := u D.wall, v := v D.wall,
    a := (total D.wall.left).a, s := D.wall.image.a, t := D.wall.T.a,
    x := Z.C.degree, y := Z.Uc.degree, ec := deficit Z.C, eu := deficit Z.Uc,
    ell := Z.ell, points := Z.points,
    rankPos := rankPos D.wall, leftPos := e.1, rightPos := e.2.1,
    subdegree := D.wall.sub.2.1, torsion := D.wall.torsion.2.1,
    slopes := distances D.wall, leftBound := e.2.2.1, rightBound := e.2.2.2,
    twist := twist D.wall,
    allowance := fun _ _ _ => allowance D.wall Z (by omega) f.1 ideal,
    degree := by omega,
    difference := by rw [a,Int.mul_zero, Int.sub_zero]; exact degreeDifference Z,
    genusC := nonnegative Z.C, genusU := nonnegative Z.Uc,
    colength := by omega, length := by omega,
    empty := by
      intro eq
      have zero : Z.C.degree = 0 := by omega
      have := zeroColength Z zero
      refine ⟨?_,by omega⟩
      unfold deficit
      rw [Z.C.empty zero,zero]
      decide,
    budget := fun _ _ _ _ => energyBudget Z (by omega) }

end MSW.ChargeInput
