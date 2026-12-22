import ChargeInput
import DualSections
import Descent
import PointQuotient
import Stability

/-!
# Theorem 8.4 with the wall, duality and local module arguments exposed

The support and the graded and local objects are supplied by geometry.
The numerical classification, the quotient module on every supplied
stalk and the transport of the quotient across an isomorphism are derived.
-/
namespace MSW.ChargedGeometry
open Lean.Grind
open MSW.ChargeInput MSW.Hull MSW.QuotientFlag

section Existence
variable {r d i : Int}

/-- The ladder may only be invoked after the four wall equalities hold. -/
def ideals (hd : 0 < d) (hr : 3*d+11 ≤ r) (D : Input r d i) : Ideals r d i :=
  let e := forced D.wall hd hr
  (D.ladder e.1 e.2.1 e.2.2.1 e.2.2.2).val

/-- Derive the two branches on the actual ladder without a separate
numerical certificate as a hypothesis. -/
theorem alternatives (hd : 0 < d) (hr : 3*d+11 ≤ r) (D : Input r d i)
    (hi : i ≤ Charged.N r d) :
    let Z := ideals hd hr D
    (Z.C.degree = 0 ∧ (Z.Uc.degree:Int) = d ∧ Z.ell = 0 ∧
      i = deficit Z.Uc + Z.points) ∨
    (i = Charged.N r d ∧ Z.C.degree = 1 ∧ (Z.Uc.degree:Int) = d+1 ∧
      deficit Z.C = 0 ∧ deficit Z.Uc = 0 ∧ Z.ell = 0 ∧ Z.points = 0) := by
  have h := (Charged.fixedFlux hd hr (certificate hd hr D) hi).2.2.2.2
  let Z := ideals hd hr D
  change ((Z.C.degree:Int) = 0 ∧ (Z.Uc.degree:Int) = d ∧ (Z.ell:Int) = 0 ∧
      i = deficit Z.Uc + Z.points) ∨
    (i = Charged.N r d ∧ (Z.C.degree:Int) = 1 ∧ (Z.Uc.degree:Int) = d+1 ∧
      deficit Z.C = 0 ∧ deficit Z.Uc = 0 ∧ (Z.ell:Int) = 0 ∧ (Z.points:Int) = 0) at h
  dsimp only [Z] at h
  dsimp only
  omega

/-- The map to the dual ideal at an empty first curve. -/
def inclusion (S : Stalk) :
    letI := S.inst
    Hom S.F (dual S.I) :=
  letI := S.inst
  comp S.j (ev S.F)

/-- The dual-ideal comparison is an isomorphism and the point
quotient is constructed canonically as a quotient module. -/
def Realized (S : Stalk) : Prop :=
  letI := S.inst
  let u := inclusion S
  Iso S.j ∧ Recovers u ∧
    (Tower S.x S.y (ev S.F) → Mono u ∧ Tower S.x S.y u) ∧
    ∃ p : Presentation (dual S.I),
      (∀ b, p.map.app b = p.target.zero ↔ ∃ a, u.app a = b) ∧
      ∀ q : Presentation (dual S.I),
        (∀ b, q.map.app b = q.target.zero ↔ ∃ a, u.app a = b) → point q = point p

theorem realize (S : Stalk) : Realized S := by
  letI := S.inst
  have iso := cmComparison S.depth S.tower
  let u := inclusion S
  have step (h : Tower S.x S.y (ev S.F)) : Mono u ∧ Tower S.x S.y u := by
    have t := Tower.join _ _ h S.tower
    exact ⟨monoTower t,t⟩
  exact ⟨iso, ⟨S.j,iso,fun _ => rfl⟩,step,PointQuotient.present u,
    PointQuotient.kernelImage u,PointQuotient.classUnique u⟩


/-- Actual statement on the two-ideal and stalk data. Both the equality
of degrees and the energy split follow from Riemann–Roch and additivity. -/
theorem singleCurve (hd : 0 < d) (hr : 3*d+11 ≤ r) (D : Input r d i)
    (hi : i < Charged.N r d) :
    let Z := ideals hd hr D
    (Z.Uc.degree:Int) = d ∧ Z.ell = 0 ∧ i = deficit Z.Uc + Z.points ∧
      ∃ e : Z.C.degree = 0, ∀ p, Realized (Z.localLadder e p) := by
  have h := alternatives hd hr D (Int.le_of_lt hi)
  dsimp only at h ⊢
  rcases h with ⟨e,y,l,eq⟩ | h
  · exact ⟨y,l,eq,e,fun p => realize _⟩
  · omega

end Existence

section Uniqueness

variable {R : Type} [CommRing R]

/-- A quotient flag on a chart. The depth and regularity conditions are
sufficient for reflexivity and for recovering its dual as the CM hull. -/
structure Flag (R : Type) [CommRing R] where
  I : Hull.Mod R
  F : Hull.Mod R
  curve : Hull.Mod R
  μ : Form I
  mono : Mono μ
  regularMember : ∃ p, Regular (ring R) (μ.app p)
  j : Hom F (dual I)
  q : Presentation (dual I)
  exactQ : ∀ b, q.map.app b = q.target.zero ↔ ∃ a, j.app a = b
  res : Hom (ring R) curve
  exactC : ∀ b, res.app b = curve.zero ↔ ∃ a, μ.app a = b
  x : R
  y : R
  depth : Depth (ring R) x y
  reg : Regular curve x
  codim : Tower x y (ev I)
  finite : Tower x y j

theorem reflexive (p : Flag R) : Reflexive p.I :=
  curveReflexive p.depth p.mono p.reg
    (fun a => (p.exactC _).mpr ⟨a,rfl⟩) (fun b => (p.exactC b).mp) p.codim

theorem recover (p : Flag R) : Recovers p.j := by
  obtain ⟨a,h⟩ := p.regularMember
  exact chargedRecovery p.mono a h p.finite p.depth

/-- On the chosen surface the point modification preserves the annihilator
ideal. Both the ideal and the Quot class are compared on this support. -/
theorem support (p : Flag R) : Descent.ann p.F = Descent.ann (dual p.I) :=
  Descent.annihilator p.finite (dualRegular p.I p.depth.first)


/-- Equality of local curve ideals and transported Quot classes. -/
def Matches (p q : Flag R) (w : Hom p.F q.F) : Prop :=
  image p.μ = image q.μ ∧
  ∃ (f : Hom (dual p.I) (dual q.I)) (hf : Iso f),
    comp f p.j = comp q.j w ∧ point p.q = point (pull hf q.q)

/-- The two projective section representatives are compared in the *same*
global space, after transport by the double dual of w. The hypothesis
"restrictLine" is the meaning of proportionality in local frames.
It does not say that the two global lines coincide. -/
theorem compare {r d : Int} (hd : 0 < d) (hr : 3*d+11 ≤ r)
    {B H L : Type} {ambient : B → H} {line : B → L} {b c : B}
    (sections : DualSections.SectionData r d ambient line)
    (identified : ambient b = ambient c) (p q : Flag R)
    (w : Hom p.F q.F) (hw : Iso w)
    (restrictLine : line b = line c →
        ∀ f : Hom (dual p.I) (dual q.I), Iso f → comp f p.j = comp q.j w →
        ∃ t z : R, t*z = 1 ∧ f.app p.μ = (dual q.I).act t q.μ) :
    Matches p q w := by
  have lineEq := DualSections.lineUnique sections hd hr identified
  exact recoverFlag (reflexive p) (reflexive q) (recover p) (recover q)
    hw p.q q.q p.exactQ q.exactQ (restrictLine lineEq)

/-- Equality holds on every chart of the chosen support. Reducing the
ambient comparison to a single shared label makes the role of the
global section theorem explicit. -/
theorem uniqueOnCover {r d : Int} (hd : 0 < d) (hr : 3*d+11 ≤ r)
    {B L : Type} {line : B → L} {b c : B}
    (sections : DualSections.SectionData r d (fun _ : B => ()) line)
    {U : Type} {rings : U → Type} [∀ u, CommRing (rings u)]
    (p q : ∀ u, Flag (rings u))
    (w : ∀ u, Hom (p u).F (q u).F) (h : ∀ u, Iso (w u))
    (restrictLine : line b = line c → ∀ u,
      ∀ f : Hom (dual (p u).I) (dual (q u).I),
        Iso f → comp f (p u).j = comp (q u).j (w u) →
        ∃ t z : rings u, t*z = 1 ∧ f.app (p u).μ = (dual (q u).I).act t (q u).μ) :
    ∀ u, Matches (p u) (q u) (w u) := by
  intro u
  exact compare (b:=b) (c:=c) hd hr sections rfl (p u) (q u) (w u) (h u)
    (fun e => restrictLine e u)

end Uniqueness

/-- Theorem 8.4, existence and stability in the open range. The wall
object, the two-ideal ladder and the large-twist injections for proper
subobjects are supplied by geometry. Each stalk has its own local ring.
The finite modification hypothesis concerns F → F**, not the map to D_U. -/
theorem fixedFlux {r d i : Int} (hd : 0 < d) (hr : 3*d+11 ≤ r)
    (hi : i < Charged.N r d) (D : Input r d i)
    (sub : Int → Int → Prop)
    (pieces : ∀ k a, sub k a → 0 < k ∧ k < r ∧ Nonempty (Stability.Pieces r k d a)) :
    let Z := ideals hd hr D
    ((Z.Uc.degree:Int) = d ∧ Z.ell = 0 ∧ i = deficit Z.Uc + Z.points ∧
      ∃ e : Z.C.degree = 0, ∀ p, Realized (Z.localLadder e p)) ∧
    (∀ k a, sub k a → Stability.difference r k d a < 0) ∧
    (∀ k : Int, 2 ≤ k →
      12*Charged.energy r d i*(k*k) < (r*r)*(r*r)*(k*k-1)) := by
  refine ⟨singleCurve hd hr D hi,?_,?_⟩
  · intro k a h
    obtain ⟨hk,sub,⟨t⟩⟩ := pieces k a h
    exact Stability.stable (by omega) hk sub t
  · intro k hk
    exact Int.lt_of_not_ge (Charged.noMulticover hd hr hi hk)

end MSW.ChargedGeometry
