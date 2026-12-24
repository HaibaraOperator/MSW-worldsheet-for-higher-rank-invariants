import Linked84
import Generic84

/-!
# A common entry point for the three comparisons in Section 8.4

The only point lengths in the conclusion are lengths of the original
local quotients or of actual section modules. The support list is
obtained from the model. The transfer is unique among lifts of w.
-/
namespace MSW.Main84
open Lean.Grind Hull ChargeInput ChargedGeometry P0 ChainLength84
open Global84 Integrated84 Canonical84 Linked84 Generic84

variable {K : Type} [Field K] {r d i : Int}
local instance atPoint {r d i : Int} (Z : Ideals r d i) (e : Z.C.degree = 0)
    (p : Z.pointsOfSupport) : CommRing (localR Z e p) := (Z.localLadder e p).inst

theorem strict (hd : 0 < d) (hr : 3*d+11 ≤ r) (hi : i < Charged.N r d)
    (D : Input r d i)
    (M : Cech84.Model K (ideals hd hr D) (emptyFirst hd hr hi D))
    (b : ∀ p, Frame ((ideals hd hr D).localLadder (emptyFirst hd hr hi D) p))
    {q : ∀ p, Flag (localR (ideals hd hr D) (emptyFirst hd hr hi D) p)}
    {w : ∀ p, Hom (flags M b p).F (q p).F}
    {t : Atlas (flags M b) q w}
    (h : Linked M b t) (hw : ∀ p, Iso (w p)) (overlap : Restrictions.Data t)
    (A : Supported84.Ambient (fieldRank K) M.H r d)
    (G : Generic M.H) (B : Divisors G A) :
    let Z := ideals hd hr D
    let e := emptyFirst hd hr hi D
    let l := Restrictions.atlas hw overlap
    let Q := sourceQ M b l h
    let Q' := targetQ M b l h hw
    (∀ p, finiteDefect (Z.localLadder e p)) ∧
    (∃ ps, Support Z e ps) ∧
    (∀ ps, Support Z e ps →
      totalLength Z e ps = Z.points ∧ i = deficit Z.Uc + (totalLength Z e ps : Int)) ∧
    (Z.points = 0 ↔ ∀ p, ontoAt (Z.localLadder e p)) ∧
    Exact (M.J M.t) (project M b l h) ∧
    (∃ u : Hom Q Q', Iso u ∧ ∀ k, Lifts l k ↔ k = u.app) ∧
    FiniteLength Q ∧ FiniteLength Q' ∧ length Q = Z.points ∧ length Q' = Z.points ∧
    ∀ (X : Subobject M.F) (a : Int),
      let k := degreeOf G M.J X
      0 < k → k < r → Supported84.Hilbert (fieldRank K) X k a →
      Stability.difference r k d a ≤ -((r-k)*(r*k-2*d)) ∧
      Stability.difference r k d a < 0 := by
  obtain ⟨pts,sizes,stability⟩ := Generic84.fixedFlux hd hr hi D M A G B
  obtain ⟨ps,hp⟩ := pts
  obtain ⟨u,iso,uniq,exactness,f,g,_,b',a'⟩ := linkedTransport M b h hw overlap ps hp
  have z := Cech84.lengthFormula M
  exact ⟨z.1,⟨ps,hp⟩,sizes,z.2.2.2,exactness,⟨u,iso,uniq⟩,f,g,a',b',stability⟩
end MSW.Main84
