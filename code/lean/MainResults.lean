import Reconstruction
import Decantic

/-!
# Connecting the appendices to Section 8

This file packages the numerical and incidence reductions. See the project
guide for the geometric inputs still required on the decantic itself.
-/
namespace MSW.MainResults

/-- An empty curve, or the geometric data for applying the genus argument.
The input p is g-1. The argument works with twice the deficit. -/
def Curve (x ε : Int) : Prop :=
  (x = 0 ∧ ε = 0) ∨
  ∃ (a : Nat) (p : Int) (linear ci : Prop),
    0 < a ∧ x = (a:Int) ∧ Genus.gap a p = 2*ε ∧
    Nonempty (Genus.CurveModel a p linear ci) ∧
    (a ≤ 3 → Nonempty (Genus.SmallProjection a p linear))

theorem deficit {x e : Int} (c : Curve x e) :
    0 ≤ x ∧ 0 ≤ e ∧ (x = 0 → e = 0) ∧ (e = 1 → x = 3) := by
  rcases c with h | ⟨a,p,l,b,pos,he,eq,⟨C⟩,low⟩
  · omega
  · have h := Genus.genus_proposition C (fun sm => Classical.choice (low sm))
    have bound : 0 ≤ Genus.gap a p := by
      unfold Genus.gap
      have := h.1
      omega
    omega

/-- Output of the existence and two-ideal constructions for a neutral object.
At 7–9 the degree test may be run on the normalized dual. -/
structure NeutralTest (r j : Int) where
  x : Int
  c : Int
  u : Int
  ell : Int
  q : Int
  first : Curve x c
  second : Curve x u
  colength : 0 ≤ ell
  points : 0 ≤ q
  trivial : x = 0 → ell = 0
  energy : j = Neutral.cost r x c u ell q
  low : 3 ≤ r → r ≤ 6 → j < r-2 → x = 0
  transition : 7 ≤ r → r ≤ 9 → x ≤ 4
  test : 10 ≤ r → ∃ k a s t U V : Int,
    1 ≤ k ∧ s ≤ r ∧ 0 ≤ t ∧ 0 ≤ U ∧ 0 ≤ V ∧
    U+V = 2*r*(s-t) ∧ U = 2*r*a+k*r*r ∧
    k*Decantic.neutralQ r ≤ U*U ∧ k*Decantic.neutralQ r ≤ V*V ∧
    8*r*r*x ≤ U*U - Decantic.neutralQ r

variable {r j : Int}

/-- The bound x ≤ 4 is a conclusion of the large-rank slope calculation. -/
theorem degreeFour (z : NeutralTest r j) (hr : 3 ≤ r)
    (small : r ≤ 6 → j < r-2) : z.x ≤ 4 := by
  by_cases h : 10 ≤ r
  · obtain ⟨_,_,_,_,_,_,hk,hs,ht,hu,hv,eq,tw,u,v,al⟩ := z.test h
    have := Decantic.neutralMap h hk hs ht hu hv eq tw u v al
    omega
  · by_cases lo : r ≤ 6
    · have := z.low hr lo (small lo)
      omega
    · exact z.transition (by omega) (by omega)

def NeutralTest.toHull (z : NeutralTest r j) (hr : 3 ≤ r)
    (cap : j ≤ r-1) (small : r ≤ 6 → j < r-2) : Neutral.Hull r j := by
  have hc := deficit z.first
  have hu := deficit z.second
  have he := z.colength
  have hq := z.points
  refine {
    x := z.x, ec := z.c, eu := z.u, ell := z.ell, q := z.q,
    small := ⟨hc.1,degreeFour z hr small⟩,
    positive := ⟨hc.2.1,hu.2.1,he,hq⟩,
    empty := fun hx => ⟨hc.2.2.1 hx,hu.2.2.1 hx,z.trivial hx⟩,
    pencil := ?_, energy := z.energy }
  intro hx
  have e := z.energy
  unfold Neutral.cost at e
  rw [hx] at e
  omega

/-- Theorem 8.1 in its strict range, relative to the listed inputs.
The short ranks do not need the large-rank slope argument. -/
theorem neutralIndex {m integral weighted : Int} {rational : Rat} {n : Nat}
    (hr : 3 ≤ r) (hn : (n:Int) < r-2) (z : NeutralTest r n)
    (smooth : z.x = 0 → z.q = n → rational = (Neutral.incidence m n weighted : Rat))
    (hilbert : weighted = Neutral.sign n * Neutral.p n)
    (divisors : rational ≠ (integral : Rat) →
       ∃ k : Int, 2 ≤ k ∧ r^3*(k*k-1) ≤ 24*(n:Int)*(k*k)) :
    (integral : Rat) = rational ∧
    rational = ((Neutral.sign (m-1)*(m-(n:Int))*Neutral.p n : Int) : Rat) :=
  Neutral.neutral hr hn (z.toHull hr (by omega) (fun _ => hn))
    (fun h l => z.low h l hn) smooth hilbert divisors

theorem correctionTypes (hr : 7 ≤ r) (hj : j ≤ r-1)
    (z : NeutralTest r j) :
    (z.x = 0 ∧ z.q = j ∧ z.ell = 0) ∨
    (z.x = 1 ∧ z.c = 0 ∧ z.u = 0 ∧
     ((j = r-2 ∧ z.ell = 0 ∧ z.q = 0) ∨
      (j = r-1 ∧ ((z.ell = 0 ∧ z.q = 1) ∨ (z.ell = 1 ∧ z.q = 0))))) :=
  Neutral.hullCases hr hj (z.toHull (by omega) hj (by omega))

open Incidence

/-- Corollary 8.5. The coefficient of a fibre is normalized on singletons.
The list represents the common finite stratification with constant values
of the pulled-back function and constant deficit. -/
theorem fixedDepthIndex {F B H C S L : Type} {d : Int} {i : Nat}
    (hd : 0 < d) (hr : max (3*d+11) (d+(i:Int)+3) ≤ r)
    (D : Reconstruction.Data r d i F B H C S L)
    (strata : List F) (χ ν : F → Int)
    (fibres : F → List Int)
    (normalize : ∀ f, (∃ b, D.kernel b = f ∧ ∀ c, D.kernel c = f → c = b) →
      integral id (fun _ => 1) (fibres f) = 1) :
    integral χ ν strata =
      partialSum (fun k => integral χ
        (bucket (fun a => integral id (fun _ => ν a) (fibres a))
          (fun a => (D.cert a).eu.toNat) k) strata) i ∧
    (∀ f, (D.cert f).points = (i:Int)-(D.cert f).eu) ∧
    (∀ k : Int, 2 ≤ k →
      12*Charged.energy r d i*(k*k) < (r*r)*(r*r)*(k*k-1)) := by
  have h : 3*d+11 ≤ r := by omega
  have hi : (i:Int) < Charged.N r d := by unfold Charged.N; omega
  constructor
  · apply fixedDepthSum hd hr D.cert χ ν strata fibres
    intro f
    exact normalize f (Reconstruction.fixedFluxReduction D hd h hi f).1
  constructor
  · intro f
    have := Charged.fixedDepth hd hr (D.cert f)
    omega
  · intro k hk
    exact Int.lt_of_not_ge (Charged.noMulticover hd h hi hk)

end MSW.MainResults
