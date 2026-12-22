import Hull

/-!
# Compatibility of the local hull identifications in Section 8

The diagrams can be taken on a basis of affine charts and their overlaps.
Only the indicated restriction maps enter, so the result does not require
choosing a global regular pair of parameters. On a smaller chart the first
parameter from the larger chart still has to act injectively.
-/
namespace MSW.Descent

open Lean.Grind MSW.Hull

section Local
variable {R S : Type} [CommRing R] [CommRing S]
variable {A B : Hull.Mod R} {x y : R} {i : Hom A B}

/-- Semilinear version of uniqueness across a point modification.
Only compatibility with one regular element is needed. -/
theorem determinedOver (t : Tower x y i) {D : Hull.Mod S} {u : S}
    (reg : Regular D u) (f g : B.elt → D.elt)
    (sf : ∀ b, f (B.act x b) = D.act u (f b))
    (sg : ∀ b, g (B.act x b) = D.act u (g b))
    (agree : ∀ a, f (i.app a) = g (i.app a)) :
    ∀ b, f b = g b := by
  induction t with
  | step j h =>
    intro b
    obtain ⟨a,ha⟩ := h.xLift b
    apply reg
    rw [← sf, ← sg, ← ha, agree]
  | join j k _ _ ih₁ ih₂ =>
    apply ih₂ f g sf sg
    apply ih₁ (fun b => f (k.app b)) (fun b => g (k.app b)) _ _ agree
    · intro b; dsimp only; rw [k.linear,sf]
    · intro b; dsimp only; rw [k.linear,sg]

/-- A canonical comparison on a chart is unique even when tested after
restriction to a different ring. -/
theorem onOverlap (t : Tower x y i) {D : Hull.Mod S} {u : S}
    (reg : Regular D u) {c : Hom (dual (dual A)) B}
    (iso : Iso c) (extendsMap : comp c (ev A) = i)
    (f g : (dual (dual A)).elt → D.elt)
    (sf : ∀ b, f ((dual (dual A)).act x b) = D.act u (f b))
    (sg : ∀ b, g ((dual (dual A)).act x b) = D.act u (g b))
    (agree : ∀ a, f ((ev A).app a) = g ((ev A).app a)) :
    ∀ b, f b = g b := by
  obtain ⟨inv,left,_⟩ := Hull.inverse iso
  have e : ∀ a, inv.app (i.app a) = (ev A).app a := by
    intro a
    rw [←extendsMap]
    exact left _
  have eq := determinedOver t reg (fun b => f (inv.app b)) (fun b => g (inv.app b))
    (by intro b; dsimp only; rw [inv.linear,sf]) (by intro b; dsimp only; rw [inv.linear,sg])
    (by intro a; dsimp only; rw [e,agree])
  intro b
  have h := eq (c.app b)
  dsimp only at h
  rw [left] at h
  exact h

end Local

section Diagrams

/-- F is the point-modified module, D the ambient reflexive module.
A restriction can point from a chart into the intersection of two charts.
Only compatibility with the chosen parameters and with evaluation is used. -/
structure Charts (U : Type) (R : U → Type) [∀ i, CommRing (R i)] where
  F : ∀ i, Hull.Mod (R i)
  D : ∀ i, Hull.Mod (R i)
  incl : ∀ i, Hom (F i) (D i)
  x : ∀ i, R i
  y : ∀ i, R i
  dep : ∀ i, Depth (ring (R i)) (x i) (y i)
  tower : ∀ i, Tower (x i) (y i) (incl i)
  arrows : U → U → Prop
  xres : ∀ i j, arrows i j → R j
  resF : ∀ i j, arrows i j → (F i).elt → (F j).elt
  resHull : ∀ i j, arrows i j → (dual (dual (F i))).elt → (dual (dual (F j))).elt
  resD : ∀ i j, arrows i j → (D i).elt → (D j).elt
  reg : ∀ i j (a : arrows i j), Regular (D j) (xres i j a)
  hullScalar : ∀ i j (a : arrows i j) b,
    resHull i j a ((dual (dual (F i))).act (x i) b) =
    (dual (dual (F j))).act (xres i j a) (resHull i j a b)
  targetScalar : ∀ i j (a : arrows i j) b,
    resD i j a ((D i).act (x i) b) = (D j).act (xres i j a) (resD i j a b)
  evalRes : ∀ i j (a : arrows i j) b,
    resHull i j a ((ev (F i)).app b) = (ev (F j)).app (resF i j a b)
  inclRes : ∀ i j (a : arrows i j) b,
    resD i j a ((incl i).app b) = (incl j).app (resF i j a b)


variable {U : Type} {R : U → Type} [∀ i, CommRing (R i)] (A : Charts U R)

abbrev Comparison := ∀ i, Hom (dual (dual (A.F i))) (A.D i)

def Compatible (g : Comparison A) : Prop :=
  (∀ i, Iso (g i) ∧ comp (g i) (ev (A.F i)) = A.incl i) ∧
    ∀ i j (a : A.arrows i j) b,
      A.resD i j a ((g i).app b) = (g j).app (A.resHull i j a b)

/-- The comparison isomorphisms agree on overlaps. The proof uses density
of the point modification, so an arbitrary choice of local inverses gives
the same map on every smaller chart. -/
theorem descend (reflexive : ∀ i, Reflexive (A.D i)) :
    ∃ g : Comparison A, Compatible A g ∧ ∀ h : Comparison A, Compatible A h → h = g := by
  have e (i : U) := canonicalHull (A.tower i) (A.dep i) (reflexive i)
  let g : Comparison A := fun i => Classical.choose (e i)
  have hs (i) : Iso (g i) ∧ comp (g i) (ev (A.F i)) = A.incl i ∧
      ∀ h, comp h (ev (A.F i)) = A.incl i → h = g i := Classical.choose_spec (e i)
  have ge (i) (x) : (g i).app ((ev (A.F i)).app x) = (A.incl i).app x :=
    congrArg (fun m => m.app x) (hs i).2.1
  refine ⟨g,⟨fun i => ⟨(hs i).1,(hs i).2.1⟩,?_⟩,?_⟩
  · intro i j a
    apply onOverlap (A.tower i) (A.reg i j a) (hs i).1 (hs i).2.1
      (fun b => A.resD i j a ((g i).app b))
      (fun b => (g j).app (A.resHull i j a b))
    · intro b; rw [(g i).linear,A.targetScalar]
    · intro b; rw [A.hullScalar,(g j).linear]
    · intro b; rw [ge,A.inclRes,A.evalRes,ge]
  · intro h hh
    funext i
    exact (hs i).2.2 (h i) (hh.1 i).2


/-- The two kinds of ambient module for an inclusion of finite colength. -/
def DualIdeal {T : Type} [CommRing T] (B : Hull.Mod T) : Prop :=
  ∃ (I : Hull.Mod T) (μ : Form I) (p : I.elt),
    B = dual I ∧ Mono μ ∧ Regular (ring T) (μ.app p)

theorem charged (h : ∀ i, DualIdeal (A.D i)) :
    ∃ g : Comparison A, Compatible A g ∧ ∀ h : Comparison A, Compatible A h → h = g := by
  apply descend
  intro i
  obtain ⟨_,_,p,eq,m,hp⟩ := h i
  rw [eq]
  exact dualIdealReflexive m p hp

theorem neutral (h : ∀ i, A.D i = ring (R i)) :
    ∃ g : Comparison A, Compatible A g ∧ ∀ h : Comparison A, Compatible A h → h = g := by
  apply descend
  intro i
  rw [h i]
  exact unitReflexive _

end Diagrams

section Support
variable {R : Type} [CommRing R] {A B : Hull.Mod R} {x y : R} {i : Hom A B}

def ann (A : Hull.Mod R) (r : R) := ∀ a, A.act r a = A.zero

/-- Restriction of support as a closed subscheme, not just as a set. -/
theorem annihilator (t : Tower x y i) (reg : Regular B x) :
    ann A = ann B := by
  funext r
  apply propext
  constructor
  · intro h
    apply determinedOver t reg (fun b => B.act r b) (fun _ => B.zero)
    · intro b
      exact actComm B r x b
    · intro _
      change B.zero = B.act x B.zero
      rw [← B.scalarZero B.zero,← B.mul,show x*0=(0:R) by grind,B.scalarZero]
    · intro a
      change B.act r (i.app a) = B.zero
      rw [← i.linear, h, mapZero]
  · intro h a
    apply monoTower t
    rw [i.linear,h,mapZero]

end Support

end MSW.Descent
