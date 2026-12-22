import QuotientFlag

/-! # A finite point quotient constructed from the embedded modification

We build the quotient module rather than taking a surjection as input.
The representative calculations are over an arbitrary commutative ring.
-/
namespace MSW.PointQuotient

open Lean.Grind MSW.Hull MSW.QuotientFlag
variable {R : Type} [CommRing R] {A B : Hull.Mod R}

def same (i : Hom A B) (u v : B.elt) := ∃ a, B.plus u (i.app a) = v

theorem refl (i : Hom A B) (u) : same i u u :=
  ⟨A.zero, by rw [mapZero,B.comm,B.unit]⟩

theorem symm (i : Hom A B) {u v} (e : same i u v) : same i v u := by
  obtain ⟨a,rfl⟩ := e
  exact ⟨A.act (-1) a,by rw [i.linear,B.assoc,B.comm (i.app a),addSub,B.comm,B.unit]⟩

theorem trans (i : Hom A B) {u v w} (e : same i u v) (f : same i v w) : same i u w := by
  obtain ⟨a,rfl⟩ := e
  obtain ⟨b,rfl⟩ := f
  exact ⟨A.plus a b, by rw [i.add,B.assoc]⟩

def rel (i : Hom A B) : Setoid B.elt where
  r := same i
  iseqv := ⟨refl i, symm i, trans i⟩

abbrev Target (i : Hom A B) := Quotient (rel i)
def cls (i : Hom A B) (u : B.elt) : Target i := Quotient.mk (rel i) u

def plus (i : Hom A B) (u v : Target i) : Target i :=
  Quotient.liftOn₂ u v (fun a b => cls i (B.plus a b)) (by
    intro a b a' b' h k
    change same i a a' at h
    change same i b b' at k
    obtain ⟨x,rfl⟩ := h
    obtain ⟨y,rfl⟩ := k
    apply Quotient.sound
    refine ⟨A.plus x y,?_⟩
    rw [i.add,B.assoc,←B.assoc b (i.app x),B.comm b (i.app x),B.assoc,B.assoc])

def act (i : Hom A B) (t : R) (u : Target i) : Target i :=
  Quotient.liftOn u (fun a => cls i (B.act t a)) (by
    intro a b h
    change same i a b at h
    obtain ⟨x,rfl⟩ := h
    apply Quotient.sound
    exact ⟨A.act t x,by rw [i.linear,B.dist]⟩)

def quotient (i : Hom A B) : Hull.Mod R where
  elt := Target i
  zero := cls i B.zero
  plus := plus i
  act := act i
  assoc := by
    intro a b c
    induction a using Quotient.inductionOn
    induction b using Quotient.inductionOn
    induction c using Quotient.inductionOn
    exact congrArg (cls i) (B.assoc _ _ _)
  comm := by
    intro a b
    induction a using Quotient.inductionOn
    induction b using Quotient.inductionOn
    exact congrArg (cls i) (B.comm _ _)
  unit := by
    intro a
    induction a using Quotient.inductionOn
    exact congrArg (cls i) (B.unit _)
  mul := by
    intro r s a
    induction a using Quotient.inductionOn
    exact congrArg (cls i) (B.mul _ _ _)
  one := by
    intro a
    induction a using Quotient.inductionOn
    exact congrArg (cls i) (B.one _)
  scalarZero := by
    intro a
    induction a using Quotient.inductionOn
    exact congrArg (cls i) (B.scalarZero _)
  add := by
    intro r s a
    induction a using Quotient.inductionOn
    exact congrArg (cls i) (B.add _ _ _)
  dist := by
    intro r a b
    induction a using Quotient.inductionOn
    induction b using Quotient.inductionOn
    exact congrArg (cls i) (B.dist _ _ _)

def projection (i : Hom A B) : Hom B (quotient i) :=
  ⟨cls i,fun _ _ => rfl,fun _ _ => rfl⟩

theorem surjective (i : Hom A B) : Onto (projection i) := by
  intro z
  change Target i at z
  induction z using Quotient.inductionOn with
  | _ a => exact ⟨a,rfl⟩

theorem kernelImage (i : Hom A B) (b : B.elt) :
    (projection i).app b = (quotient i).zero ↔ ∃ a, i.app a = b := by
  constructor
  · intro h
    have e : same i B.zero b := Quotient.exact h.symm
    obtain ⟨a,ha⟩ := e
    rw [B.unit] at ha
    exact ⟨a,ha⟩
  · rintro ⟨a,rfl⟩
    symm
    exact Quotient.sound (s:=rel i) (a:=B.zero) (b:=i.app a) (show same i B.zero (i.app a) from ⟨a,B.unit _⟩)

def present (i : Hom A B) : Presentation B :=
  ⟨quotient i,projection i,surjective i⟩

theorem classUnique (i : Hom A B) (u : Presentation B)
    (h : ∀ b, u.map.app b = u.target.zero ↔ ∃ a, i.app a = b) :
    point u = point (present i) := by
  apply quotExt
  intro b
  exact (h b).trans (kernelImage i b).symm

section Restriction
variable {S : Type} [CommRing S] {A' B' : Hull.Mod S}
    {i : Hom A B} {j : Hom A' B'}

/-- Restriction to a smaller chart preserves the equivalence relation.
The rings on the two charts may differ. -/
def restrict (i : Hom A B) (j : Hom A' B') (u : A.elt → A'.elt) (v : B.elt → B'.elt)
    (add : ∀ b c, v (B.plus b c) = B'.plus (v b) (v c))
    (sq : ∀ a, v (i.app a) = j.app (u a)) : Target i → Target j :=
  Quotient.lift (fun b => cls j (v b)) (by
    intro b c h
    change same i b c at h
    obtain ⟨a,rfl⟩ := h
    apply Quotient.sound
    exact ⟨u a,by rw [add,sq]⟩)

theorem uniqueRestriction (v w : Target i → Target j)
    (h : ∀ a, v (cls i a) = w (cls i a)) : v = w := by
  funext b
  induction b using Quotient.inductionOn
  exact h _

end Restriction

/-- One point layer is killed by both parameters. -/
theorem quotientStep {i : Hom A B} {x y : R} (s : Step x y i) (c : (quotient i).elt) :
    (quotient i).act x c = (quotient i).zero ∧ (quotient i).act y c = (quotient i).zero := by
  obtain ⟨b,rfl⟩ := surjective i c
  rw [← (projection i).linear,← (projection i).linear, kernelImage,kernelImage]
  exact ⟨s.xLift b,s.yLift b⟩

end MSW.PointQuotient
