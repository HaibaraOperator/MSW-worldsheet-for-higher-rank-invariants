import Hull

/-!
# Recovering a quotient and a curve ideal in Theorem 8.4

Quotient targets are allowed to vary. Equality of embedded kernels gives the
unique comparison isomorphism, and the comparison commutes with restriction.
A distinguished section of the dual of a reflexive ideal recovers the
ideal by evaluating all linear forms on that section.
-/

namespace MSW.QuotientFlag

open MSW.Hull Lean.Grind

variable {R : Type} [CommRing R] {A B C D : Hull.Mod R}

def sub (A : Hull.Mod R) (a b : A.elt) := A.plus a (A.act (-1) b)

theorem addSub (A : Hull.Mod R) (b : A.elt) : A.plus (A.act (-1) b) b = A.zero := by
  have h := A.add (-1) 1 b
  rw [show (-1:R)+1 = 0 by grind, A.scalarZero, A.one] at h
  exact h.symm

theorem subZero (A : Hull.Mod R) (a b : A.elt) : sub A a b = A.zero ↔ a = b := by
  unfold sub
  constructor
  · intro h
    have e := congrArg (fun z => A.plus z b) h
    change A.plus (A.plus a (A.act (-1) b)) b = A.plus A.zero b at e
    rw [A.assoc, addSub, A.comm a A.zero, A.unit,A.unit] at e
    exact e
  · intro h
    rw [h,A.comm,addSub]

theorem sameFibre (q : Hom A B) (a b : A.elt) :
    q.app (sub A a b) = B.zero ↔ q.app a = q.app b := by
  unfold sub
  rw [q.add,q.linear]
  exact subZero B _ _

def SameKernel (q : Hom A B) (p : Hom A C) : Prop :=
  ∀ a, q.app a = B.zero ↔ p.app a = C.zero

variable {q : Hom A B} {p : Hom A C}

theorem epiCancel (hq : Onto q) {f g : Hom B C}
    (eq : comp f q = comp g q) : f = g := by
  apply homExt
  intro b
  obtain ⟨a,rfl⟩ := hq b
  exact congrArg (fun u => u.app a) eq

/-- Descent along the quotient map. No splitting of q as a module map
is assumed. The chosen lift disappears by the kernel condition. -/
theorem descend (hq : Onto q)
    (kills : ∀ a, q.app a = B.zero → p.app a = C.zero) :
    ∃ f : Hom B C, comp f q = p ∧ ∀ g, comp g q = p → g = f := by
  let s (b : B.elt) := Classical.choose (hq b)
  have qs (b) : q.app (s b) = b := Classical.choose_spec (hq b)
  have independent (a b) (h : q.app a = q.app b) : p.app a = p.app b :=
    (sameFibre p a b).mp (kills _ ((sameFibre q a b).mpr h))
  let f : Hom B C := {
    app := fun b => p.app (s b)
    add := by
      intro a b
      rw [← p.add]
      apply independent
      rw [qs, q.add, qs, qs]
    linear := by
      intro r a
      rw [← p.linear]
      apply independent
      rw [qs,q.linear,qs] }
  have eq : comp f q = p := homExt (fun a => independent _ _ (qs (q.app a)))
  exact ⟨f, eq, fun _ e => epiCancel hq (e.trans eq.symm)⟩

/-- The unique quotient comparison. Both surjections can have distinct targets. -/
theorem quotientIso (hq : Onto q) (hp : Onto p) (h : SameKernel q p) :
    ∃ f : Hom B C, Iso f ∧ comp f q = p ∧ ∀ g, comp g q = p → g = f := by
  obtain ⟨f,e,uniq⟩ := descend hq (fun a => (h a).mp)
  have fac (a : A.elt) : f.app (q.app a) = p.app a :=
    congrArg (fun g => g.app a) e
  refine ⟨f,⟨?_,?_⟩,e,uniq⟩
  · intro a b eq
    obtain ⟨u,rfl⟩ := hq a
    obtain ⟨v,rfl⟩ := hq b
    rw [fac,fac] at eq
    exact (sameFibre q u v).mp ((h _).mpr ((sameFibre p u v).mpr eq))
  · intro c
    obtain ⟨a,rfl⟩ := hp c
    exact ⟨q.app a,fac _⟩

/-- Naturality of quotient comparisons. Restriction maps can change the
base ring. The commuting squares need only hold on elements. -/
theorem compatible {S : Type} [CommRing S] {A' B' C' : Hull.Mod S}
    (hq : Onto q) {q' : Hom A' B'} {p' : Hom A' C'}
    {f : Hom B C} {g : Hom B' C'} (hf : comp f q = p) (hg : comp g q' = p')
    (u : A.elt → A'.elt) (v : B.elt → B'.elt) (w : C.elt → C'.elt)
    (sq : ∀ a, v (q.app a) = q'.app (u a))
    (sp : ∀ a, w (p.app a) = p'.app (u a)) :
    ∀ b, w (f.app b) = g.app (v b) := by
  intro b
  obtain ⟨a,rfl⟩ := hq b
  have h₁ : f.app (q.app a) = p.app a := congrArg (fun k => k.app a) hf
  have h₂ : g.app (q'.app (u a)) = p'.app (u a) := congrArg (fun k => k.app (u a)) hg
  rw [h₁,sq,sp,h₂]

/-- An actual quotient of a fixed source, before identifying isomorphic
targets. The quotient below does not choose a basis of the target. -/
structure Presentation (A : Hull.Mod R) where
  target : Hull.Mod R
  map : Hom A target
  onto : Onto map

def Identified (u v : Presentation A) : Prop :=
  ∃ f : Hom u.target v.target, Iso f ∧ comp f u.map = v.map

abbrev QuotPoint (A : Hull.Mod R) := Quot (@Identified R _ A)

def point (u : Presentation A) : QuotPoint A := Quot.mk Identified u

def kernel (z : QuotPoint A) : A.elt → Prop :=
  Quot.lift (fun u : Presentation A => fun a => u.map.app a = u.target.zero) (by
    intro u v h
    obtain ⟨f,hf,e⟩ := h
    funext a
    apply propext
    change u.map.app a = u.target.zero ↔ v.map.app a = v.target.zero
    rw [← e]
    change u.map.app a = u.target.zero ↔ f.app (u.map.app a) = v.target.zero
    rw [← mapZero f]
    exact ⟨fun e => congrArg f.app e,fun e => hf.1 _ _ e⟩) z

theorem quotExt {u v : Presentation A} (h : SameKernel u.map v.map) :
    point u = point v := by
  obtain ⟨f,iso,e,_⟩ := quotientIso u.onto v.onto h
  exact Quot.sound ⟨f,iso,e⟩

/-- The map from quotient classes to embedded kernels is injective. -/
theorem kernelExt {u v : QuotPoint A} : u = v ↔ kernel u = kernel v := by
  refine ⟨congrArg kernel,?_⟩
  induction u using Quot.inductionOn with
  | _ u =>
    induction v using Quot.inductionOn with
    | _ v =>
      intro h
      apply quotExt (u:=u) (v:=v)
      intro a
      exact Iff.of_eq (congrFun h a)

/-- The image of μ is the embedded ideal when μ is a monomorphism.
For a reflexive module, evaluating all forms on the distinguished
section μ of its dual has exactly the same image. -/
def image (μ : Form A) (r : R) : Prop := ∃ a, μ.app a = r
def traceIdeal {D : Hull.Mod R} (s : D.elt) (r : R) : Prop :=
  ∃ f : Form D, f.app s = r

theorem recoverIdeal (μ : Form A) (reflexive : Reflexive A) :
    traceIdeal (D:=dual A) μ = image μ := by
  funext r
  apply propext
  constructor
  · rintro ⟨f,e⟩
    obtain ⟨a,ha⟩ := reflexive.2 f
    exact ⟨a,(congrArg (fun u : Form (dual A) => u.app μ) ha).trans e⟩
  · rintro ⟨a,e⟩
    exact ⟨(ev A).app a,e⟩

/-- A change of section by a unit is absorbed into the linear form. -/
theorem scaleTrace (s : A.elt) (t z : R) (ht : t*z = 1) :
    traceIdeal (D:=A) (A.act t s) = traceIdeal (D:=A) s := by
  funext r
  apply propext
  constructor
  · rintro ⟨f,e⟩
    rw [f.linear] at e
    exact ⟨scaleForm t f,e⟩
  · rintro ⟨f,e⟩
    refine ⟨scaleForm z f,?_⟩
    rw [(scaleForm z f).linear]
    change t*(z*f.app s) = r
    rw [show t*(z*(f.app s:R)) = (t*z)*f.app s by grind,ht,e]
    grind

theorem transportTrace {f : Hom A B} (hf : Iso f) (s : A.elt) :
    traceIdeal (D:=A) s = traceIdeal (D:=B) (f.app s) := by
  funext r
  apply propext
  constructor
  · rintro ⟨u,hu⟩
    obtain ⟨v,hv⟩ := (transposeIso hf).2 u
    exact ⟨v,(congrArg (fun w : Form A => w.app s) hv).trans hu⟩
  · rintro ⟨v,hv⟩
    exact ⟨comp v f,hv⟩

/-- Two isomorphic dual ideals with the same projective section recover
the same embedded curve ideal. The unit and its inverse are explicit. -/
theorem curveExt {μ : Form A} {ν : Form B} {f : Hom (dual A) (dual B)}
    (ra : Reflexive A) (rb : Reflexive B) (hf : Iso f)
    {t z : R} (ht : t*z = 1) (line : f.app μ = (dual B).act t ν) :
    image μ = image ν := by
  rw [← recoverIdeal μ ra, ← recoverIdeal ν rb, transportTrace hf μ, line]
  exact scaleTrace (A:=dual B) ν t z ht

/-- The kernel of a surface-to-curve map is reflexive if the curve has
a regular parameter and its ideal agrees with its double dual away from
the closed point. The latter input is expressed by the finite filtration
of the evaluation cokernel. -/
theorem curveReflexive {μ : Form A} {res : Hom (ring R) C} {x y : R}
    (d : Depth (ring R) x y) (mono : Mono μ) (reg : Regular C x)
    (vanish : ∀ a, res.app (μ.app a) = C.zero)
    (exactness : ∀ b, res.app b = C.zero → ∃ a, μ.app a = b)
    (finite : Tower x y (ev A)) : Reflexive A := by
  have di := kernelDepth mono d reg vanish exactness
  exact ⟨monoTower finite, noPointExtension finite di (dualRegular (dual A) d.first)⟩

/-- Transport an embedded quotient along an isomorphism of source modules. -/
def pull {f : Hom A B} (hf : Iso f) (v : Presentation B) : Presentation A where
  target := v.target
  map := comp v.map f
  onto := by
    intro b
    obtain ⟨s,hs⟩ := v.onto b
    obtain ⟨a,ha⟩ := hf.2 s
    exact ⟨a,(congrArg v.map.app ha).trans hs⟩

/-- With the hull and its projective section identified, the kernel
comparison determines both the curve and the point of the Quot space. -/
theorem flagExt {μ : Form A} {ν : Form B} {f : Hom (dual A) (dual B)}
    (ra : Reflexive A) (rb : Reflexive B) (hf : Iso f)
    {t z : R} (ht : t*z = 1) (line : f.app μ = (dual B).act t ν)
    (u : Presentation (dual A)) (v : Presentation (dual B))
    (matchKernel : ∀ a, u.map.app a = u.target.zero ↔ v.map.app (f.app a) = v.target.zero) :
    image μ = image ν ∧ point u = point (pull hf v) :=
  ⟨curveExt ra rb hf ht line,quotExt matchKernel⟩

/-- Naturality of the double dual transports the *embedded* kernel of a
point modification, even if one only starts with an abstract isomorphism
of the modified modules. -/
theorem transportHull {i : Hom C A} {j : Hom D B} {w : Hom C D}
    (left : Recovers i) (right : Recovers j) (hw : Iso w) :
    ∃ f : Hom A B, Iso f ∧ comp f i = comp j w := by
  obtain ⟨a,ha,ea⟩ := left
  obtain ⟨b,hb,eb⟩ := right
  obtain ⟨v,va,av⟩ := inverse ha
  have hv : Iso v := by
    constructor
    · intro x y h
      exact (av x).symm.trans ((congrArg a.app h).trans (av y))
    · exact fun u => ⟨a.app u,va u⟩
  let w₂ := transpose (transpose w)
  have hw₂ : Iso w₂ := transposeIso (transposeIso hw)
  refine ⟨comp b (comp w₂ v), compIso hb (compIso hw₂ hv), homExt (fun c => ?_)⟩
  change b.app (w₂.app (v.app (i.app c))) = j.app (w.app c)
  rw [← ea,va]
  exact eb _

theorem matchEmbedded {i : Hom C A} {j : Hom D B} {w : Hom C D} {f : Hom A B}
    (u : Presentation A) (v : Presentation B)
    (left : ∀ a, u.map.app a = u.target.zero ↔ ∃ c, i.app c = a)
    (right : ∀ b, v.map.app b = v.target.zero ↔ ∃ d, j.app d = b)
    (hw : Onto w) (hf : Mono f) (square : comp f i = comp j w) :
    SameKernel u.map (comp v.map f) := by
  intro a
  have e (c) : f.app (i.app c) = j.app (w.app c) :=
    congrArg (fun h => h.app c) square
  change u.map.app a = u.target.zero ↔ v.map.app (f.app a) = v.target.zero
  rw [left,right]
  constructor
  · rintro ⟨c,rfl⟩
    exact ⟨w.app c,(e c).symm⟩
  · rintro ⟨d,h⟩
    obtain ⟨c,rfl⟩ := hw d
    exact ⟨c,hf _ _ ((e c).trans h)⟩

/-- Local reconstruction. The projective-section input can be supplied by
a one-dimensional global section space after choosing the induced hull
isomorphism. Equality of embedded kernels is derived from exactness. -/
theorem recoverFlag {μ : Form A} {ν : Form B}
    {i : Hom C (dual A)} {j : Hom D (dual B)} {w : Hom C D}
    (ra : Reflexive A) (rb : Reflexive B)
    (ri : Recovers i) (rj : Recovers j) (hw : Iso w)
    (u : Presentation (dual A)) (v : Presentation (dual B))
    (left : ∀ a, u.map.app a = u.target.zero ↔ ∃ c, i.app c = a)
    (right : ∀ b, v.map.app b = v.target.zero ↔ ∃ d, j.app d = b)
    (line : ∀ f : Hom (dual A) (dual B), Iso f → comp f i = comp j w →
      ∃ t z : R, t*z = 1 ∧ f.app μ = (dual B).act t ν) :
    image μ = image ν ∧
      ∃ (f : Hom (dual A) (dual B)) (hf : Iso f),
        comp f i = comp j w ∧ point u = point (pull hf v) := by
  obtain ⟨f,hf,square⟩ := transportHull ri rj hw
  obtain ⟨t,z,ht,hline⟩ := line f hf square
  have h := matchEmbedded u v left right hw.2 hf.1 square
  have result := flagExt ra rb hf ht hline u v h
  exact ⟨result.1,f,hf,square,result.2⟩

end MSW.QuotientFlag
