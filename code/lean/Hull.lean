import Std

/-!
# Depth and point modifications on a surface

Theorem 8.1 and Theorem 8.4 use two facts at the stalks. An inclusion with
finite-length cokernel cannot enlarge a depth-two module inside a module
regular for the first parameter. Removing a finite-length quotient from a
dual ideal preserves its double dual. We prove these using modules over
a commutative ring, with neither a domain nor an irreducibility assumption.

The geometric input is a regular pair of parameters on the local ring. The
composition series of a finite-length quotient is supplied by its inverse
images. Each successive factor is killed by both parameters.
-/

namespace MSW.Hull
open Lean.Grind

/-- A module with the operations used below. Additive inverses come from
multiplication by -1. -/
structure Mod (R : Type) [CommRing R] where
  elt : Type
  zero : elt
  plus : elt → elt → elt
  act : R → elt → elt
  assoc : ∀ a b c, plus (plus a b) c = plus a (plus b c)
  comm : ∀ a b, plus a b = plus b a
  unit : ∀ a, plus zero a = a
  mul : ∀ r s a, act (r*s) a = act r (act s a)
  one : ∀ a, act 1 a = a
  scalarZero : ∀ a, act 0 a = zero
  add : ∀ r s a, act (r+s) a = plus (act r a) (act s a)
  dist : ∀ r a b, act r (plus a b) = plus (act r a) (act r b)

variable {R : Type} [CommRing R] {A B C D : Mod R}

structure Hom (A B : Mod R) where
  app : A.elt → B.elt
  add : ∀ a b, app (A.plus a b) = B.plus (app a) (app b)
  linear : ∀ t a, app (A.act t a) = B.act t (app a)

theorem homExt {f g : Hom A B} (h : ∀ a, f.app a = g.app a) : f = g := by
  cases f; cases g
  congr
  exact funext h

def identity (A : Mod R) : Hom A A :=
  ⟨id, fun _ _ => rfl, fun _ _ => rfl⟩

def comp (g : Hom B C) (f : Hom A B) : Hom A C where
  app a := g.app (f.app a)
  add a b := by rw [f.add,g.add]
  linear t a := by rw [f.linear,g.linear]

def Mono (f : Hom A B) := ∀ a b, f.app a = f.app b → a = b
def Onto (f : Hom A B) := ∀ b, ∃ a, f.app a = b

def Regular (A : Mod R) (x : R) :=
  ∀ a b, A.act x a = A.act x b → a = b

/-- The injectivity conditions for a regular pair. -/
structure Depth (A : Mod R) (x y : R) : Prop where
  first : Regular A x
  second : ∀ a b, A.act y a = A.act x b → ∃ c, A.act x c = a

theorem actComm (A : Mod R) (x y : R) (a : A.elt) :
    A.act x (A.act y a) = A.act y (A.act x a) := by
  rw [← A.mul, ← A.mul, show x*y = y*x by grind]

/-- A filtration factor annihilated by both parameters. -/
structure Step (x y : R) (i : Hom A B) : Prop where
  mono : Mono i
  xLift : ∀ b, ∃ a, i.app a = B.act x b
  yLift : ∀ b, ∃ a, i.app a = B.act y b

/-- Pull back a filtration of the quotient. A zero cokernel counts as
a single trivial step. This also permits factors of dimension greater than one. -/
inductive Tower (x y : R) : {A B : Mod R} → Hom A B → Prop
  | step {A B : Mod R} (i : Hom A B) (h : Step x y i) : Tower x y i
  | join {A B C : Mod R} (i : Hom A B) (j : Hom B C)
      (u : Tower x y i) (v : Tower x y j) : Tower x y (comp j i)

variable {x y : R} {i : Hom A B}

theorem monoTower (t : Tower x y i) : Mono i := by
  induction t with
  | step _ h => exact h.mono
  | join i j _ _ u v => exact fun a b e => u a b (v _ _ e)

theorem commuteLift {b : B.elt} {u v : A.elt} (m : Mono i)
    (hx : i.app u = B.act x b) (hy : i.app v = B.act y b) :
    A.act y u = A.act x v := by
  apply m
  rw [i.linear, i.linear, hx, hy, actComm]

theorem determined (t : Tower x y i) (h : Regular C x)
    (f g : Hom B C) (agree : ∀ a, f.app (i.app a) = g.app (i.app a)) : f = g := by
  induction t with
  | step i u =>
    apply homExt
    intro b
    obtain ⟨a,hx⟩ := u.xLift b
    apply h
    rw [← f.linear, ← g.linear, ← hx,agree]
  | join i j _ _ u v =>
    have e := u (comp f j) (comp g j) agree
    exact v f g (fun b => congrArg (fun k => k.app b) e)

/-- For an element b choose lifts of xb and yb. Commutativity gives the
relation needed to divide the image of the first lift by x. -/
theorem stepExtension (s : Step x y i) (d : Depth C x y) (f : Hom A C) :
    ∃ g : Hom B C, ∀ a, g.app (i.app a) = f.app a := by
  have div (b : B.elt) :
      ∃ c : C.elt, ∀ u, i.app u = B.act x b → C.act x c = f.app u := by
    obtain ⟨u,hx⟩ := s.xLift b
    obtain ⟨v,hy⟩ := s.yLift b
    have e := congrArg f.app (commuteLift s.mono hx hy)
    rw [f.linear, f.linear] at e
    obtain ⟨c,hc⟩ := d.second _ _ e
    refine ⟨c,fun u' h => ?_⟩
    rw [s.mono u' u (h.trans hx.symm), hc]
  let g (b : B.elt) := Classical.choose (div b)
  have hg (b : B.elt) := Classical.choose_spec (div b)
  have ga (a b : B.elt) : g (B.plus a b) = C.plus (g a) (g b) := by
    obtain ⟨u,hu⟩ := s.xLift a
    obtain ⟨v,hv⟩ := s.xLift b
    apply d.first
    have he : i.app (A.plus u v) = B.act x (B.plus a b) := by
      rw [i.add,hu,hv,B.dist]
    unfold g
    rw [hg _ _ he,C.dist,hg _ _ hu,hg _ _ hv,f.add]
  have gl (r : R) (a : B.elt) : g (B.act r a) = C.act r (g a) := by
    obtain ⟨u,hu⟩ := s.xLift a
    apply d.first
    have he : i.app (A.act r u) = B.act x (B.act r a) := by
      rw [i.linear,hu,actComm]
    unfold g
    rw [hg _ _ he,actComm,hg _ _ hu,f.linear]
  refine ⟨⟨g, ga, gl⟩,fun a => ?_⟩
  apply d.first
  exact (hg _ _ (i.linear x a)).trans (f.linear x a)

theorem extendMap (t : Tower x y i) (d : Depth C x y) (f : Hom A C) :
    ∃ g : Hom B C, ∀ a, g.app (i.app a) = f.app a := by
  induction t with
  | step _ s => exact stepExtension s d f
  | join _ _ _ _ u v =>
    obtain ⟨g,eg⟩ := u f
    obtain ⟨k,ek⟩ := v g
    exact ⟨k, fun a => (ek _).trans (eg a)⟩

/-- No nontrivial finite extension of a depth-two module inside a module
on which x acts injectively. The retraction extends the identity of A. -/
theorem noPointExtension (t : Tower x y i) (d : Depth A x y)
    (r : Regular B x) : Onto i := by
  obtain ⟨g,hg⟩ := extendMap t d (identity A)
  have eq := determined t r (comp i g) (identity B)
    (fun a => congrArg i.app (hg a))
  exact fun b => ⟨g.app b, congrArg (fun f => f.app b) eq⟩

/-- The coordinate ring as a module over itself. -/
abbrev ring (R : Type) [CommRing R] : Mod R where
  elt := R
  zero := 0
  plus := (· + ·)
  act := (· * ·)
  assoc := by intros; grind
  comm := by intros; grind
  unit := by intros; grind
  mul := by intros; grind
  one := by intros; grind
  scalarZero := by intros; grind
  add := by intros; grind
  dist := by intros; grind

abbrev Form (A : Mod R) := Hom A (ring R)

def zeroForm (A : Mod R) : Form A where
  app _ := 0
  add _ _ := by change (0:R) = 0+0; grind
  linear t _ := by change (0:R) = t*0; grind

def plusForm (u v : Form A) : Form A where
  app a := (u.app a:R) + v.app a
  add a b := by
    rw [u.add,v.add]
    change (u.app a:R)+u.app b+(v.app a+v.app b) = u.app a+v.app a+(u.app b+v.app b)
    grind
  linear t a := by
    rw [u.linear,v.linear]
    change t*(u.app a:R)+t*v.app a = t*(u.app a+v.app a)
    grind

def scaleForm (t : R) (u : Form A) : Form A where
  app a := t*(u.app a:R)
  add a b := by
    rw [u.add]
    change t*((u.app a:R)+u.app b) = t*u.app a+t*u.app b
    grind
  linear s a := by
    rw [u.linear]
    change t*(s*(u.app a:R)) = s*(t*u.app a)
    grind

def dual (A : Mod R) : Mod R where
  elt := Form A
  zero := zeroForm A
  plus := plusForm
  act := scaleForm
  assoc := by
    intro a b c
    apply homExt
    intro x
    exact (ring R).assoc (a.app x) (b.app x) (c.app x)
  comm := fun a b => homExt (fun t => (ring R).comm (a.app t) (b.app t))
  unit := fun a => homExt (fun t => (ring R).unit (a.app t))
  mul := fun r s a => homExt (fun t => (ring R).mul r s (a.app t))
  one := fun a => homExt (fun t => (ring R).one (a.app t))
  scalarZero := fun a => homExt (fun t => (ring R).scalarZero (a.app t))
  add := fun r s a => homExt (fun t => (ring R).add r s (a.app t))
  dist := fun r a b => homExt (fun t => (ring R).dist r (a.app t) (b.app t))

def transpose (i : Hom A B) : Hom (dual B) (dual A) where
  app u := comp u i
  add _ _ := rfl
  linear _ _ := rfl

def ev (A : Mod R) : Hom A (dual (dual A)) where
  app a := ⟨fun u => u.app a, fun _ _ => rfl, fun _ _ => rfl⟩
  add a b := homExt (fun u => u.add a b)
  linear r a := homExt (fun u => u.linear r a)

theorem dualRegular (A : Mod R) (h : Regular (ring R) x) : Regular (dual A) x := by
  intro u v e
  apply homExt
  intro a
  exact h _ _ (congrArg (fun w : Form A => w.app a) e)

/-- A regular pair on the surface ring is regular on every dual module.
For each input, divide the value of the first form by x. Its uniqueness
makes the result linear. -/
theorem dualDepth (A : Mod R) (d : Depth (ring R) x y) : Depth (dual A) x y := by
  refine ⟨dualRegular A d.first,?_⟩
  intro f g e
  have existsVal (a : A.elt) : ∃ c, (ring R).act x c = f.app a :=
    d.second _ (g.app a) (congrArg (fun w : Form A => w.app a) e)
  let u (a : A.elt) := Classical.choose (existsVal a)
  have hu (a : A.elt) : (ring R).act x (u a) = f.app a :=
    Classical.choose_spec (existsVal a)
  have ua (a b : A.elt) : u (A.plus a b) = (ring R).plus (u a) (u b) := by
    apply d.first
    rw [hu, (ring R).dist, hu, hu, f.add]
  have ul (r : R) (a : A.elt) : u (A.act r a) = (ring R).act r (u a) := by
    apply d.first
    rw [hu, actComm, hu, f.linear]
  exact ⟨⟨u, ua, ul⟩,homExt hu⟩

/-- In particular the inclusion F** → D of the CM hull in a dual ideal
with finite-length cokernel is an isomorphism. -/
theorem cmComparison {F I : Mod R} (d : Depth (ring R) x y)
    {j : Hom (dual (dual F)) (dual I)} (t : Tower x y j) :
    Mono j ∧ Onto j :=
  ⟨monoTower t, noPointExtension t (dualDepth (dual F) d) (dualRegular I d.first)⟩

def Iso (f : Hom A B) := Mono f ∧ Onto f
def Reflexive (A : Mod R) := Iso (ev A)

theorem restrictionIso (t : Tower x y i) (d : Depth (ring R) x y) :
    Iso (transpose i) := by
  constructor
  · intro f g e
    apply determined t d.first
    intro a
    exact congrArg (fun u : Form A => u.app a) e
  · intro f
    obtain ⟨g,h⟩ := extendMap t d f
    exact ⟨g,homExt h⟩

theorem inverse {f : Hom A B} (h : Iso f) :
    ∃ g : Hom B A, (∀ a, g.app (f.app a) = a) ∧ (∀ b, f.app (g.app b) = b) := by
  let g (b : B.elt) := Classical.choose (h.2 b)
  have fg (b) : f.app (g b) = b := Classical.choose_spec (h.2 b)
  have ga (a b) : g (B.plus a b) = A.plus (g a) (g b) := by
    apply h.1
    rw [fg, f.add, fg, fg]
  have gl (r : R) (b) : g (B.act r b) = A.act r (g b) := by
    apply h.1
    rw [fg,f.linear,fg]
  exact ⟨⟨g,ga,gl⟩,fun a => h.1 _ _ (fg (f.app a)),fg⟩

theorem transposeIso (h : Iso i) : Iso (transpose i) := by
  obtain ⟨g,hg,ig⟩ := inverse h
  constructor
  · intro f u e
    apply homExt
    intro b
    rw [← ig b]
    exact congrArg (fun w : Form A => w.app (g.app b)) e
  · intro f
    refine ⟨comp f g,homExt (fun a => ?_)⟩
    exact congrArg f.app (hg a)

theorem doubleTransposeIso (t : Tower x y i) (d : Depth (ring R) x y) :
    Iso (transpose (transpose i)) := transposeIso (restrictionIso t d)

/-- If I is an ideal containing a regular element p, every linear
functional u on I satisfies p u = u(p) incl. -/
theorem clearDenominator {μ : Form A} (hm : Mono μ)
    (p : A.elt) (u : Form A) :
    (dual A).act (μ.app p) u = (dual A).act (u.app p) μ := by
  apply homExt
  intro a
  have h : A.act (μ.app p) a = A.act (μ.app a) p := by
    apply hm
    rw [μ.linear, μ.linear]
    change (μ.app p:R) * μ.app a = μ.app a * μ.app p
    grind
  have eq := congrArg u.app h
  rw [u.linear, u.linear] at eq
  change (μ.app p:R)*u.app a = (u.app p:R)*μ.app a
  change (μ.app p:R)*u.app a = (μ.app a:R)*u.app p at eq
  grind

/-- The cokernel of I → I** is annihilated by every element of I. -/
theorem evalMultiple {μ : Form A} (hm : Mono μ)
    (p : A.elt) (φ : Form (dual A)) :
    (dual (dual A)).act (μ.app p) φ = (ev A).app (A.act (φ.app μ) p) := by
  apply homExt
  intro u
  change (ring R).act (μ.app p) (φ.app u) = u.app (A.act (φ.app μ) p)
  rw [← φ.linear, clearDenominator hm, φ.linear, u.linear]
  change (u.app p:R)*φ.app μ = (φ.app μ:R)*u.app p
  grind

/-- A dual ideal D = Hom(I,R) is reflexive when I contains a regular
element. Restriction along evaluation is the inverse of D → D**.
This proof does not assume that the inclusion I → I** is onto. -/
theorem dualIdealReflexive {μ : Form A} (hm : Mono μ)
    (p : A.elt) (hp : Regular (ring R) (μ.app p)) : Reflexive (dual A) := by
  constructor
  · intro f g h
    apply homExt
    intro a
    exact congrArg (fun w : Form (dual (dual A)) => w.app ((ev A).app a)) h
  · intro ψ
    let u := comp ψ (ev A)
    refine ⟨u, homExt (fun φ => ?_)⟩
    change φ.app u = ψ.app φ
    apply hp
    rw [← φ.linear, clearDenominator hm, φ.linear, ← ψ.linear, evalMultiple hm]
    have eq := ψ.linear (φ.app μ) ((ev A).app p)
    rw [← (ev A).linear] at eq
    rw [eq]
    change (u.app p:R)*φ.app μ = (φ.app μ:R)*u.app p
    grind

/-- The ordinary structure sheaf is reflexive over every commutative ring. -/
theorem unitReflexive (R : Type) [CommRing R] : Reflexive (ring R) := by
  constructor
  · intro u v e
    exact congrArg (fun z : Form (dual (ring R)) => z.app (identity _)) e
  · intro φ
    refine ⟨φ.app (identity _), homExt (fun w => ?_)⟩
    have m : (dual (ring R)).act (w.app 1) (identity _) = w := by
      apply homExt
      intro r
      have e := w.linear r 1
      change w.app ((r:R)*1) = (r:R)*w.app 1 at e
      rw [show (r:R)*1 = r by grind] at e
      change (w.app 1:R)*r = w.app r
      grind
    have e := φ.linear (w.app 1) (identity _)
    rw [m] at e
    have q := w.linear (φ.app (identity _)) 1
    change w.app ((φ.app (identity _):R)*1) = (φ.app (identity _):R)*w.app 1 at q
    rw [show (φ.app (identity _):R)*1 = φ.app (identity _) by grind] at q
    change φ.app w = (w.app 1:R)*φ.app (identity _) at e
    change w.app (φ.app (identity _)) = φ.app w
    grind

theorem compIso {j : Hom B C} (hj : Iso j) (hi : Iso i) : Iso (comp j i) := by
  constructor
  · exact fun a b e => hi.1 a b (hj.1 _ _ e)
  · intro c
    obtain ⟨b,hb⟩ := hj.2 c
    obtain ⟨a,ha⟩ := hi.2 b
    exact ⟨a,(congrArg j.app ha).trans hb⟩

/-- The canonical isomorphism from the double dual to the ambient
reflexive module intertwines evaluation with the original inclusion. -/
def Recovers (i : Hom A B) : Prop :=
  ∃ g : Hom (dual (dual A)) B, Iso g ∧ ∀ a, g.app ((ev A).app a) = i.app a

theorem hullRecovery (t : Tower x y i) (d : Depth (ring R) x y)
    (reflexive : Reflexive B) : Recovers i := by
  obtain ⟨v,he,ve⟩ := inverse reflexive
  have h : Iso v := by
    constructor
    · intro a b e
      exact (ve a).symm.trans ((congrArg (ev B).app e).trans (ve b))
    · exact fun b => ⟨(ev B).app b, he b⟩
  exact ⟨comp v (transpose (transpose i)), compIso h (doubleTransposeIso t d),
    fun a => he (i.app a)⟩

theorem chargedRecovery {I : Mod R} {μ : Form I} (hm : Mono μ)
    (p : I.elt) (hp : Regular (ring R) (μ.app p))
    {j : Hom A (dual I)} (t : Tower x y j) (d : Depth (ring R) x y) :
    Recovers j := hullRecovery t d (dualIdealReflexive hm p hp)

theorem neutralRecovery {j : Hom A (ring R)} (t : Tower x y j)
    (d : Depth (ring R) x y) : Recovers j :=
  hullRecovery t d (unitReflexive R)

/-! ## Constructing the tower from a power of the parameter ideal -/

/-- Every word of length n in x,y sends b into the image of i. -/
def level (i : Hom A B) (x y : R) : Nat → B.elt → Prop
  | 0, b => ∃ a, i.app a = b
  | n+1, b => level i x y n (B.act x b) ∧ level i x y n (B.act y b)

theorem levelImage (i : Hom A B) (x y : R) (n : Nat) (a : A.elt) :
    level i x y n (i.app a) := by
  induction n generalizing a with
  | zero => exact ⟨a,rfl⟩
  | succ n ih =>
    rw [level, ← i.linear, ← i.linear]
    exact ⟨ih _, ih _⟩

theorem levelAdd {n : Nat} {a b : B.elt}
    (ha : level i x y n a) (hb : level i x y n b) :
    level i x y n (B.plus a b) := by
  induction n generalizing a b with
  | zero =>
    obtain ⟨u,rfl⟩ := ha
    obtain ⟨v,rfl⟩ := hb
    exact ⟨A.plus u v,i.add _ _⟩
  | succ n ih =>
    rw [level] at ha hb
    rw [level,B.dist,B.dist]
    exact ⟨ih ha.1 hb.1,ih ha.2 hb.2⟩

theorem levelAct {n : Nat} {b : B.elt} (r : R) (h : level i x y n b) :
    level i x y n (B.act r b) := by
  induction n generalizing b with
  | zero =>
    obtain ⟨u,rfl⟩ := h
    exact ⟨A.act r u,i.linear _ _⟩
  | succ n ih =>
    rw [level] at h
    rw [level,actComm B x r,actComm B y r]
    exact ⟨ih h.1,ih h.2⟩

theorem mapZero (i : Hom A B) : i.app A.zero = B.zero := by
  have h := i.linear 0 A.zero
  rw [A.scalarZero,B.scalarZero] at h
  exact h

def layer (i : Hom A B) (x y : R) (n : Nat) : Mod R where
  elt := {b : B.elt // level i x y n b}
  zero := ⟨B.zero,by rw [← mapZero i]; exact levelImage i x y n _⟩
  plus a b := ⟨B.plus a.val b.val,levelAdd a.property b.property⟩
  act t a := ⟨B.act t a.val,levelAct t a.property⟩
  assoc a b c := Subtype.ext (B.assoc a.val b.val c.val)
  comm a b := Subtype.ext (B.comm a.val b.val)
  unit a := Subtype.ext (B.unit a.val)
  mul r s a := Subtype.ext (B.mul r s a.val)
  one a := Subtype.ext (B.one a.val)
  scalarZero a := Subtype.ext (B.scalarZero a.val)
  add r s a := Subtype.ext (B.add r s a.val)
  dist r a b := Subtype.ext (B.dist r a.val b.val)

def intoLayer (i : Hom A B) (x y : R) (n : Nat) : Hom A (layer i x y n) where
  app a := ⟨i.app a,levelImage i x y n a⟩
  add a b := Subtype.ext (i.add a b)
  linear r a := Subtype.ext (i.linear r a)

def fromLayer (i : Hom A B) (x y : R) (n : Nat) : Hom (layer i x y n) B where
  app b := b.val
  add _ _ := rfl
  linear _ _ := rfl

theorem levelCancel {j : Hom B C} (mj : Mono j) (n : Nat) (b : B.elt)
    (h : level (comp j i) x y n (j.app b)) : level i x y n b := by
  induction n generalizing b with
  | zero =>
    obtain ⟨a,ha⟩ := h
    exact ⟨a,mj _ _ ha⟩
  | succ n ih =>
    rw [level,← j.linear,← j.linear] at h
    exact ⟨ih _ h.1,ih _ h.2⟩

/-- The filtration need not be supplied. It follows from annihilation by
some power of (x,y), by taking successive inverse images of the socle. -/
theorem fromPower (m : Mono i) (n : Nat) (kill : ∀ b, level i x y n b) :
    Tower x y i := by
  induction n generalizing B with
  | zero => exact .step i ⟨m, fun _ => kill _, fun _ => kill _⟩
  | succ n ih =>
    let u := intoLayer i x y n
    let v := fromLayer i x y n
    have eq : comp v u = i := rfl
    have mv : Mono v := fun _ _ e => Subtype.ext e
    have mu : Mono u := fun _ _ e => m _ _ (congrArg v.app e)
    have l (b : (layer i x y n).elt) : level u x y n b :=
      levelCancel mv n b (by rw [eq]; exact b.property)
    have s : Step x y v := by
      refine ⟨mv, ?_, ?_⟩
      · intro b
        have h := kill b
        rw [level] at h
        exact ⟨⟨B.act x b,h.1⟩,rfl⟩
      · intro b
        have h := kill b
        rw [level] at h
        exact ⟨⟨B.act y b,h.2⟩,rfl⟩
    exact .join u v (ih mu l) (.step v s)

/-- A bound on the powers killing the quotient follows by descending any
filtration whose successive quotients are killed by the two parameters.
P k denotes the preimage in B of the kth filtered piece in B / i(A). -/
theorem fromFiltration (m : Mono i) (P : Nat → B.elt → Prop) (n : Nat)
    (bot : ∀ b, P 0 b → ∃ a, i.app a = b)
    (top : ∀ b, P n b)
    (lower : ∀ k, k < n → ∀ b, P (k+1) b → P k (B.act x b) ∧ P k (B.act y b)) :
    Tower x y i := by
  have claim (k : Nat) (h : k ≤ n) (b : B.elt) (hb : P k b) :
      level i x y k b := by
    induction k generalizing b with
    | zero => exact bot b hb
    | succ k ih =>
      obtain ⟨hx,hy⟩ := lower k h b hb
      exact ⟨ih (by omega) _ hx,ih (by omega) _ hy⟩
  exact fromPower m n (fun b => claim n (by omega) b (top b))

/-- Depth at the two-curve endpoint. The kernel of a map from a module
of depth two to one regular for x has depth two. No surjectivity is needed. -/
theorem kernelDepth {q : Hom B C} (m : Mono i) (d : Depth B x y)
    (reg : Regular C x)
    (vanish : ∀ a, q.app (i.app a) = C.zero)
    (exactness : ∀ b, q.app b = C.zero → ∃ a, i.app a = b) :
    Depth A x y := by
  constructor
  · intro a b e
    apply m
    apply d.first
    rw [← i.linear,← i.linear,e]
  · intro a b e
    have t := congrArg i.app e
    rw [i.linear,i.linear] at t
    obtain ⟨c,hc⟩ := d.second _ _ t
    have zero : q.app c = C.zero := by
      apply reg
      rw [← q.linear,hc,vanish]
      have z := C.mul x 0 C.zero
      rw [show x*0 = 0 by grind,C.scalarZero] at z
      exact z
    obtain ⟨u,hu⟩ := exactness c zero
    refine ⟨u,m _ _ ?_⟩
    rw [i.linear,hu,hc]

/-- If the middle term of the flag is itself a dual ideal, the required
depth follows from the surface ring. This is the endpoint local CM step. -/
theorem endpointDepth {I : Mod R} {u : Hom A (dual I)} {q : Hom (dual I) C}
    (d : Depth (ring R) x y) (m : Mono u) (reg : Regular C x)
    (vanish : ∀ a, q.app (u.app a) = C.zero)
    (exactness : ∀ b, q.app b = C.zero → ∃ a, u.app a = b) :
    Depth A x y := kernelDepth m (dualDepth I d) reg vanish exactness

/-- The comparison isomorphism with the dual ideal recovers the original
point modification, with the embedding fixed, in the strict range. -/
theorem recoverAndCompare {F I : Mod R} {u : Hom F (dual I)}
    (d : Depth (ring R) x y)
    {j : Hom (dual (dual F)) (dual I)} (t : Tower x y j)
    (commutes : ∀ a, j.app ((ev F).app a) = u.app a) :
    Recovers u := ⟨j,cmComparison d t,commutes⟩

/-- Compatibility of evaluation with an arbitrary module map. -/
theorem naturality (u : Hom A B) :
    comp (transpose (transpose u)) (ev A) = comp (ev B) u := rfl

/-- The hull isomorphism intertwining evaluation with the inclusion is
unique. Thus choices made in the local extension argument do not affect
the comparison map. -/
theorem canonicalHull (t : Tower x y i) (d : Depth (ring R) x y)
    (reflexive : Reflexive B) :
    ∃ g : Hom (dual (dual A)) B, Iso g ∧
      comp g (ev A) = i ∧
      ∀ h : Hom (dual (dual A)) B, comp h (ev A) = i → h = g := by
  obtain ⟨g,hg,agree⟩ := hullRecovery t d reflexive
  refine ⟨g,hg,homExt agree,?_⟩
  intro h hh
  obtain ⟨v,vg,_⟩ := inverse hg
  have reg : Regular B x := by
    intro a b e
    apply reflexive.1
    apply dualRegular (dual B) d.first
    rw [← (ev B).linear, ← (ev B).linear,e]
  have eq : comp h v = identity B := by
    apply determined t reg
    intro a
    have ha : v.app (i.app a) = (ev A).app a := by
      rw [← agree,vg]
    change h.app (v.app (i.app a)) = i.app a
    rw [ha]
    exact congrArg (fun l => l.app a) hh
  apply homExt
  intro a
  have e := congrArg (fun l => l.app (g.app a)) eq
  change h.app (v.app (g.app a)) = g.app a at e
  rw [vg] at e
  exact e

end MSW.Hull
