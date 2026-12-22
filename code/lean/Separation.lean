import Std

/-!
# Theorem 8.1. Independent evaluation in the strict range

We use a trivialization on a finite scheme. A subscheme is a quotient of
its finite coordinate algebra. The proof treats the scheme-theoretic
intersection and the residual ideal separately. It never counts support
points in place of lengths.
-/
namespace MSW.Separation

section Rank

variable {K : Type} [Lean.Grind.Field K]

abbrev Vec (K : Type) (n : Nat) := Fin n → K

def prepend {m : Nat} (a : K) (x : Vec K m) : Vec K (m+1) :=
  Fin.cases a x

def skip {n : Nat} (i : Fin (n+1)) (j : Fin n) :=
  if j.succ = i then (0 : Fin (n+1)) else j.succ

theorem recover {n : Nat} {i : Fin (n+1)} {z : Vec K (n+1)}
    (pivot : z i = 0) (other : ∀ j, z (skip i j) = 0) : ∀ j, z j = 0 := by
  intro j
  cases j using Fin.cases with
  | zero =>
    cases i using Fin.cases with
    | zero => exact pivot
    | succ k => simpa only [skip, if_pos rfl] using other k
  | succ k =>
    by_cases h : k.succ = i
    · rw [h,pivot]
    · simpa only [skip, if_neg h] using other k

/-- Linear map in coordinates, with trivial kernel. -/
structure Embedding (K : Type) [Lean.Grind.Field K] (m n : Nat) where
  app : Vec K m → Vec K n
  combine : ∀ (x y : Vec K m) (a : K) (i : Fin n),
    app (fun j => x j + a*y j) i = app x i + a*app y i
  faithful : ∀ x, (∀ i, app x i = 0) → ∀ j, x j = 0

def e₀ (K : Type) [Lean.Grind.Field K] (m : Nat) :=
  prepend (1 : K) (fun _ : Fin m => 0)

theorem pivotExists {m n : Nat} (f : Embedding K (m+1) n) :
    ∃ i, f.app (e₀ K m) i ≠ 0 := by
  apply Classical.byContradiction
  intro h
  have he := f.faithful (e₀ K m)
    (fun i => Classical.byContradiction fun hn => h ⟨i,hn⟩) 0
  simp only [e₀,prepend,Fin.cases_zero] at he
  grind

/-- Eliminate the first basis element using a nonzero coordinate of its image. -/
def eliminate {m n : Nat} (f : Embedding K (m+1) (n+1))
    (i : Fin (n+1)) (nz : f.app (e₀ K m) i ≠ 0) : Embedding K m n := by
  let a := fun x : Vec K m => -(f.app (prepend 0 x) i) * (f.app (e₀ K m) i)⁻¹
  let lift := fun (x : Vec K m) (j : Fin (m+1)) =>
    prepend 0 x j + a x * e₀ K m j
  have pv (x) : f.app (lift x) i = 0 := by
    unfold lift
    rw [f.combine]
    unfold a
    grind
  refine { app := fun x j => f.app (lift x) (skip i j), combine := ?_, faithful := ?_ }
  · intro x y c k
    have e : prepend 0 (fun j => x j+c*y j) =
        (fun j => prepend 0 x j + c*prepend 0 y j) := by
      funext j
      cases j using Fin.cases <;> simp only [prepend,Fin.cases_zero,Fin.cases_succ] <;> grind
    have g : a (fun j => x j+c*y j) = a x + c*a y := by
      unfold a
      rw [e,f.combine]
      grind
    have u : lift (fun j => x j+c*y j) = (fun j => lift x j + c*lift y j) := by
      funext j
      unfold lift
      rw [e,g]
      grind
    rw [u,f.combine]
  · intro x zero k
    have h := f.faithful (lift x) (recover (pv x) zero) k.succ
    simp only [lift,e₀,prepend,Fin.cases_succ] at h
    grind

theorem dimension {m n : Nat} (f : Embedding K m n) : m ≤ n := by
  induction m generalizing n with
  | zero => omega
  | succ m ih =>
    obtain ⟨i,hi⟩ := pivotExists f
    cases n with
    | zero => exact i.elim0
    | succ n => exact Nat.succ_le_succ (ih (eliminate f i hi))

end Rank

/-- Sections expressed as rational functions using a generic trivialization.
Only independence and compatibility with linear combinations are needed. -/
structure Sections (K F : Type) [Lean.Grind.Field K] [Lean.Grind.Field F]
    (c : K → F) (n : Nat) where
  value : Vec K n → F
  linear : ∀ x y a, value (fun i => x i + a*y i) = value x + c a * value y
  injective : Function.Injective value
  zero : value (fun _ => 0) = 0

section Pencil
variable {K F : Type} [Lean.Grind.Field K] [Lean.Grind.Field F] {c : K → F}

/-- On an integral curve a generically nonzero map of rank-one
torsion-free sheaves is multiplication by a nonzero rational function. -/
theorem multiplication {m n : Nat} (X : Sections K F c m) (Y : Sections K F c n)
    {g : F} (nz : g ≠ 0) (maps : ∀ x, ∃ y, Y.value y = g*X.value x) :
    m ≤ n := by
  let f := fun x => Classical.choose (maps x)
  have h (x) : Y.value (f x) = g * X.value x := Classical.choose_spec (maps x)
  apply dimension (K:=K)
  refine { app := f, combine := ?_, faithful := ?_ }
  · intro x y a i
    have e : f (fun j => x j + a*y j) = fun j => f x j + a*f y j := by
      apply Y.injective
      rw [h,Y.linear,X.linear,h,h]
      grind
    rw [e]
  · intro x z i
    have eq := h x
    rw [show f x = (fun _ => 0) by exact funext z, Y.zero] at eq
    have hx : x = (fun _ => 0) := by
      apply X.injective
      rw [X.zero]
      grind
    rw [hx]

/-- A possible duality obstruction on an integral genus-two pencil curve.
The two dimensions are the large-twist Hilbert polynomials of I_Z(r)
and ω_C. Restriction and Serre duality are external to this calculation. -/
def Obstruction (K F : Type) [Lean.Grind.Field K] [Lean.Grind.Field F]
    (size r : Nat) : Prop :=
  ∃ (c : K → F) (t m n : Nat) (X : Sections K F c m) (Y : Sections K F c n) (g : F),
    m + size + 1 = t + r ∧ n = t+1 ∧ g ≠ 0 ∧
    ∀ x, ∃ y, Y.value y = g*X.value x

theorem pencilBound {size r : Nat} (o : Obstruction K F size r) : r ≤ size+2 := by
  obtain ⟨_,_,_,_,X,Y,_,d1,d2,nz,maps⟩ := o
  have := multiplication X Y nz maps
  omega
end Pencil

section FiniteAlgebra
variable {A K : Type} [Lean.Grind.CommRing A] [Lean.Grind.Field K]

/-- Ideal of a closed subscheme in the coordinate algebra of a finite scheme. -/
structure Ideal (A : Type) [Lean.Grind.CommRing A] where
  mem : A → Prop
  zero : mem 0
  sub : ∀ a b, mem a → mem b → mem (a-b)
  mul : ∀ a b, mem a → mem (a*b)

def cut (I : Ideal A) (u : A) : Ideal A where
  mem a := ∃ b, I.mem (a-u*b)
  zero := ⟨0,by rw [show (0:A)-u*0=0 by grind]; exact I.zero⟩
  sub := by
    rintro a b ⟨x,hx⟩ ⟨y,hy⟩
    exact ⟨x-y, by rw [show a-b-u*(x-y) = (a-u*x)-(b-u*y) by grind]
                   exact I.sub _ _ hx hy⟩
  mul := by
    rintro a b ⟨x,hx⟩
    exact ⟨x*b, by rw [show a*b-u*(x*b) = (a-u*x)*b by grind]; exact I.mul _ _ hx⟩

def colon (I : Ideal A) (u : A) : Ideal A where
  mem a := I.mem (u*a)
  zero := by rw [show u*0 = 0 by grind]; exact I.zero
  sub := by
    intro a b ha hb
    rw [show u*(a-b) = u*a-u*b by grind]
    exact I.sub _ _ ha hb
  mul := by
    intro a b ha
    rw [show u*(a*b) = u*a*b by grind]
    exact I.mul _ _ ha

/-- Exactness at the middle term of the standard residual sequence. -/
theorem residualExact (I : Ideal A) (u a b : A) :
    (I.mem (u*a-u*b) ↔ (colon I u).mem (a-b)) ∧
    ((cut I u).mem a ↔ ∃ v, I.mem (a-u*v)) := by
  constructor
  · change _ ↔ I.mem (u*(a-b))
    rw [show u*(a-b) = u*a-u*b by grind]
  · exact Iff.rfl

/-- Linear coordinates restricted to the finite algebra. -/
structure Coordinates (K A : Type) [Lean.Grind.Field K] [Lean.Grind.CommRing A] where
  c : K → A
  x : A
  y : A
  z : A

def Coordinate (X : Coordinates K A) (u : A) : Prop :=
  u = X.x ∨ u = X.y ∨ u = X.z

def Linear (X : Coordinates K A) (u : A) : Prop :=
  ∃ v w : A, Coordinate X v ∧ Coordinate X w ∧ ∃ a, u = v-X.c a*w

def OnPencil (X : Coordinates K A) (I : Ideal A) : Prop :=
  ∃ a b : K,
    (I.mem (X.y-X.c a*X.x) ∧ I.mem (X.z-X.c b*X.x)) ∨
    (I.mem (X.x-X.c a*X.y) ∧ I.mem (X.z-X.c b*X.y)) ∨
    (I.mem (X.x-X.c a*X.z) ∧ I.mem (X.y-X.c b*X.z))

structure Point (X : Coordinates K A) (I : Ideal A) where
  res : A → K
  one : res 1 = 1
  sub : ∀ x y, res (x-y) = res x - res y
  mul : ∀ x y, res (x*y) = res x * res y
  constants : ∀ a, res (X.c a) = a
  vanishes : ∀ x, I.mem x → res x = 0

/-- If every linear form through p vanishes on Z, two independent
linear equations vanish on Z. This includes the base point. -/
theorem throughPoint {X : Coordinates K A} {I : Ideal A} (p : Point X I)
    (all : ∀ u, Linear X u → p.res u = 0 → I.mem u) : OnPencil X I := by
  have step (v w : A) (hv : Coordinate X v) (hw : Coordinate X w)
      (h : p.res w ≠ 0 ∨ p.res v = 0) :
      I.mem (v-X.c (p.res v/p.res w)*w) := by
    apply all _ ⟨v,w,hv,hw,_,rfl⟩
    rw [p.sub,p.mul,p.constants]
    grind
  have x : Coordinate X X.x := .inl rfl
  have y : Coordinate X X.y := .inr (.inl rfl)
  have z : Coordinate X X.z := .inr (.inr rfl)
  by_cases a : p.res X.x = 0
  · by_cases b : p.res X.y = 0
    · exact ⟨_,_,.inr (.inr ⟨step _ _ x z (.inr a),step _ _ y z (.inr b)⟩)⟩
    · exact ⟨_,_,.inr (.inl ⟨step _ _ x y (.inl b),step _ _ z y (.inl b)⟩)⟩
  · exact ⟨_,_,.inl ⟨step _ _ y x (.inl a),step _ _ z x (.inl a)⟩⟩


/-- Only strict decrease under passage to a proper quotient is used.
The length may be supplied by any composition length on the finite algebra. -/
structure Length (A : Type) [Lean.Grind.CommRing A] where
  len : Ideal A → Nat
  strict : ∀ I J, (∀ x, I.mem x → J.mem x) →
    (∃ x, J.mem x ∧ ¬I.mem x) → len J < len I

def zeroIdeal (A : Type) [Lean.Grind.CommRing A] : Ideal A where
  mem a := a = 0
  zero := rfl
  sub := by intro a b ha hb; grind
  mul := by intro a b ha; grind

theorem ambientBound (l : Length A) (I : Ideal A) : l.len I ≤ l.len (zeroIdeal A) := by
  by_cases h : ∃ x, I.mem x ∧ x ≠ 0
  · exact Nat.le_of_lt (l.strict _ _ (by intro x hx; change x=0 at hx; rw [hx]; exact I.zero) h)
  · have eq : (zeroIdeal A).mem = I.mem := by
      funext x
      apply propext
      change x = 0 ↔ I.mem x
      exact ⟨fun hx => hx ▸ I.zero,fun hx => Classical.byContradiction (fun hn => h ⟨x,hx,hn⟩)⟩
    have : zeroIdeal A = I := by
      cases I with
      | mk mem z sub mul =>
        change (zeroIdeal A).mem = mem at eq
        subst mem
        rfl
    rw [this]
    exact Nat.le_refl _

theorem cutDrops (l : Length A) {I : Ideal A} {u : A} (nz : ¬I.mem u) :
    l.len (cut I u) < l.len I := by
  apply l.strict
  · intro x hx
    exact ⟨0, by rw [show x-u*0 = x by grind]; exact hx⟩
  · exact ⟨u,⟨1,by rw [show u-u*1 = 0 by grind]; exact I.zero⟩,nz⟩

/-- An element through a support point cannot act injectively on A/I.
Otherwise the images of all its powers form a strictly decreasing chain,
contradicting the finite length of the ambient algebra. -/
theorem colonDrops (l : Length A) {X : Coordinates K A} {I : Ideal A} {u : A}
    (p : Point X I) (zero : p.res u = 0) : l.len (colon I u) < l.len I := by
  apply l.strict
  · intro x hx
    change I.mem (u*x)
    rw [show u*x=x*u by grind]
    exact I.mul _ u hx
  apply Classical.byContradiction
  intro no
  have cancel (x) (h : I.mem (u*x)) : I.mem x :=
    Classical.byContradiction (fun n => no ⟨x,h,n⟩)
  have powers (n : Nat) (x) (h : I.mem (u^n*x)) : I.mem x := by
    induction n with
    | zero => rw [show u^0*x = x by grind] at h; exact h
    | succ n ih =>
      apply ih
      apply cancel
      rw [show u*(u^n*x) = u^(n+1)*x by grind]
      exact h
  have step (n : Nat) : l.len (cut I (u^n)) < l.len (cut I (u^(n+1))) := by
    apply l.strict
    · rintro x ⟨a,ha⟩
      exact ⟨u*a,by rw [show x-u^n*(u*a)=x-u^(n+1)*a by grind]; exact ha⟩
    · refine ⟨u^n,⟨1,by rw [show u^n-u^n*1 = 0 by grind]; exact I.zero⟩,?_⟩
      rintro ⟨b,hb⟩
      have h : I.mem (u^n*(1-u*b)) := by
        rw [show u^n*(1-u*b)=u^n-u^(n+1)*b by grind]
        exact hb
      have hs := p.vanishes _ (powers n _ h)
      rw [p.sub,p.one,p.mul,zero] at hs
      grind
  have unbounded (n : Nat) : n ≤ l.len (cut I (u^n)) := by
    induction n with
    | zero => omega
    | succ n ih => exact Nat.lt_of_le_of_lt ih (step n)
  have := Nat.le_trans (unbounded (l.len (zeroIdeal A)+1)) (ambientBound l _)
  omega


def Onto (E : Nat → A → Prop) (I : Ideal A) (r : Nat) : Prop :=
  ∀ a, ∃ b, E r b ∧ I.mem (a-b)

/-- Lift a section first on the hyperplane cut, then correct its error
using one degree less on the residual subscheme. -/
theorem glue {E : Nat → A → Prop} {I : Ideal A} {u : A} {r : Nat}
    (plus : ∀ a b, E (r+1) a → E r b → E (r+1) (a+u*b))
    (left : Onto E (cut I u) (r+1)) (right : Onto E (colon I u) r) :
    Onto E I (r+1) := by
  intro a
  obtain ⟨b,hb,v,hv⟩ := left a
  obtain ⟨c,hc,h⟩ := right v
  change I.mem (u*(v-c)) at h
  refine ⟨b+u*c, plus b c hb hc, ?_⟩
  have n := I.sub 0 _ I.zero h
  rw [show a-(b+u*c) = (a-b-u*v) - (0-u*(v-c)) by grind]
  exact I.sub _ _ hv n

/-- Data for evaluation on X restricted to the finite scheme. For a
pencil subscheme the only obstruction input required is a nonzero
duality map after restriction, expressed on large-twist sections. -/
structure System (K A F : Type) [Lean.Grind.Field K] [Lean.Grind.CommRing A]
    [Lean.Grind.Field F] where
  X : Coordinates K A
  length : Length A
  E : Nat → A → Prop
  zero : ∀ r, E r 0
  plus : ∀ u, Linear X u → ∀ r a b, E (r+1) a → E r b → E (r+1) (a+u*b)
  point : ∀ I : Ideal A, ¬I.mem 1 → Nonempty (Point X I)
  serre : ∀ (I : Ideal A) (r : Nat), 3 ≤ r → OnPencil X I →
    ¬Onto E I r → Obstruction K F (length.len I) r

variable {F : Type} [Lean.Grind.Field F]

/-- Strong induction on colength. There is no induction-bound input for
a residual subscheme and no need for a classification at the endpoint. -/
theorem separation (D : System K A F) (I : Ideal A) (r : Nat)
    (size : D.length.len I + 3 ≤ r) : Onto D.E I r := by
  suffices aux : ∀ n (J : Ideal A) (k : Nat), D.length.len J = n →
      n+3 ≤ k → Onto D.E J k from aux _ I r rfl size
  intro n
  induction n using Nat.strongRecOn with
  | ind n ih =>
    intro J k len bound
    by_cases unit : J.mem 1
    · intro a
      exact ⟨0,D.zero k, by rw [show a-0 = 1*a by grind]; exact J.mul _ _ unit⟩
    obtain ⟨p⟩ := D.point J unit
    by_cases existsCut : ∃ u, Linear D.X u ∧ p.res u = 0 ∧ ¬J.mem u
    · obtain ⟨u,lin,van,ne⟩ := existsCut
      have a := cutDrops D.length ne
      have b := colonDrops D.length p van
      cases k with
      | zero => omega
      | succ k =>
        exact glue (D.plus u lin k)
          (ih _ (by rw [←len]; exact a) (cut J u) (k+1) rfl (by omega))
          (ih _ (by rw [←len]; exact b) (colon J u) k rfl (by omega))
    · have pen := throughPoint p (fun u lin van =>
        Classical.byContradiction (fun ne => existsCut ⟨u,lin,van,ne⟩))
      apply Classical.byContradiction
      intro h
      have := pencilBound (D.serre J k (by omega) pen h)
      omega

theorem evaluation (D : System K A F) (r : Nat) (size : D.length.len (zeroIdeal A) + 3 ≤ r) :
    ∀ a, D.E r a := by
  intro a
  obtain ⟨b,e,z⟩ := separation D (zeroIdeal A) r size a
  change a-b=0 at z
  rw [show a=b by grind]
  exact e

end FiniteAlgebra

end MSW.Separation
