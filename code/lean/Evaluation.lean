import Std

/-!
# Evaluation and incidence in Theorem 8.1

All scalar calculations work over commutative rings. The unit-sum property
of a local ring is only used to *find* a pivot. Once the pivot has been
chosen, the chart is given by explicit linear operations. This applies at
nonreduced points as well as over a residue field.
-/
namespace MSW.Evaluation

abbrev Vec (R : Type) (n : Nat) := Fin n → R

variable {R : Type} [Lean.Grind.CommRing R] {m n j : Nat}

def invble (a : R) := ∃ u : R, u*a = 1
def Local (R : Type) [Lean.Grind.CommRing R] : Prop :=
  (0:R) ≠ 1 ∧ ∀ a b : R, invble (a+b) → invble a ∨ invble b

def vec (a : R) (x : Vec R n) : Vec R (n+1) := Fin.cases a x
def tail (x : Vec R (n+1)) : Vec R n := fun i => x i.succ
def add (x y : Vec R n) : Vec R n := fun i => x i + y i
def sc (b : R) (x : Vec R n) : Vec R n := fun i => b * x i
def nilv (R : Type) [Lean.Grind.CommRing R] (n : Nat) : Vec R n := fun _ => 0
def e (i : Fin n) : Vec R n := fun k => if k = i then 1 else 0

def Linear (F : Vec R m → Vec R j) : Prop :=
  (∀ x y, F (add x y) = add (F x) (F y)) ∧ (∀ a x, F (sc a x) = sc a (F x))

def Row (f : Vec R m → R) : Prop :=
  (∀ x y, f (add x y) = f x + f y) ∧ (∀ a x, f (sc a x) = a * f x)

def Onto (F : Vec R m → Vec R j) := ∀ y, ∃ x, F x = y

section
omit [Lean.Grind.CommRing R]
@[simp] theorem head_vec (a : R) (x : Vec R n) : vec a x 0 = a := rfl
@[simp] theorem vec_succ (a : R) (x : Vec R n) (i : Fin n) :
    vec a x i.succ = x i := by simp [vec]
@[simp] theorem tail_vec (a : R) (x : Vec R n) : tail (vec a x) = x := by
  funext i
  simp [tail]

theorem ext {x y : Vec R (n+1)} (h : x 0 = y 0) (t : tail x = tail y) : x = y := by
  funext i
  cases i using Fin.cases with
  | zero => exact h
  | succ i => exact congrFun t i

end

theorem rowZero {f : Vec R m → R} (h : Row f) : f (nilv R m) = 0 := by
  have eq : sc 0 (nilv R m) = nilv R m := by funext i; simp only [sc, nilv]; grind
  rw [← eq, h.2]
  grind

theorem put : Linear (vec (0:R) (n:=n)) := by
  constructor
  · intro x y
    apply ext
    · simp only [add, head_vec]; grind
    · funext i
      simp [add,tail]
  · intro a x
    apply ext
    · simp only [sc, head_vec]; grind
    · funext i
      simp [sc,tail]

theorem rowSplit {f : Vec R (n+1) → R} (h : Row f) (x : Vec R (n+1)) :
    f x = x 0 * f (e 0) + f (vec 0 (tail x)) := by
  have hx : x = add (sc (x 0) (e 0)) (vec 0 (tail x)) := by
    apply ext
    · simp [add, sc, e]; grind
    · funext i
      simp [tail, add, sc, e, Fin.succ_ne_zero i]; grind
  exact (congrArg f hx).trans (by rw [h.1, h.2])

theorem unitPivot (loc : Local R) {f : Vec R n → R} (h : Row f) (x : Vec R n)
    (u : invble (f x)) : ∃ i, invble (f (e i)) := by
  induction n with
  | zero =>
    have xe : x = nilv R 0 := by funext i; exact Fin.elim0 i
    rw [xe,rowZero h] at u
    obtain ⟨a,ha⟩ := u
    have nz := loc.1
    grind
  | succ n ih =>
    rw [rowSplit h] at u
    rcases loc.2 _ _ u with u | u
    · obtain ⟨a,ha⟩ := u
      exact ⟨0,a*x 0,by grind⟩
    · let g : Vec R n → R := fun y => f (vec 0 y)
      have hg : Row g := by
        constructor
        · intro a b; unfold g; rw [put.1,h.1]
        · intro a b; unfold g; rw [put.2,h.2]
      obtain ⟨i,hi⟩ := ih hg (tail x) u
      have eq : e i.succ = vec (0:R) (e i) := by
        apply ext
        · simp [e, Ne.symm (Fin.succ_ne_zero i)]
        · funext j
          simp [tail,e]
      exact ⟨i.succ, by rw [eq]; exact hi⟩

theorem unitCoordinate (loc : Local R) {f : Vec R n → R} (h : Row f) (x : Vec R n)
    (u : invble (f x)) : ∃ i, invble (x i) := by
  induction n with
  | zero =>
    have xe : x = nilv R 0 := by funext i; exact Fin.elim0 i
    rw [xe,rowZero h] at u
    obtain ⟨a,ha⟩ := u
    have nz := loc.1
    grind
  | succ n ih =>
    rw [rowSplit h] at u
    rcases loc.2 _ _ u with u | u
    · obtain ⟨a,ha⟩ := u
      exact ⟨0,a*f (e 0),by grind⟩
    · let g : Vec R n → R := fun y => f (vec 0 y)
      have hg : Row g := by
        constructor
        · intro a b; unfold g; rw [put.1,h.1]
        · intro a b; unfold g; rw [put.2,h.2]
      obtain ⟨i,hi⟩ := ih hg (tail x) u
      exact ⟨i.succ,hi⟩

def swap (i : Fin (n+1)) (j : Fin (n+1)) :=
  if j = 0 then i else if j = i then (0:Fin (n+1)) else j

def perm (i : Fin (n+1)) (v : Vec R (n+1)) : Vec R (n+1) := fun j => v (swap i j)

omit [Lean.Grind.CommRing R] in
theorem invPerm (i : Fin (n+1)) (v : Vec R (n+1)) : perm i (perm i v) = v := by
  funext j
  have e : swap i (swap i j) = j := by unfold swap; split <;> split <;> grind
  simp [perm,e]

theorem permHead (i : Fin (n+1)) : perm i (e 0) = (e i : Vec R (n+1)) := by
  funext j
  unfold perm e swap
  split <;> split <;> grind

/-- A split linear embedding of n free coordinates onto a prescribed kernel. -/
structure Chart (n : Nat) (P : Vec R m → Prop) where
  param : Vec R n → Vec R m
  read : Vec R m → Vec R n
  linear : Linear param
  projection : Linear read
  image : ∀ t, P (param t)
  left : ∀ t, read (param t) = t
  right : ∀ v, P v → param (read v) = v

def graph {f : Vec R (n+1) → R} (h : Row f) (b : R) (hb : b*f (e 0) = 1) :
    Chart n (fun x => f x = 0) where
  param y := vec (-b * f (vec 0 y)) y
  read := tail
  linear := by
    constructor
    · intro x y
      apply ext
      · change -b*f (vec 0 (add x y)) = -b*f (vec 0 x) + -b*f (vec 0 y)
        rw [put.1,h.1]; grind
      · funext i; simp [tail,add]
    · intro a y
      apply ext
      · change -b * f (vec 0 (sc a y)) = a * (-b * f (vec 0 y))
        rw [put.2,h.2]; grind
      · funext i; simp [tail,sc]
  projection := ⟨fun _ _ => rfl,fun _ _ => rfl⟩
  image y := by
    rw [rowSplit h]
    simp only [head_vec,tail_vec]
    grind
  left _ := tail_vec _ _
  right v hv := by
    apply ext
    · have := rowSplit h v
      rw [head_vec]
      have hb' : b*f v = 0 := by rw [hv]; grind
      rw [this] at hb'
      grind
    · exact tail_vec _ _

/-- Pivoting in the first row works over any commutative ring where
the chosen minor is a unit. -/
def pivot {f : Vec R (n+1) → R} (h : Row f) (i : Fin (n+1)) (b : R)
    (hb : b*f (e i) = 1) : Chart n (fun x => f x = 0) := by
  let g := fun v => f (perm i v)
  have hg : Row g := ⟨fun v w => h.1 (perm i v) (perm i w), fun a v => h.2 a (perm i v)⟩
  have bg : b*g (e 0) = 1 := by unfold g; rw [permHead]; exact hb
  let c := graph hg b bg
  exact {
    param := fun v => perm i (c.param v)
    read := fun v => c.read (perm i v)
    linear := ⟨fun v w => congrArg (perm i) (c.linear.1 v w),
      fun a v => congrArg (perm i) (c.linear.2 a v)⟩
    projection := ⟨fun v w => c.projection.1 (perm i v) (perm i w),
      fun a v => c.projection.2 a (perm i v)⟩
    image := c.image
    left := fun v => by rw [invPerm,c.left]
    right := fun v hv => by
      have e : g (perm i v) = 0 := by unfold g; rw [invPerm]; exact hv
      rw [c.right _ e,invPerm]
  }

/-- Eliminate one scalar equation and then work in its free coordinates. -/
def refineChart {P : Vec R m → Prop} (c : Chart n P) (Q : Vec R m → Prop)
    (d : Chart j (fun x => Q (c.param x))) :
    Chart j (fun x => P x ∧ Q x) where
  param t := c.param (d.param t)
  read t := d.read (c.read t)
  linear := by
    constructor
    · intro v w; dsimp only; rw [d.linear.1,c.linear.1]
    · intro a w; dsimp only; rw [d.linear.2,c.linear.2]
  projection := by
    constructor
    · intro v w; dsimp only; rw [c.projection.1,d.projection.1]
    · intro a w; dsimp only; rw [c.projection.2,d.projection.2]
  left t := by rw [c.left,d.left]
  right t ht := by
    have hq : Q (c.param (c.read t)) := by rw [c.right t ht.1]; exact ht.2
    rw [d.right _ hq, c.right t ht.1]
  image t := ⟨c.image _, d.image t⟩

theorem freeKernel (loc : Local R) {E : Vec R (n+j) → Vec R j}
    (h : Linear E) (full : Onto E) :
    Nonempty (Chart n (fun x => E x = nilv R j)) := by
  induction j with
  | zero =>
    exact ⟨⟨id,id,⟨fun _ _ => rfl,fun _ _ => rfl⟩,⟨fun _ _ => rfl,fun _ _ => rfl⟩,
      fun _ => funext (fun i => Fin.elim0 i), fun _ => rfl, fun _ _ => rfl⟩⟩
  | succ j ih =>
    let f : Vec R (n+j+1) → R := fun x => E x 0
    have hf : Row f :=
      ⟨fun x y => congrFun (h.1 x y) 0, fun a x => congrFun (h.2 a x) 0⟩
    obtain ⟨x,hx⟩ := full (vec 1 (nilv R j))
    have one : f x = 1 := congrFun hx 0
    obtain ⟨i,b,hb⟩ := unitPivot loc hf x ⟨1,by rw [one]; grind⟩
    let c := pivot hf i b hb
    let G : Vec R (n+j) → Vec R j := fun t => tail (E (c.param t))
    have gl : Linear G := by
      constructor
      · intro v w; unfold G; rw [c.linear.1,h.1]; rfl
      · intro a v; unfold G; rw [c.linear.2,h.2]; rfl
    have gf : Onto G := by
      intro v
      obtain ⟨w,hw⟩ := full (vec 0 v)
      have zero : f w = 0 := congrFun hw 0
      exact ⟨c.read w, by unfold G; rw [c.right w zero,hw,tail_vec]⟩
    obtain ⟨d⟩ := ih gl gf
    let D := refineChart c (fun v => tail (E v) = nilv R j) d
    have eq : (fun x => E x = nilv R (j+1)) = (fun x => f x = 0 ∧ tail (E x) = nilv R j) := by
      funext x
      apply propext
      exact ⟨fun e => ⟨congrFun e 0,congrArg tail e⟩,fun e => ext e.1 e.2⟩
    rw [eq]
    exact ⟨D⟩

/-- A change of splitting is linear and has a linear inverse on free coordinates. -/
theorem transition {P : Vec R m → Prop} (c d : Chart n P) :
    Linear (fun y => d.read (c.param y)) ∧
    ∀ y, c.read (d.param (d.read (c.param y))) = y := by
  refine ⟨⟨?_,?_⟩,?_⟩
  · intro v w; dsimp only; rw [c.linear.1,d.projection.1]
  · intro a w; dsimp only; rw [c.linear.2,d.projection.2]
  · intro y; rw [d.right _ (c.image y), c.left]

/- Lifting over a small extension. -/
section Lift
variable {S : Type} [Lean.Grind.CommRing S]

def reduce (ρ : R → S) (x : Vec R n) : Vec S n := fun i => ρ (x i)

theorem combine {E : Vec R m → Vec R j} (h : Linear E)
    (ρ : R → S) (full : ∀ y, ∃ x, reduce ρ (E x) = y)
    (one : ρ 1 = 1) (square : ∀ a b, ρ a = 0 → ρ b = 0 → a*b = 0)
    (zero : ρ 0 = 0) (plus : ∀ a b, ρ (a+b) = ρ a + ρ b)
    (mult : ∀ a b, ρ (a*b) = ρ a * ρ b)
    (neg : ∀ a, ρ (-a) = -ρ a)
    (pres : ∀ x, reduce ρ x = nilv S m → reduce ρ (E x) = nilv S j)
    (y : Vec R j) (hy : reduce ρ y = nilv S j) :
    ∃ x, E x = y ∧ reduce ρ x = nilv S m := by
  induction j generalizing m with
  | zero =>
    exact ⟨nilv R m, funext (fun i => Fin.elim0 i), funext (fun _ => zero)⟩
  | succ j ih =>
    obtain ⟨v,hv⟩ := full (vec 1 (nilv S j))
    let G : Vec R m → Vec R j := fun x => tail (E x)
    have hg : Linear G := ⟨fun x z => congrArg tail (h.1 x z),
      fun a x => congrArg tail (h.2 a x)⟩
    have gf : ∀ t, ∃ x, reduce ρ (G x) = t := by
      intro t
      obtain ⟨x,hx⟩ := full (vec 0 t)
      exact ⟨x,(congrArg tail hx).trans (tail_vec _ _)⟩
    obtain ⟨w,hw,red⟩ := ih hg gf (fun x hx => congrArg tail (pres x hx)) (tail y) (congrArg tail hy)
    let a := y 0 + -(E w 0)
    have ay : ρ (y 0) = 0 := congrFun hy 0
    have aw : ρ (E w 0) = 0 := congrFun (pres w red) 0
    have ha : ρ a = 0 := by unfold a; rw [plus,neg,ay,aw]; grind
    refine ⟨add w (sc a v),?_,?_⟩
    · have ah : a * E v 0 = a := by
        have e : ρ (E v 0) = 1 := congrFun hv 0
        have p := square a (E v 0 + -(1:R)) ha (by rw [plus,neg,one,e]; grind)
        grind
      rw [h.1,h.2]
      apply ext
      · simp only [add,sc,ah]; unfold a; grind
      · funext i
        have e : E w i.succ = y i.succ := congrFun hw i
        have z : ρ (E v i.succ) = 0 := (congrFun hv i.succ).trans (vec_succ _ _ _)
        simp only [tail, add, sc,square _ _ ha z,e]
        grind
    · funext i
      have e : ρ (w i) = 0 := congrFun red i
      simp only [reduce,add,sc,plus,mult,ha,e,nilv]
      grind

/-- Every support in the kernel lifts across a square-zero extension
whenever evaluation is surjective on the special fibre. -/
theorem lift {E : Vec R m → Vec R j} {F : Vec S m → Vec S j} (h : Linear E)
    (f : Linear F) (full : Onto F) (ρ : R → S) (onto : ∀ t, ∃ a, ρ a = t)
    (one : ρ 1 = 1) (square : ∀ a b, ρ a = 0 → ρ b = 0 → a*b = 0)
    (zero : ρ 0 = 0) (plus : ∀ a b, ρ (a+b) = ρ a + ρ b)
    (mult : ∀ a b, ρ (a*b) = ρ a * ρ b) (neg : ∀ a, ρ (-a) = -ρ a)
    (compat : ∀ x, reduce ρ (E x) = F (reduce ρ x))
    (y : Vec S m) (hy : F y = nilv S j) :
    ∃ x, E x = nilv R j ∧ reduce ρ x = y := by
  have lv (z : Vec S m) : ∃ x, reduce ρ x = z := by
    exact ⟨fun i => Classical.choose (onto (z i)), funext fun i => Classical.choose_spec (onto (z i))⟩
  have fg (t : Vec S j) : ∃ x, reduce ρ (E x) = t := by
    obtain ⟨u,hu⟩ := full t
    obtain ⟨v,hv⟩ := lv u
    exact ⟨v,by rw [compat,hv,hu]⟩
  have pres (x) (e : reduce ρ x = nilv S m) : reduce ρ (E x) = nilv S j := by
    rw [compat,e]
    have z : sc 0 (nilv S m) = nilv S m := by funext i; simp only [sc,nilv]; grind
    rw [← z,f.2]
    funext i; simp only [sc,nilv]; grind
  obtain ⟨x,hx⟩ := lv y
  have ex : reduce ρ (E x) = nilv S j := by rw [compat,hx,hy]
  obtain ⟨w,hw,h0⟩ := combine h ρ fg one square zero plus mult neg pres _ ex
  refine ⟨add x (sc (-1) w),?_,?_⟩
  · rw [h.1,h.2,hw]
    funext i; simp only [add,sc,nilv]; grind
  · funext i
    have a : ρ (x i) = y i := congrFun hx i
    have b : ρ (w i) = 0 := congrFun h0 i
    simp only [reduce,add,sc,plus,mult,a,b]
    grind
end Lift

/-- Representatives of projective lines, stratified by first nonzero coordinate. -/
def Normal : (n : Nat) → Vec R n → Prop
  | 0, _ => False
  | n+1, x => x 0 = 1 ∨ (x 0 = 0 ∧ Normal n (tail x))

theorem normalNonzero (loc : Local R) {x : Vec R n} (hx : Normal n x) :
    x ≠ nilv R n := by
  intro e
  subst x
  induction n with
  | zero => exact hx
  | succ n ih =>
    rw [Normal] at hx
    exact hx.elim loc.1 fun k => ih k.2

theorem normalize (field : ∀ x : R, x ≠ 0 → invble x)
    (x : Vec R n) (nx : x ≠ nilv R n) : ∃ b, invble b ∧ Normal n (sc b x) := by
  induction n with
  | zero => exact (nx (funext fun i => Fin.elim0 i)).elim
  | succ n ih =>
    by_cases e : x 0 = 0
    · obtain ⟨b,ub,hb⟩ := ih (tail x) (fun h => nx (ext e h))
      refine ⟨b,ub,?_⟩
      rw [Normal]
      exact .inr ⟨by simp only [sc,e]; grind,hb⟩
    · obtain ⟨b,hb⟩ := field (x 0) e
      exact ⟨b,⟨x 0,by grind⟩,by rw [Normal]; exact .inl hb⟩

theorem normalUnique (loc : Local R) {x y : Vec R n} {a : R}
    (hx : Normal n x) (hy : Normal n y) (h : sc a x = y) : a = 1 := by
  induction n with
  | zero => exact False.elim hx
  | succ n ih =>
    have nz := loc.1
    have a0 : a*x 0 = y 0 := congrFun h 0
    rw [Normal] at hx hy
    rcases hx with hx | ⟨hx,tx⟩ <;> rcases hy with hy | ⟨hy,ty⟩
    · grind
    · have az : a = 0 := by grind
      have yn := normalNonzero loc (x:=tail y) ty
      exact (yn (by rw [← h,az]; funext i; simp only [tail,sc,nilv]; grind)).elim
    · grind
    · exact ih tx ty (congrArg tail h)

variable {P : Vec R m → Prop}

def Rep (c : Chart n P) (x : Vec R m) : Prop := P x ∧ Normal n (c.read x)

theorem representative (c : Chart n P) (field : ∀ x : R, x ≠ 0 → invble x)
    {x : Vec R m} (hx : P x) (nx : x ≠ nilv R m) :
    ∃ a, invble a ∧ Rep c (sc a x) := by
  have nonzero : c.read x ≠ nilv R n := by
    intro e
    have eq : sc 0 (c.read x) = c.read x := by
      rw [e]
      funext i; simp only [sc,nilv]; grind
    have h := c.linear.2 0 (c.read x)
    rw [eq,c.right x hx] at h
    apply nx
    calc
      x = sc 0 x := h
      _ = nilv R m := by funext i; simp only [sc,nilv]; grind
  obtain ⟨a,u,h⟩ := normalize field (c.read x) nonzero
  have im := c.image (sc a (c.read x))
  rw [c.linear.2, c.right x hx] at im
  exact ⟨a,u,im, by rw [c.projection.2]; exact h⟩

theorem representativeUnique (loc : Local R) (c : Chart n P)
    {x y : Vec R m} {a : R} (hx : Rep c x) (hy : Rep c y) (eq : sc a x = y) :
    a = 1 ∧ x = y := by
  have one : a = 1 := normalUnique loc hx.2 hy.2 (by rw [← c.projection.2,eq])
  rw [one] at eq
  exact ⟨one, by rw [← eq]; funext i; simp only [sc]; grind⟩

/-- A class of constructible sets sufficient for this calculation. -/
inductive Cells (R : Type) [Lean.Grind.CommRing R] : ∀ n, (Vec R n → Prop) → Prop
  | empty (n) : Cells R n (fun _ => False)
  | affine (n) : Cells R n (fun _ => True)
  | slice {n} (a : R) {A : Vec R n → Prop} (u : Cells R n A) :
      Cells R (n+1) (fun x => x 0 = a ∧ A (tail x))
  | union {n} {A B : Vec R n → Prop} (u : Cells R n A) (v : Cells R n B) :
      Cells R n (fun x => A x ∨ B x)
  | image {n l} (F : Vec R n → Vec R l) (G : Vec R l → Vec R n)
      (u : Linear F) (v : Linear G) (w : ∀ x, G (F x) = x)
      {A : Vec R n → Prop} (s : Cells R n A) : Cells R l (fun y => ∃ x, A x ∧ F x = y)

theorem normalCells (R : Type) [Lean.Grind.CommRing R] (n : Nat) :
    Cells R n (Normal n) := by
  induction n with
  | zero => exact .empty 0
  | succ n ih =>
    have eq : Normal (R:=R) (n+1) = fun x =>
        (x 0 = 1 ∧ True) ∨ (x 0 = 0 ∧ Normal n (tail x)) := by
      funext x; simp [Normal]
    rw [eq]
    exact .union (.slice 1 (.affine n)) (.slice 0 ih)

/-- The Euler valuation laws apply only to the constructible sets above.
Invariance is required for split linear embeddings. -/
structure Euler (R : Type) [Lean.Grind.CommRing R] where
  χ : ∀ k, (Vec R k → Prop) → Int
  empty : ∀ k, χ k (fun _ => False) = 0
  affine : ∀ k, χ k (fun _ => True) = 1
  disjoint : ∀ {k} (A B : Vec R k → Prop), Cells R k A → Cells R k B → (∀ x, A x → B x → False) →
    χ k (fun x => A x ∨ B x) = χ k A + χ k B
  slice : ∀ {k} a (A : Vec R k → Prop), Cells R k A →
    χ (k+1) (fun x => x 0 = a ∧ A (tail x)) = χ k A
  embedding : ∀ {k l} (F : Vec R k → Vec R l) (G : Vec R l → Vec R k),
    Linear F → Linear G → (∀ x, G (F x) = x) → ∀ A : Vec R k → Prop, Cells R k A →
    χ l (fun y => ∃ x, A x ∧ F x = y) = χ k A

theorem projectiveEuler (loc : Local R) (eul : Euler R) (n : Nat) :
    eul.χ n (Normal n) = n := by
  induction n with
  | zero => exact eul.empty 0
  | succ n ih =>
    have eq : Normal (R:=R) (n+1) = fun x =>
        (x 0 = 1 ∧ True) ∨ (x 0 = 0 ∧ Normal n (tail x)) := by
      funext x; simp [Normal]
    rw [eq]
    have ds : ∀ x : Vec R (n+1), (x 0 = 1 ∧ True) →
        (x 0 = 0 ∧ Normal n (tail x)) → False :=
      fun _ a b => loc.1 (b.1.symm.trans a.1)
    rw [eul.disjoint (fun x => x 0 = 1 ∧ True)
        (fun x => x 0 = 0 ∧ Normal n (tail x)) (.slice 1 (.affine n)) (.slice 0 (normalCells R n)) ds]
    have a := eul.slice (k:=n) 1 (fun _ => True) (.affine n)
    change eul.χ (n+1) (fun x => x 0 = 1 ∧ True) = _ at a
    rw [a,eul.affine,eul.slice 0 _ (normalCells R n),ih]
    omega

theorem fibreEuler (loc : Local R) (eul : Euler R) (c : Chart n P) :
    eul.χ m (Rep c) = n := by
  have eq : Rep c = fun y => ∃ x, Normal n x ∧ c.param x = y := by
    funext y
    apply propext
    constructor
    · intro h
      exact ⟨c.read y,h.2,c.right y h.1⟩
    · rintro ⟨x,h,rfl⟩
      exact ⟨c.image x,by rw [c.left]; exact h⟩
  rw [eq,eul.embedding _ c.read c.linear c.projection c.left _ (normalCells R n)]
  exact projectiveEuler loc eul n

/-- On the locus where one coordinate is invertible, set it equal to one.
The other n coordinates give an affine n-space, functorially on rings. -/
def paramPatch (c : Chart (n+1) P) (i : Fin (n+1)) (v : Vec R n) :=
  c.param (perm i (vec 1 v))

def readPatch (c : Chart (n+1) P) (i : Fin (n+1)) (x : Vec R m) :=
  tail (perm i (c.read x))

theorem patch (c : Chart (n+1) P) (i : Fin (n+1)) :
    (∀ v, P (paramPatch c i v) ∧ c.read (paramPatch c i v) i = 1 ∧
      readPatch c i (paramPatch c i v) = v) ∧
    (∀ x, P x → c.read x i = 1 → paramPatch c i (readPatch c i x) = x) := by
  have hi : swap i i = 0 := by unfold swap; split <;> grind
  constructor
  · intro v
    refine ⟨c.image _,?_,?_⟩
    · unfold paramPatch
      rw [c.left]
      simp [perm,hi]
    · unfold paramPatch readPatch
      rw [c.left,invPerm,tail_vec]
  · intro x hx he
    have eq : vec 1 (tail (perm i (c.read x))) = perm i (c.read x) := by
      apply ext
      · simp [perm,swap,he]
      · exact tail_vec _ _
    unfold paramPatch readPatch
    rw [eq, invPerm, c.right x hx]

/-- A primitive solution over a local ring has at least one primitive
free coordinate and therefore admits an affine chart. -/
theorem patchCover (loc : Local R) (c : Chart (n+1) P)
    {x : Vec R m} (hx : P x) (primitive : ∃ i, invble (x i)) :
    ∃ i a y, invble a ∧ sc a x = paramPatch c i y := by
  obtain ⟨k,hk⟩ := primitive
  let f : Vec R (n+1) → R := fun v => c.param v k
  have hf : Row f :=
    ⟨fun v w => congrFun (c.linear.1 v w) k,fun b v => congrFun (c.linear.2 b v) k⟩
  have hu : invble (f (c.read x)) := by unfold f; rw [c.right x hx]; exact hk
  obtain ⟨i,a,h⟩ := unitCoordinate loc hf _ hu
  have im := c.image (sc a (c.read x))
  rw [c.linear.2, c.right x hx] at im
  have he : c.read (sc a x) i = 1 := by rw [c.projection.2]; exact h
  exact ⟨i,a,readPatch c i (sc a x),⟨c.read x i,by grind⟩,((patch c i).2 _ im he).symm⟩

theorem evaluationEuler (loc : Local R) (eul : Euler R) {E : Vec R (n+j) → Vec R j}
    (lin : Linear E) (surj : Onto E) :
    ∃ c : Chart n (fun x => E x = nilv R j), eul.χ (n+j) (Rep c) = n := by
  obtain ⟨c⟩ := freeKernel loc lin surj
  exact ⟨c,fibreEuler loc eul c⟩

/-- A unit lifts across a square-zero ideal. -/
theorem liftUnit {S : Type} [Lean.Grind.CommRing S]
    (ρ : R → S) (onto : ∀ t, ∃ a, ρ a = t)
    (one : ρ 1 = 1) (square : ∀ a b, ρ a = 0 → ρ b = 0 → a*b = 0)
    (plus : ∀ a b, ρ (a+b) = ρ a + ρ b)
    (mult : ∀ a b, ρ (a*b) = ρ a * ρ b) (neg : ∀ a, ρ (-a) = -ρ a)
    (x : R) (u : invble (ρ x)) : invble x := by
  obtain ⟨s,hs⟩ := u
  obtain ⟨t,ht⟩ := onto s
  have z : ρ (t*x + -(1:R)) = 0 := by rw [plus,mult,ht,hs,neg,one]; grind
  have := square _ _ z z
  exact ⟨t*(2-t*x),by grind⟩

/-- Formal lifting of a line over a local Artin thickening, represented by
a primitive vector. Only surjectivity of the reduced evaluation is required. -/
theorem projectiveLift {S : Type} [Lean.Grind.CommRing S]
    {E : Vec R m → Vec R j} {F : Vec S m → Vec S j} (h : Linear E)
    (f : Linear F) (full : Onto F) (ρ : R → S) (onto : ∀ t, ∃ a, ρ a = t)
    (one : ρ 1 = 1) (square : ∀ a b, ρ a = 0 → ρ b = 0 → a*b = 0)
    (zero : ρ 0 = 0) (plus : ∀ a b, ρ (a+b) = ρ a + ρ b)
    (mult : ∀ a b, ρ (a*b) = ρ a * ρ b) (neg : ∀ a, ρ (-a) = -ρ a)
    (compat : ∀ x, reduce ρ (E x) = F (reduce ρ x))
    (y : Vec S m) (hy : F y = nilv S j) (i : Fin m) (unit : invble (y i)) :
    ∃ x, E x = nilv R j ∧ reduce ρ x = y ∧ invble (x i) := by
  obtain ⟨x,ex,hx⟩ := lift h f full ρ onto one square zero plus mult neg compat y hy
  have eq : ρ (x i) = y i := congrFun hx i
  exact ⟨x,ex,hx,liftUnit ρ onto one square plus mult neg _ (by rw [eq]; exact unit)⟩

/-- Given equal images of the two maps from a line, the two nonzero
generators agree up to a unit. One primitive coordinate suffices. -/
theorem sameImage {x y : Vec R m} (hx : ∃ i, invble (x i))
    (same : ∀ z, (∃ a : R, sc a x = z) ↔ (∃ b : R, sc b y = z)) :
    ∃ a : R, invble a ∧ sc a x = y := by
  obtain ⟨i,u,hu⟩ := hx
  obtain ⟨a,ha⟩ := (same y).mpr ⟨1,by funext j; simp only [sc]; grind⟩
  obtain ⟨b,hb⟩ := (same x).mp ⟨1,by funext j; simp only [sc]; grind⟩
  have q : b*(a*x i) = x i := by rw [←ha] at hb; exact congrFun hb i
  have h : b*a = 1 := by
    calc
      _ = u*(b*(a*x i)) := by
        rw [show u*(b*(a*x i)) = b*a*(u*x i) by grind,hu]
        grind
      _ = 1 := by rw [q,hu]
  exact ⟨a,⟨b,h⟩,ha⟩

/-- With a common middle term, a commuting isomorphism on cokernels
determines the support line. Exactness on sections is needed only at the
middle term. The existence of the compatible lift from an abstract sheaf
isomorphism is a separate geometric step. -/
theorem sameCokernel {X Y : Type} {x y : Vec R m}
    (hx : ∃ i, invble (x i)) (q : Vec R m → X) (p : Vec R m → Y)
    (x0 : X) (y0 : Y) (map : X → Y) (mapZero : map x0 = y0)
    (inj : ∀ a b, map a = map b → a = b)
    (commute : ∀ z, map (q z) = p z)
    (exact₁ : ∀ z, q z = x0 ↔ ∃ a : R, sc a x = z)
    (exact₂ : ∀ z, p z = y0 ↔ ∃ a : R, sc a y = z) :
    ∃ a : R, invble a ∧ sc a x = y := by
  apply sameImage hx
  intro z
  rw [← exact₁, ← exact₂, ← commute, ← mapZero]
  exact ⟨congrArg map,inj _ _⟩

end MSW.Evaluation
