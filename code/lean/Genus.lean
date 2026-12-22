import Std

/-!
# Genus bound and local calculations on the decantic
The geometric input to the genus statement is explicit in SectionModel,
CurveModel and SmallProjection below. All sums stop at finite degree.
-/

namespace MSW.Genus

abbrev Hilbert := Nat → Int

/-- Sum over degrees strictly below t. -/
def acc (h : Hilbert) : Nat → Int
| 0 => 0
| t+1 => acc h t + h t

def loss (a t : Nat) (h : Hilbert) : Int := (a : Int) * t - acc h t

theorem acc_mono (h f : Hilbert) (le : ∀ i, h i ≤ f i) (t : Nat) :
    acc h t ≤ acc f t := by
  induction t with
  | zero => simp [acc]
  | succ t ih => simp only [acc]; have := le t; omega

theorem acc_gap (h f : Hilbert) (le : ∀ i, h i ≤ f i) (m t : Nat) (mn : m ≤ t) :
    acc f m - acc h m ≤ acc f t - acc h t := by
  induction t with
  | zero => have : m = 0 := by omega
            subst m; omega
  | succ t ih =>
    by_cases e : m = t + 1
    · subst m; omega
    · have := ih (by omega); have := le t
      simp only [acc]; omega

/-- Section dimensions on a genus-two pencil curve. -/
def pencil : Hilbert
| 0 => 1
| 1 => 1
| 2 => 2
| n+3 => n+2

theorem pencil_sum (t : Nat) (h : 3 ≤ t) :
    2 * acc pencil t = (t : Int) * (t - 3 : Int) + 8 := by
  induction t with
  | zero => omega
  | succ t ih =>
    match t with
    | 0 | 1 => omega
    | 2 => decide
    | t+3 =>
      have := ih (by omega)
      rw [acc, pencil]
      grind

def shift (k : Nat) (h : Hilbert) (i : Nat) : Int := if i < k then 0 else h (i-k)

theorem shift_sum (k : Nat) (h : Hilbert) (t : Nat) :
    acc (shift k h) t = acc h (t - k) := by
  induction t with
  | zero => simp [acc]
  | succ t ih =>
    rw [acc, ih]
    unfold shift
    split
    · rename_i lt
      rw [show t-k = 0 by omega, show t+1-k = 0 by omega]; omega
    · rw [show t+1-k = (t-k)+1 by omega, acc]

theorem sum_sub (f g : Hilbert) (t : Nat) :
    acc (fun i => f i - g i) t = acc f t - acc g t := by
  induction t with
  | zero => simp [acc]
  | succ t ih => simp only [acc, ih]; omega

theorem sum_add (f g : Hilbert) (t : Nat) :
    acc (fun i => f i + g i) t = acc f t + acc g t := by
  induction t with
  | zero => simp [acc]
  | succ t ih => simp only [acc, ih]; omega

/-- The loss of the comparison sequence telescopes exactly. -/
theorem pencil_bound (N t : Nat) (ht : N+3 ≤ t) (h : Hilbert)
    (hp : ∀ i, pencil i - shift N pencil i ≤ h i) :
    2 * loss N t h ≤ (N : Int) * (N+3 : Int) := by
  have hm := acc_mono _ _ hp t
  rw [sum_sub, shift_sum] at hm
  have ht' := pencil_sum t (by omega)
  have hs := pencil_sum (t-N) (by omega)
  have hd : ((t-N : Nat) : Int) = (t:Int)-N := by omega
  rw [hd] at hs
  unfold loss
  grind

/-- Two strict evaluations, in degrees N and N+2, gain two units in
the pencil bound. Their strictness is the input from curve duality. -/
theorem pencil_strict (N t : Nat) (ht : N+3 ≤ t) (h : Hilbert)
    (hp : ∀ i, pencil i - shift N pencil i ≤ h i)
    (first : pencil N - shift N pencil N < h N)
    (last : pencil (N+2) - shift N pencil (N+2) < h (N+2)) :
    2 * loss N t h ≤ (N:Int)*(N+3:Int) - 4 := by
  let f := fun i => pencil i - shift N pencil i
  have base := pencil_bound N t ht f (fun _ => Int.le_refl _)
  have b := acc_mono f h hp N
  have endgap := acc_gap f h hp (N+3) t ht
  have l₁ : f N < h N := first
  have mid : f (N+1) ≤ h (N+1) := hp _
  have l₂ : f (N+2) < h (N+2) := last
  have atThree : acc h (N+3) - acc f (N+3) ≥ 2 := by
    simp only [acc]
    omega
  unfold loss at *
  omega

/-- Away from the pencil, singleton cuts give the rank of polynomials on
a finite subscheme of the projective line. -/
def line (N i : Nat) : Int := min (i+1) N

theorem line_start (N t : Nat) (ht : t ≤ N) :
    2 * acc (line N) t = (t : Int) * (t+1 : Int) := by
  induction t with
  | zero => simp [acc]
  | succ t ih =>
    have := ih (by omega)
    have hl : line N t = (t+1 : Nat) := by unfold line; omega
    rw [acc, hl]
    grind

theorem line_sum (N t : Nat) (ht : N ≤ t) :
    2 * acc (line N) t = 2 * (N : Int) * t - N * (N-1 : Int) := by
  induction t with
  | zero => have : N = 0 := by omega
            subst N; decide
  | succ t ih =>
    by_cases e : N = t + 1
    · subst N
      have := line_start (t+1) (t+1) (by omega)
      grind
    · have := ih (by omega)
      have hl : line N t = (N : Int) := by unfold line; omega
      rw [acc, hl]
      grind

theorem singleton_bound (N t : Nat) (ht : N ≤ t) (h : Hilbert)
    (hp : ∀ i, line N i ≤ h i) :
    2 * loss N t h ≤ (N : Int) * (N-1 : Int) := by
  have := acc_mono _ _ hp t
  have := line_sum N t ht
  unfold loss
  grind

/-- Input from the residual exact sequence and restriction to a pencil.
The constructor for a cut includes smaller certificates for both pieces. -/
inductive SectionModel : Nat → Hilbert → Prop
  | onPencil {N : Nat} {h : Hilbert} (hp : ∀ i, pencil i - shift N pencil i ≤ h i) :
      SectionModel N h
  | cut {k n : Nat} {h y z : Hilbert} (hk : 0 < k) (hn : 0 < n)
      (lower : ∀ i, y i + shift 1 z i ≤ h i)
      (left : SectionModel k y) (right : SectionModel n z) :
      SectionModel (k+n) h

theorem cut_bound (k n t : Nat) (ht : 1 ≤ t) (h y z : Hilbert)
    (lower : ∀ i, y i + shift 1 z i ≤ h i)
    (left : 2 * loss k t y ≤ (k : Int) * (k+3 : Int))
    (right : 2 * loss n (t-1) z ≤ (n : Int) * (n+3 : Int)) :
    2 * loss (k+n) t h ≤ ((k+n:Nat):Int) * ((k+n:Nat)+3 : Int) - 2*((k:Int)-1)*n := by
  have hm := acc_mono _ _ lower t
  rw [sum_add, shift_sum] at hm
  have hd : ((t-1:Nat):Int) = (t:Int)-1 := by omega
  unfold loss at *
  rw [hd] at right
  grind

/-- Equation (loss), valid at every cutoff beyond the postulation range. -/
theorem loss_bound {N : Nat} {h : Hilbert} (model : SectionModel N h)
    (t : Nat) (ht : N+3 ≤ t) :
    2 * loss N t h ≤ (N : Int) * (N+3 : Int) := by
  induction model generalizing t with
  | onPencil hp => exact pencil_bound _ _ ht _ hp
  | @cut k n h y z hk hn lower _ _ ih₁ ih₂ =>
    have hb := cut_bound k n t (by omega) h y z lower
      (ih₁ t (by omega)) (ih₂ (t-1) (by omega))
    have : 0 ≤ 2 * ((k:Int)-1) * n :=
      Int.mul_nonneg (by omega) (by omega)
    omega

/-- The extra information for an actual hyperplane section. In the last
case the geometric input is the injectivity of the singleton projection. -/
inductive Hyperplane : Nat → Hilbert → Prop
  | pencilSection {N : Nat} {h : Hilbert}
      (lower : ∀ i, pencil i - shift N pencil i ≤ h i)
      (upper : ∀ i, h i ≤ pencil i) : Hyperplane N h
  | properCut {k n : Nat} {h y z : Hilbert} (hk : 2 ≤ k) (hn : 1 ≤ n)
      (lower : ∀ i, y i + shift 1 z i ≤ h i)
      (left : SectionModel k y) (right : SectionModel n z) :
      Hyperplane (k+n) h
  | small {N : Nat} {h : Hilbert} (hN : N ≤ 3) (base : SectionModel N h) :
      Hyperplane N h
  | singleton {N : Nat} {h : Hilbert} (lower : ∀ i, line N i ≤ h i) :
      Hyperplane N h

/-- A nontrivial cut loses at least N−2 units in the section bound. -/
theorem cut_strict (k n : Nat) (hk : 2 ≤ k) (hn : 1 ≤ n) :
    ((k+n:Nat):Int) - 2 ≤ ((k:Int)-1) * n := by
  have : 0 ≤ ((k:Int)-2) * ((n:Int)-1) :=
    Int.mul_nonneg (by omega) (by omega)
  grind

theorem section_dichotomy {a t : Nat} {h : Hilbert}
    (hs : Hyperplane a h) (ht : a+3 ≤ t) :
    2 * loss a t h ≤ (a:Int) * (a+3:Int) ∧
    (a ≤ 3 ∨ (∀ i, h i ≤ pencil i) ∨
      2 * loss a t h ≤ (a:Int) * (a+3:Int) - 2*((a:Int)-2)) := by
  cases hs with
  | small hN base => exact ⟨loss_bound base _ ht, Or.inl hN⟩
  | pencilSection lower upper =>
    exact ⟨pencil_bound _ _ ht _ lower, Or.inr (Or.inl upper)⟩
  | @properCut k n h y z hk hn lower left right =>
    have := cut_bound k n t (by omega) h y z lower
      (loss_bound left t (by omega)) (loss_bound right (t-1) (by omega))
    have := cut_strict k n hk hn
    exact ⟨by grind, Or.inr (Or.inr (by grind))⟩
  | singleton lower =>
    have := singleton_bound _ _ (by omega : a ≤ t) h lower
    exact ⟨by grind, Or.inr (Or.inr (by grind))⟩

/-- Twice the genus deficit, with p = g−1. -/
def gap (a : Nat) (p : Int) : Int := (a:Int) * (a+1:Int) - 2*p

/-- Hilbert function data of a curve cut by a hyperplane.
R is the first difference of the homogeneous Hilbert function. -/
structure HilbertCut (a : Nat) (p : Int) where
  h : Hilbert
  R : Hilbert
  t : Nat
  large : a+3 ≤ t
  sectionData : Hyperplane a h
  saturated : ∀ i, h i ≤ R i
  polynomial : p = loss a t R - (a:Int)
theorem genus_bound {a : Nat} {p : Int}
    (C : HilbertCut a p) : 2*p ≤ (a:Int)*(a+1:Int) := by
  have := (section_dichotomy C.sectionData C.large).1
  have := acc_mono _ _ C.saturated C.t
  have := C.polynomial
  unfold loss at *
  grind


/-- The first destabilizing piece has degree u and the complement has degree v.
The Hilbert cuts for both pieces suffice without any classification for them. -/
def Residual (a : Nat) (p : Int) : Prop :=
  ∃ (u v : Nat) (p₁ p₂ : Int), u+v = a ∧ 1 ≤ u ∧ 2*u+1 < a ∧
    p ≤ p₁ + (u:Int) + p₂ ∧ Nonempty (HilbertCut u p₁) ∧ Nonempty (HilbertCut v p₂)

theorem residual_loss {a : Nat} {p : Int} (hr : Residual a p) :
    ∃ u : Int, 1 ≤ u ∧ 2*u < (a:Int)-1 ∧ 2*u*((a:Int)-u-1) ≤ gap a p := by
  rcases hr with ⟨u,v,p₁,p₂,e,hu,hu',hp,⟨C₁⟩,⟨C₂⟩⟩
  have := genus_bound C₁
  have := genus_bound C₂
  subst a
  refine ⟨u, by omega, by omega, ?_⟩
  unfold gap
  grind

/-- A semistable surface of degree two or residual curve of degree u. -/
def Quadric (a : Nat) (p : Int) : Prop :=
  4*p ≤ 4*(a:Int) + (a:Int)*a ∨
  Residual a p

theorem quadric_loss {a : Nat} {p : Int} (ha : 4 ≤ a) (hq : Quadric a p) :
    2*((a:Int)-2) ≤ gap a p := by
  rcases hq with h | hr
  · have : 0 ≤ ((a:Int)-4)*((a:Int)-2) := Int.mul_nonneg (by omega) (by omega)
    unfold gap; grind
  · obtain ⟨u,hu,hu',hp⟩ := residual_loss hr
    have : 0 ≤ (u-1)*((a:Int)-u-2) := Int.mul_nonneg (by omega) (by omega)
    grind


/-- Geometric inputs beyond the Hilbert function. The quadric alternative
uses existence of a quadric from dimension ≤ 6, followed by semistability
or the geometric residual decomposition. -/
structure CurveModel (a : Nat) (p : Int) (linear ci : Prop) extends HilbertCut a p where
  quadric : ¬linear → acc R 3 ≤ 6 → Quadric a p
  primitive : linear → gap a p ≤ 2 → ci
  adjunction : ci → gap a p = 0

/-- At small deficit a curve off every hyperplane must lie on a quadric.
This uses bounds on only the first three Hilbert values. -/
theorem close_quadric {a : Nat} {p : Int} {linear ci : Prop}
    (C : CurveModel a p linear ci) (ha : 4 ≤ a) (off : ¬linear)
    (small : gap a p ≤ 4) (strict : gap a p < 2*((a:Int)-2)) :
    Quadric a p := by
  have ⟨bound, cases'⟩ := section_dichotomy C.sectionData C.large
  have cmp := acc_mono _ _ C.saturated C.t
  have hp := C.polynomial
  have hl := C.large
  have delta := acc_gap _ _ C.saturated 3 C.t (by omega)
  unfold gap at small strict
  unfold loss at bound hp cases'
  rcases cases' with small' | onp | cut
  · omega
  · apply C.quadric off
    have initial := acc_mono _ _ onp 3
    have : acc pencil 3 = 4 := by decide
    grind
  · exfalso; grind

theorem close_linear {a : Nat} {p : Int} {linear ci : Prop}
    (C : CurveModel a p linear ci) (ha : 4 ≤ a)
    (small : gap a p ≤ 4) (strict : gap a p < 2*((a:Int)-2)) :
    linear := by
  apply Classical.byContradiction
  intro off
  exact (Int.not_le.mpr strict)
    (quadric_loss ha (close_quadric C ha off small strict))

/-- Section 5, two-sheet projection. The data are the determinant bound
and the first-list alternatives explained after the bound. The final
low-degree obstruction is the generation test at x₀ = 0 for two sheets. -/
structure SmallProjection (a : Nat) (p : Int) (linear : Prop) where
  n : Int
  first : (a:Int) ≤ n
  last : n ≤ 2*(a:Int)
  determinant : 2*p + 3*(a:Int) ≤
    (a:Int)*(a+4:Int) + (n-a)*(n-a-5)
  generators : n = (a:Int) → ¬linear →
    (3 ≤ a ∧ 2*(n-2) ≤ gap a p) ∨
    (2 ≤ a ∧ n*(n-1) ≤ 2 * gap a p)
  twoSheet : a = 2 → n = 2 → ∃ s : Int, 1 ≤ s ∧ 2*p = 4 + 2*s

theorem sheet_lock {a : Nat} {p : Int} {linear : Prop}
    (S : SmallProjection a p linear) (ha : a ≤ 4)
    (small : gap a p ≤ 2) : S.n = (a:Int) := by
  have hf := S.first
  have hl := S.last
  have hd := S.determinant
  by_cases e : S.n = (a:Int)
  · exact e
  · have : 0 ≤ (S.n-a-1)*(4-(S.n-a)) :=
      Int.mul_nonneg (by omega) (by omega)
    unfold gap at small
    grind

theorem sheet_linear {a : Nat} {p : Int} {linear : Prop}
    (S : SmallProjection a p linear) (ha : a ≤ 4) (small : gap a p = 0) :
    linear := by
  apply Classical.byContradiction
  intro off
  have he := sheet_lock S ha (by omega)
  rcases S.generators he off with ⟨_,h⟩ | ⟨_,h⟩
  · omega
  · have : 0 < S.n*(S.n-1) := Int.mul_pos (by omega) (by omega)
    omega

theorem loss_one_small {a : Nat} {p : Int} {linear : Prop}
    (S : SmallProjection a p linear) (ha : a ≤ 4) (off : ¬linear)
    (small : gap a p = 2) : a = 3 := by
  have he := sheet_lock S ha (by omega)
  rcases S.generators he off with ⟨_,h⟩ | ⟨h₂,h⟩
  · omega
  · by_cases e : a = 2
    · obtain ⟨s,hs,hp⟩ := S.twoSheet e (by omega)
      subst a
      unfold gap at small
      omega
    · have : 0 ≤ (S.n-3)*(S.n+2) := Int.mul_nonneg (by omega) (by omega)
      grind

/-- Proposition on the genus in Section 8, conditional on the stated
geometric input. The deficit variable is twice the physical one. -/
theorem genus_proposition {a : Nat} {p : Int} {linear ci : Prop}
    (C : CurveModel a p linear ci)
    (low : a ≤ 3 → SmallProjection a p linear) :
    2*p ≤ (a:Int)*(a+1:Int) ∧
    (2*p = (a:Int)*(a+1:Int) ↔ ci) ∧
    (gap a p = 2 → a = 3) ∧
    (5 ≤ a → gap a p ≤ 4 → linear) := by
  refine ⟨genus_bound C.toHilbertCut, ⟨?_, ?_⟩, ?_, ?_⟩
  · intro hg
    have e : gap a p = 0 := by unfold gap; omega
    apply C.primitive _ (by omega)
    by_cases h : a ≤ 3
    · exact sheet_linear (low h) (by omega) e
    · exact close_linear C (by omega) (by omega) (by omega)
  · intro hc
    have := C.adjunction hc
    unfold gap at *
    omega
  · intro e
    have off : ¬linear := by
      intro hl
      have := C.adjunction (C.primitive hl (by omega))
      omega
    by_cases h : a ≤ 3
    · exact loss_one_small (low h) (by omega) off e
    · exact False.elim (off (close_linear C (by omega) (by omega) (by omega)))
  · intro h e
    exact close_linear C (by omega) e (by omega)


section MatrixIdentities
variable {A : Type} [Lean.Grind.CommRing A]

structure Triple (A : Type) where
  x : A
  y : A
  z : A

def dot (u v : Triple A) : A := u.x*v.x + u.y*v.y + u.z*v.z

def skew (u v : Triple A) : Triple A :=
  ⟨u.z*v.y-u.y*v.z, u.x*v.z-u.z*v.x, u.y*v.x-u.x*v.y⟩

theorem rotating_kernel (u : Triple A) : skew u u = ⟨0,0,0⟩ := by
  unfold skew
  congr 1 <;> grind

theorem orthogonal (u v : Triple A) : dot u (skew u v) = 0 := by
  simp only [dot, skew]
  grind

def scale (t : A) (u : Triple A) : Triple A := ⟨t*u.x, t*u.y, t*u.z⟩
def plus (u v : Triple A) : Triple A := ⟨u.x+v.x, u.y+v.y, u.z+v.z⟩

/-- A fixed line with a chosen dual coordinate generates exactly its
orthogonal plane. Over a field a dual coordinate exists for every line. -/
theorem line_image (u dual v : Triple A) (hu : dot u dual = 1) :
    (∃ w, skew u w = v) ↔ dot u v = 0 := by
  constructor
  · rintro ⟨w,rfl⟩
    exact orthogonal _ _
  · intro hv
    refine ⟨skew v dual, ?_⟩
    have h : skew u (skew v dual) =
        plus (scale (dot u dual) v) (scale (-(dot u v)) dual) := by
      simp only [skew, plus, scale, dot]
      congr 1 <;> grind
    rw [h, hu, hv]
    cases v
    unfold plus scale
    dsimp
    congr 1 <;> grind

/-- A fixed plane generates the whole target, exhibited by two summands.
The assumptions are the required entries of a dual basis. -/
theorem plane_image (u v du dv z : Triple A)
    (hu : dot u du = 1) (hv : dot v dv = 1) (hz : dot v du = 0) :
    ∃ a b, plus (skew u a) (skew v b) = z := by
  let p := scale (dot u z) du
  let q := plus z (scale (-1) p)
  have hp : dot v p = 0 := by
    have : dot v p = dot u z * dot v du := by simp only [p,dot,scale]; grind
    rw [this,hz]; grind
  have hq : dot u q = 0 := by
    have : dot u q = dot u z - dot u z * dot u du := by
      simp only [q,p,dot,plus,scale]; grind
    rw [this,hu]; grind
  obtain ⟨a,ha⟩ := (line_image u du q hu).mpr hq
  obtain ⟨b,hb⟩ := (line_image v dv p hv).mpr hp
  refine ⟨a,b,?_⟩
  rw [ha,hb]
  have : ∀ w : Triple A, plus (plus z (scale (-1) w)) w = z := by
    intro w
    cases z
    simp only [plus,scale]
    congr 1 <;> grind
  exact this p

/-- One row of the deformed presentation. Taking B = 0 gives the K row. -/
def deformed (B R u v : Triple A) (eps t : A) : A :=
  dot B v + eps*dot R v + t*dot R u

theorem composition_zero (B R u : Triple A) (eps : A) (relation : dot B u = 0) :
    deformed B R u u eps (-eps) = 0 := by
  unfold deformed
  rw [relation]
  grind

theorem koszul_complex (u R : Triple A) (eps : A) :
    let B := skew u u
    B = ⟨0,0,0⟩ ∧
    ∀ b, deformed (skew u b) R u u eps (-eps) = 0 := by
  exact ⟨rotating_kernel u, fun b => composition_zero _ _ _ _ (by
    simp only [dot,skew]; grind)⟩

/-- Elimination of the extra source summand after inverting epsilon. -/
theorem cancel_column (B R u v : Triple A) (eps inv t : A)
    (unit : eps * inv = 1) (relation : dot B u = 0) :
    deformed B R u v eps t =
    deformed B R u (plus v (scale (inv*t) u)) eps 0 := by
  have bilinear : ∀ f : Triple A, dot f (plus v (scale (inv*t) u)) =
      dot f v + inv*t * dot f u := by
    intro f
    simp only [dot,plus,scale]
    grind
  unfold deformed
  rw [bilinear, bilinear, relation]
  grind

/-- Six independent entries of an alternating four by four matrix. -/
structure TwoForm (A : Type) where
  a01 : A
  a02 : A
  a03 : A
  a12 : A
  a13 : A
  a23 : A

def wedge (f g : TwoForm A) : A :=
  f.a01*g.a23 - f.a02*g.a13 + f.a03*g.a12 +
  f.a12*g.a03 - f.a13*g.a02 + f.a23*g.a01

theorem alternating_complex (f : TwoForm A) (d x y z : A) :
    d*(-x*f.a01-y*f.a02-z*f.a03) + x*(d*f.a01-y*f.a12-z*f.a13) +
    y*(d*f.a02+x*f.a12-z*f.a23) + z*(d*f.a03+x*f.a13+y*f.a23) = 0 := by
  grind

/-- Symmetry of the displayed socle-trace formula for any trace map. -/
theorem cup_symmetric {K : Type} (tr : A → K) (f g : TwoForm A) (h k : A) :
    tr (h*k*wedge f g) = tr (k*h*wedge g f) := by
  congr 1
  have : wedge f g = wedge g f := by unfold wedge; grind
  rw [this]
  grind

/-- Four-index alternation after splitting the surviving products into
two left and two right factors. Each shuffle accounts for the four
possible orders inside its two pairs. -/
def shuffle (f g : Fin 4 → Fin 4 → A) (i j k l : Fin 4) : A :=
  (f i j - f j i)*(g k l - g l k)

def formOf (f : Fin 4 → Fin 4 → A) : TwoForm A :=
  ⟨f 0 1, f 0 2, f 0 3, f 1 2, f 1 3, f 2 3⟩

theorem alternating_contraction (f g : Fin 4 → Fin 4 → A)
    (hf : ∀ i j, f j i = -f i j) (hg : ∀ i j, g j i = -g i j) :
    shuffle f g 0 1 2 3 - shuffle f g 0 2 1 3 + shuffle f g 0 3 1 2 +
    shuffle f g 1 2 0 3 - shuffle f g 1 3 0 2 + shuffle f g 2 3 0 1 =
    4 * wedge (formOf f) (formOf g) := by
  have aux : ∀ i j k l, shuffle f g i j k l = 4 * f i j * g k l := by
    intro i j k l
    unfold shuffle
    rw [hf i j,hg k l]
    grind
  simp only [aux, wedge, formOf]
  grind

end MatrixIdentities

section ShortEvaluations
variable {A : Type} [Lean.Grind.CommRing A]

/-- Algebraic part of the length-four case. The class of L₀ is a free
generator of A/U. The identity expressing one in (z,x₀,x₁,x₂) permits
cancellation even in a nonreduced algebra. -/
theorem vanish_coordinate (U : A → Prop) (x x₀ x₁ x₂ z c a b d : A)
    (unit : c*z+a*x₀+b*x₁+d*x₂ = 1)
    (faithful : ∀ t, U t → U (t*(x₀*z)) → t = 0)
    (zero : U 0) (L : U (x*z)) (pair : U (x*z*(x₀*z)))
    (T : U (x*x₀) ∧ U (x*x₁) ∧ U (x*x₂)) : x = 0 := by
  have hl := faithful (x*z) L pair
  have ht : ∀ y, U (x*y) → x*y = 0 := by
    intro y hy
    apply faithful _ hy
    have : x*y*(x₀*z) = (x*z)*(y*x₀) := by grind
    rw [this,hl,show (0:A)*(y*x₀) = 0 by grind]
    exact zero
  have h₀ := ht _ T.1
  have h₁ := ht _ T.2.1
  have h₂ := ht _ T.2.2
  calc
    x = x*(c*z+a*x₀+b*x₁+d*x₂) := by rw [unit]; grind
    _ = c*(x*z)+a*(x*x₀)+b*(x*x₁)+d*(x*x₂) := by grind
    _ = 0 := by rw [hl,h₀,h₁,h₂]; grind

/-- In length three, an invariant subspace containing a unit must be the
whole algebra once the quadrics generate it. -/
theorem invariant_unit (W : A → Prop)
    (invariant : ∀ a b, W b → W (a*b))
    (u v : A) (unit : v*u = 1) (hu : W u) : ∀ a, W a := by
  intro a
  have h := invariant (a*v) u hu
  have : a*v*u = a := by rw [show a*v*u = a*(v*u) by grind, unit]; grind
  rwa [this] at h

/-- The orthogonal-complement dimension comes from perfection of the
multiplication pairing and the inequality from isotropy of the cubics. -/
theorem cubic_span (linear cubic perp : Nat) (inc : linear ≤ cubic)
    (two : 2 ≤ linear) (iso : cubic ≤ perp) (perfect : cubic + perp = 5) :
    linear = 2 ∧ cubic = 2 ∧ perp = 3 := by omega

/-- Rank-nullity and generation force U and A/U to have dimension two.
The final equality is the vanishing of the kernel for a cyclic generator. -/
theorem length_four_ranks (u l ker : Nat)
    (positive : 1 ≤ u) (failure : u+l < 4)
    (generation : 4 ≤ u + u*l) (nullity : u = ker + (4-u)) :
    u = 2 ∧ l = 1 ∧ ker = 0 := by
  by_cases zero : l = 0
  · subst l; simp at generation; omega
  by_cases one : u = 1
  · subst u; simp at generation; omega
  omega

/-- Products of quadrics and mixed terms generate A as an algebra.
K represents scalars, X is the linear span of the xᵢ. -/
inductive Generated (K X : A → Prop) (z : A) : A → Prop
  | one : Generated K X z 1
  | add {a b} : Generated K X z a → Generated K X z b → Generated K X z (a+b)
  | smul {c a} : K c → Generated K X z a → Generated K X z (c*a)
  | quad {x y a} : X x → X y → Generated K X z a → Generated K X z (x*y*a)
  | mixed {x a} : X x → Generated K X z a → Generated K X z (x*z*a)

/-- Linear span of the terms that already evaluate in degree six. -/
inductive ShortSpan (K X : A → Prop) (z : A) : A → Prop
  | one : ShortSpan K X z 1
  | add {a b} : ShortSpan K X z a → ShortSpan K X z b → ShortSpan K X z (a+b)
  | smul {c a} : K c → ShortSpan K X z a → ShortSpan K X z (c*a)
  | quad {x y} : X x → X y → ShortSpan K X z (x*y)
  | mixed {x} : X x → ShortSpan K X z (x*z)

/-- When the cubic and linear spaces coincide, the short span absorbs
multiplication by all generators. The mixed products are assumed to lie
in the short span by the relation for z² and reduction of the quadrics. -/
theorem degree_six_span (K X : A → Prop) (z : A)
    (gen : ∀ a, Generated K X z a)
    (cubic : ∀ x y w, X x → X y → X w → X (x*y*w))
    (pair : ∀ x y, X x → X y → ShortSpan K X z (x*z*(y*z))) :
    ∀ a, ShortSpan K X z a := by
  have quadStep : ∀ x y a, X x → X y → ShortSpan K X z a →
      ShortSpan K X z (x*y*a) := by
    intro x y a hx hy ha
    induction ha with
    | one => rw [show x*y*1 = x*y by grind]; exact .quad hx hy
    | @add a b _ _ ia ib =>
      rw [show x*y*(a+b) = x*y*a + x*y*b by grind]
      exact .add ia ib
    | @smul c a hc _ ia =>
      rw [show x*y*(c*a) = c*(x*y*a) by grind]
      exact .smul hc ia
    | @quad u v hu hv =>
      rw [show x*y*(u*v) = x*y*u*v by grind]
      exact .quad (cubic _ _ _ hx hy hu) hv
    | @mixed u hu =>
      rw [show x*y*(u*z) = x*y*u*z by grind]
      exact .mixed (cubic _ _ _ hx hy hu)
  have mixedStep : ∀ x a, X x → ShortSpan K X z a → ShortSpan K X z (x*z*a) := by
    intro x a hx ha
    induction ha with
    | one => rw [show x*z*1 = x*z by grind]; exact .mixed hx
    | @add a b _ _ ia ib =>
      rw [show x*z*(a+b) = x*z*a + x*z*b by grind]
      exact .add ia ib
    | @smul c a hc _ ia =>
      rw [show x*z*(c*a) = c*(x*z*a) by grind]
      exact .smul hc ia
    | @quad u v hu hv =>
      rw [show x*z*(u*v) = u*v*(x*z) by grind]
      exact quadStep _ _ _ hu hv (.mixed hx)
    | mixed hu => exact pair _ _ hx hu
  intro a
  induction gen a with
  | one => exact .one
  | add _ _ ia ib => exact .add ia ib
  | smul hc _ ia => exact .smul hc ia
  | quad hx hy _ ia => exact quadStep _ _ _ hx hy ia
  | mixed hx _ ia => exact mixedStep _ _ hx ia

/-- Abstract restriction, extension and duality data for short schemes.
Special means a divisor of the indicated pencil-curve system. -/
structure ShortData (Z : Type) (r : Nat) where
  len : Z → Nat
  fails : Z → Prop
  onPencil : Z → Prop
  special : Z → Prop
  inside : Z → Z → Prop
  extension : ∀ z, fails z → len z ≤ r-2 →
    ∃ w, inside z w ∧ fails w ∧ len w = r-2
  restriction : ∀ z w, inside z w → onPencil w → onPencil z
  threshold : ∀ z, fails z → len z = r-2 → onPencil z
  duality : ∀ z, fails z → onPencil z →
    ∃ colength : Nat, len z = r-2 + colength ∧ (colength = 0 → special z)
  divisor : ∀ z, special z → fails z

theorem short_evaluation {Z : Type} {r : Nat} (D : ShortData Z r) (z : Z)
    (h : D.len z ≤ r-2) :
    (D.len z < r-2 → ¬ D.fails z) ∧
    (D.len z = r-2 → (D.fails z ↔ D.special z)) := by
  have fail : D.fails z → D.len z = r-2 ∧ D.special z := by
    intro f
    obtain ⟨w,inc,fw,hw⟩ := D.extension z f h
    have p := D.restriction z w inc (D.threshold w fw hw)
    obtain ⟨n,hn,iso⟩ := D.duality z f p
    exact ⟨by omega, iso (by omega)⟩
  exact ⟨fun lt f => (Nat.ne_of_lt lt) (fail f).1, fun _ =>
    ⟨fun f => (fail f).2, D.divisor z⟩⟩

end ShortEvaluations

section SingularMatrices

variable {A : Type} [Lean.Grind.CommRing A]

/-- Section 6. A family is normalized by moving one nonzero singular
member to E₁₁. Only closure under addition is needed after this step. -/
def Normalized (F : A → A → A → A → Prop) : Prop :=
  F 1 0 0 0 ∧
  (∀ a b c d x y z w, F a b c d → F x y z w → F (a+x) (b+y) (c+z) (d+w)) ∧
  (∀ a b c d, F a b c d → a*d-b*c = 0)

theorem singular_plane (F : A → A → A → A → Prop) (h : Normalized F)
    (domain : ∀ x y : A, x*y = 0 → x = 0 ∨ y = 0) :
    (∀ a b c d, F a b c d → b = 0 ∧ d = 0) ∨
    (∀ a b c d, F a b c d → c = 0 ∧ d = 0) := by
  rcases h with ⟨e,add,det⟩
  have entry : ∀ a b c d, F a b c d → d = 0 ∧ b*c = 0 := by
    intro a b c d m
    have h₁ := det _ _ _ _ m
    have h₂ := det _ _ _ _ (add _ _ _ _ _ _ _ _ m e)
    exact ⟨by grind,by grind⟩
  by_cases ex : ∃ a b c d, F a b c d ∧ b ≠ 0
  · obtain ⟨x,y,z,w,hx,hy⟩ := ex
    have hz := (domain _ _ (entry _ _ _ _ hx).2).resolve_left hy
    right
    intro a b c d m
    have h₁ := (entry _ _ _ _ m).2
    have h₂ := (entry _ _ _ _ (add _ _ _ _ _ _ _ _ m hx)).2
    have h₃ : y*c = 0 := by grind
    exact ⟨(domain _ _ h₃).resolve_left hy, (entry _ _ _ _ m).1⟩
  · left
    intro a b c d m
    refine ⟨?_,(entry _ _ _ _ m).1⟩
    apply Classical.byContradiction
    exact fun ne => ex ⟨a,b,c,d,m,ne⟩

end SingularMatrices

section Counts

/-- Section 5. Clear the energy denominator 2r. -/
theorem ground_cost (r d genus pts : Int) :
    2*r*(1-genus+pts) + r*r*d + d*d - (r-1)*d*(r-d) =
    r*(d*(d+1)-2*(genus-1)+2*pts) := by grind

/-- Degree spread of the first and translated generator lists. -/
theorem sheet_degree (d n : Int) :
    n*(n-1)+(2*d-n)*(2*d-n-1)+10*(2*d-n) =
    2*(d*(d+4)+(n-d)*(n-d-5)) := by grind

/-- Section 6. Marking the first flux state and including the defect in
the bottom row at the base point. The common sign is factored out. -/
theorem point_incidence (B M e U J : Int) :
    (B*e-U)*(M-1) + U*(M+(M-2)) + J = (M-1)*(B*e+U)+J := by grind

theorem universal_curves (e : Int) :
    (e-1)+3 = e+2 ∧ (e-1)*2*3+3*3 = 3*(2*e+1) ∧
    (e-1)*2*5+3*6 = 10*(e-1)+18 := by omega

theorem rectangular_count (V k dual : Int) :
    (22-3*4)*V + 3*(V-k) + dual*(22-3*4)*V =
    13*V - 3*k + dual*10*V := by grind

/-- Euler integral of the four marked-matrix strata. -/
def marked (V L h : Int) : Int :=
  (3-L)*(3-L)*(V-1) + 2*(3-L)*L*(2*V-2) + L*L*(3*V-4) -
    ((3-L)*h + L*(h+2*(h-1)))

theorem marking_formula (V L h : Int) :
    marked V L h = (V-1)*(9+6*L) - L*L - 3*h - (2*h-2)*L := by
  unfold marked; grind

theorem marked_fibres (V : Int) (a b : Int) (ha : a = 0 ∨ a = 1)
    (hb : b = 0 ∨ b = 1) :
    (V-1)*(1+a+b)-a*b =
      if a+b = 0 then V-1 else if a+b = 1 then 2*V-2 else 3*V-4 := by
  rcases ha with rfl | rfl <;> rcases hb with rfl | rfl <;> split <;>
    first | grind | split <;> grind

/-- The two cancellations at rank three have different sources.
All coefficients of this equality have been rescaled by three. -/
theorem rank_three (e : Int) :
    3*(12*e+1)+(55-3) = 36*e + 55 := by omega

theorem low_rank_values :
    3*(2*(7:Int)-3) = 33 ∧
    (11-1)*(3*(-288:Int)+(-288+2)) = -11500 ∧
    -5*((-288:Int)+2) = 1430 ∧
    3*(12*(-288:Int)+1)+(55-3) = -10313 ∧
    (-20694:Int)+189 = -20505 := by decide

end Counts

section Residues

/-- A polynomial through degree two, with exact integer coefficients. -/
structure Jet where
  c₀ : Int
  c₁ : Int
  c₂ : Int
  deriving DecidableEq

def Jet.mul (a b : Jet) : Jet :=
  ⟨a.c₀*b.c₀, a.c₁*b.c₀+a.c₀*b.c₁, a.c₂*b.c₀+a.c₁*b.c₁+a.c₀*b.c₂⟩

def Jet.smul (n : Int) (a : Jet) : Jet := ⟨n*a.c₀,n*a.c₁,n*a.c₂⟩

def Jet.add (a b : Jet) : Jet := ⟨a.c₀+b.c₀,a.c₁+b.c₁,a.c₂+b.c₂⟩

/-- Inputs from the flag count, all scaled by 48. -/
def one : Jet := ⟨-144,-72,-30⟩
def two : Jet := ⟨216,468,270⟩
def three : Jet := ⟨-216,-1080,-1933⟩

/-- Coefficient of x² in −log S₃, multiplied by 2·48²·v². -/
def connected₂ : Jet := Jet.add (one.mul one) (Jet.smul (-2*48) two)

/-- Coefficient of x³ in −log S₃, multiplied by 3·48³·v³. -/
def connected₃ : Jet :=
  Jet.add (Jet.smul (-3*48*48) three)
    (Jet.add (Jet.smul (3*48) (one.mul two))
      (Jet.smul (-1) ((one.mul one).mul one)))

theorem connected_residues :
    connected₂.c₀ = 0 ∧ 4*connected₂.c₁ = -21*(2*48*48) ∧
    connected₃.c₀ = 0 ∧ connected₃.c₁ = 0 ∧
    3*connected₃.c₂ = 55*(3*48*48*48) := by decide

/-- In the deletion recursion the nonzero terms through rank six have
k = 3,6. For k = 3 the exponent starts with a x + (b/2) x² + c x³.
Here u = i/j and c = (−165 j + 9 i)/j. The common multiplier is 12j. -/
def deletion (a b c j : Int) : Int × Int × Int × Int :=
  (-12*j, -12*j*a, -6*j*(b+a*a), 27*j - 12*c - 6*j*a*b - 2*j*a*a*a)

theorem deletion_coefficients (i j : Int) :
    deletion (-9) 63 (-165*j+9*i) j =
    (-12*j, 12*j*9, -12*j*72, 3*2289*j-108*i) := by
  unfold deletion
  simp only [Prod.mk.injEq]
  grind

/-- Integrating the constant and linear terms amounts to their midpoint
value. This gives the stated shifts with denominator four at rank six. -/
theorem deletion_shifts :
    deletion (-9) 63 (-165*2+9) 2 =
    (-24, 24*9, -24*72, 6*2271) := by decide

end Residues

end MSW.Genus
