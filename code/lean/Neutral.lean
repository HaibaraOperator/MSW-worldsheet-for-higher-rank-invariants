import Std

/-!
# Sections 7 and 8.1–8.3. The neutral sector

The input from geometry is specified explicitly. The sign on an intersection
is never inferred from the ordinary Euler characteristic.
-/
namespace MSW.Neutral

def sign (a : Int) : Int := if a % 2 = 0 then 1 else -1

theorem signs (m j : Int) : sign (m-j-1) * sign j = sign (m-1) := by
  unfold sign
  split <;> split <;> split <;> first | omega | decide

/-- Degree j after multiplying a series by (1-t^k)^b. -/
def factor (k : Nat) (f : Nat → Int) : Nat → Nat → Int
  | 0, j => f j
  | b+1, j => if j < k then f j else factor k f b j - factor k f b (j-k)

/-- Product through k. The exponent is -k e_X with e_X = -288. -/
def product : Nat → Nat → Int
  | 0, j => if j = 0 then 1 else 0
  | k+1, j => factor (k+1) (product k) (288*(k+1)) j

def p (j : Nat) : Int := product j j

theorem factorBelow {k j : Nat} (f : Nat → Int) (b : Nat) (h : j < k) :
    factor k f b j = f j := by
  cases b with
  | zero => rfl
  | succ n => simp [factor,h]

/-- Finite truncation suffices at every grade. -/
theorem truncate {j k : Nat} (h : j ≤ k) : product k j = p j := by
  induction k with
  | zero =>
    have : j = 0 := by omega
    subst j
    rfl
  | succ k ih =>
    by_cases eq : j = k+1
    · subst j
      rfl
    · rw [product, factorBelow _ _ (by omega)]
      exact ih (by omega)

theorem constant : p 0 = 1 := by decide

private theorem firstPower (b : Nat) :
    factor 1 (product 0) b 1 = -(b : Int) := by
  induction b with
  | zero => decide
  | succ b ih =>
    rw [factor, if_neg (by decide), ih, factorBelow _ _ (by decide)]
    have he : product 0 (1-1) = 1 := rfl
    rw [he]
    omega

theorem linear : p 1 = -288 := firstPower 288

private theorem secondPower (b : Nat) :
    2 * factor 1 (product 0) b 2 = (b : Int) * (b-1 : Int) := by
  induction b with
  | zero => decide
  | succ b ih =>
    rw [factor, if_neg (by decide)]
    change 2 * (factor 1 (product 0) b 2 - factor 1 (product 0) b 1) = _
    rw [firstPower, Int.natCast_succ]
    grind

private theorem secondFactor (b : Nat) :
    factor 2 (product 1) b 2 = product 1 2 - (b : Int) := by
  induction b with
  | zero => simp [factor]
  | succ b ih =>
    rw [factor, if_neg (by decide), ih, factorBelow _ _ (by decide)]
    have he : product 1 (2-2) = 1 := truncate (j:=0) (k:=1) (by decide)
    rw [he]
    omega

theorem quadratic : p 2 = 40752 := by
  have h : 2 * product 1 2 = (288:Int)*(288-1) := secondPower 288
  change factor 2 (product 1) 576 2 = _
  rw [secondFactor]
  omega

def cost (r x ec eu ell q : Int) := x*(r-1-x) + ec + eu + ell + q

/-- The two genus deficits, relative colength and point length are nonnegative.
The small-degree and degree-one inputs are supplied by geometry. -/
structure Hull (r j : Int) where
  x : Int
  ec : Int
  eu : Int
  ell : Int
  q : Int
  small : 0 ≤ x ∧ x ≤ 4
  positive : 0 ≤ ec ∧ 0 ≤ eu ∧ 0 ≤ ell ∧ 0 ≤ q
  empty : x = 0 → ec = 0 ∧ eu = 0 ∧ ell = 0
  pencil : x = 1 → ec = 0 ∧ eu = 0
  energy : j = cost r x ec eu ell q

/-- r ≥ 7. In the transition ranks the input may come from the normalized dual. -/
theorem hullCases {r j : Int} (hr : 7 ≤ r) (hj : j ≤ r-1) (c : Hull r j) :
    (c.x = 0 ∧ c.q = j ∧ c.ell = 0) ∨
    (c.x = 1 ∧ c.ec = 0 ∧ c.eu = 0 ∧
     ((j = r-2 ∧ c.ell = 0 ∧ c.q = 0) ∨
      (j = r-1 ∧ ((c.ell = 0 ∧ c.q = 1) ∨ (c.ell = 1 ∧ c.q = 0))))) := by
  have h := c.energy
  unfold cost at h
  have a := c.small
  have b := c.positive
  have casesX : c.x = 0 ∨ c.x = 1 ∨ c.x = 2 ∨ c.x = 3 ∨ c.x = 4 := by omega
  rcases casesX with x | x | x | x | x
  · have := c.empty x
    rw [x] at h
    omega
  · have := c.pencil x
    rw [x] at h
    omega
  · rw [x] at h
    omega
  · rw [x] at h
    omega
  · rw [x] at h
    omega

/-- Reduction for the short ranks and the two-ideal argument thereafter. -/
theorem below {r j : Int} (hr : 3 ≤ r) (hj : j < r-2) (c : Hull r j)
    (short : 3 ≤ r → r ≤ 6 → c.x = 0) : c.x = 0 ∧ c.q = j := by
  by_cases small : r ≤ 6
  · have a := short hr small
    have b := c.empty a
    have h := c.energy
    unfold cost at h
    rw [a] at h
    omega
  · have h := hullCases (by omega) (by omega) c
    omega

/-- A lower-level term at divisor k ≥ 2 would require 24 j k² ≥ r³(k²-1). -/
theorem noMulticover {r j k : Int} (hr : 3 ≤ r) (hj : j < r-2) (hk : 2 ≤ k)
    (occ : r^3*(k*k-1) ≤ 24*j*(k*k)) : False := by
  have z : 32*j < r^3 := by
    by_cases small : r = 3
    · subst r
      have he : (3:Int)^3 = 27 := by decide
      omega
    have a := Int.mul_nonneg (show 0 ≤ r-4 by omega)
      (show 0 ≤ r-4 by omega)
    have b := Int.mul_nonneg a (show 0 ≤ r+8 by omega)
    have e : (r-4)*(r-4)*(r+8) = r^3-48*r+128 := by grind
    omega
  have kp : 0 < k := by omega
  have ks := Int.mul_pos kp kp
  have kk := Int.mul_le_mul hk hk (by decide) (by omega)
  have rp : 0 < r := by omega
  have r3 := Int.mul_pos (Int.mul_pos rp rp) rp
  have id : r*r*r = r^3 := by grind
  have l := Int.mul_lt_mul_of_pos_right z ks
  have p := Int.mul_nonneg (show 0 ≤ r^3 by omega) (show 0 ≤ k*k-4 by omega)
  have a : r^3*(k*k-4) = 4*(r^3*(k*k-1))-3*(r^3*(k*k)) := by grind
  have b : 3*(32*j*(k*k)) = 4*(24*j*(k*k)) := by grind
  omega

def incidence (m j weightedBase : Int) :=
  sign (m-j-1) * (m-j) * weightedBase

/-- Conditional form of Theorem 8.1. Inputs are the incidence
description for the trivial hull, the weighted Hilbert identity, and the
divisibility/occupied-level test of Section 2.5. -/
theorem neutral {r m integral hilbert : Int} {rational : Rat} {j : Nat}
    (hr : 3 ≤ r) (hj : (j:Int) < r-2) (c : Hull r j)
    (short : 3 ≤ r → r ≤ 6 → c.x = 0)
    (bundle : c.x = 0 → c.q = j → rational = (incidence m j hilbert : Rat))
    (bf : hilbert = sign j * p j)
    (cover : rational ≠ (integral : Rat) →
      ∃ k : Int, 2 ≤ k ∧ r^3*(k*k-1) ≤ 24*(j:Int)*(k*k)) :
    (integral : Rat) = rational ∧
    rational = ((sign (m-1)*(m-(j:Int))*p j : Int) : Rat) := by
  obtain ⟨x,q⟩ := below hr hj c short
  constructor
  · by_cases eq : rational = (integral : Rat)
    · exact eq.symm
    · obtain ⟨k,hk,occ⟩ := cover eq
      exact (noMulticover hr hj hk occ).elim
  · rw [bundle x q, bf]
    unfold incidence
    rw [← signs m j]
    congr 1
    grind

section Duality
variable {A K : Type} [Lean.Grind.CommRing A] [Lean.Grind.CommRing K]

/-- An ideal killed by a functional is a quotient through which it factors.
Minimality rules out all such nonzero ideals. -/
def Minimal (f : A → K) : Prop :=
  ∀ I : A → Prop, I 0 → (∀ a b, I a → I b → I (a-b)) →
    (∀ a b, I a → I (a*b)) → (∀ a, I a → f a = 0) → ∀ a, I a → a = 0

theorem perfect {f : A → K} (h : Minimal f) (z : f 0 = 0)
    (sub : ∀ a b, f (a-b) = f a - f b) (x : A)
    (rad : ∀ y, f (x*y) = 0) : x = 0 := by
  apply h (fun a => ∀ y, f (a*y) = 0) _ _ _ _ x rad
  · intro y
    rw [show (0:A)*y = 0 by grind, z]
  · intro a b ha hb y
    rw [show (a-b)*y = a*y-b*y by grind,sub,ha,hb]
    grind
  · intro a b ha y
    rw [show a*b*y = a*(b*y) by grind,ha]
  · intro a ha
    simpa only [show a*1 = a by grind] using ha 1

/-- Multiplication by a surviving linear form induces a nonzero relation. -/
theorem residual {f : A → K} (h : Minimal f) (z : f 0 = 0)
    (sub : ∀ a b, f (a-b) = f a - f b) (L : A) (nz : L ≠ 0)
    (lower : A → Prop) (kills : ∀ y, lower y → f (L*y) = 0) :
    ∃ g : A → K, (∃ y, g y ≠ 0) ∧ (∀ y, lower y → g y = 0) ∧
      (∀ a b, L*a = L*b → g a = g b) := by
  refine ⟨fun y => f (L*y), ?_, kills, fun _ _ e => congrArg f e⟩
  apply Classical.byContradiction
  intro n
  exact nz (perfect h z sub L (fun y => Classical.byContradiction (fun ne => n ⟨y,ne⟩)))
end Duality

/-- Data in the induction on the degree of evaluation, n = r-2.
A cut is a nonempty proper linear cut of the minimal failing scheme.
The fields for spans 2 and 3 are distinct geometric inputs. -/
structure MinimalFailure (n size : Int) where
  span : Int
  cut : Int → Prop
  pencil : Prop
  spanRange : 0 ≤ span ∧ span ≤ 3
  smallSpan : span ≤ 1 → pencil
  plane : span = 3 → ∃ k, cut k ∧ 2 ≤ k
  line : span = 2 → (∀ k, cut k → k = 1) → size-1 > n+2
  proper : ∀ k, cut k → 0 < k
  inductionBound : ∀ k, cut k → n-1 ≤ size-k
  residualCI : ∀ k, cut k → size-k = n-1 →
    ¬pencil → ∃ h, cut h ∧ n-1 ≤ h
  duality : pencil → ∃ length : Int, 0 ≤ length ∧ length = size-n

theorem separateMinimal {n size : Int} (hn : 5 ≤ n) (hs : size ≤ n+1)
    (z : MinimalFailure n size) :
    z.pencil ∧ (size = n ∨ size = n+1) := by
  have bound (k) (h : z.cut k) : k ≤ 2 := by
    have := z.inductionBound k h
    omega
  have onCurve : z.pencil := by
    apply Classical.byContradiction
    intro off
    have singleton (k) (h : z.cut k) : k = 1 := by
      have a := z.proper k h
      have b := z.inductionBound k h
      by_cases big : 2 ≤ k
      · obtain ⟨l,hc,hl⟩ := z.residualCI k h (by omega) off
        have := bound l hc
        omega
      · omega
    have sp := z.spanRange
    by_cases high : z.span = 3
    · obtain ⟨k,hk,h⟩ := z.plane high
      have := singleton k hk
      omega
    by_cases mid : z.span = 2
    · have := z.line mid singleton
      omega
    exact off (z.smallSpan (by omega))
  obtain ⟨l,hl,he⟩ := z.duality onCurve
  exact ⟨onCurve, by omega⟩

/-- For a nonminimal failure the proper minimal subscheme is one point shorter.
Defect one follows either from duality on the curve or from the unique line
through which every degenerate relation factors. -/
theorem separate {n size subsize defect : Int} (hn : 5 ≤ n) (hs : size ≤ n+1)
    (subscheme : subsize ≤ size) (z : MinimalFailure n subsize)
    (pos : 0 < defect) (onCurve : Prop) (isPerfect : Prop)
    (same : subsize = size → z.pencil → onCurve)
    (perf : isPerfect → onCurve)
    (dual : onCurve → defect ≤ 1)
    (factors : subsize = n → subsize < size → ¬isPerfect → defect ≤ 1) :
    n ≤ size ∧ (size = n → subsize = n ∧ onCurve) ∧
    (size = n+1 → onCurve ∨ subsize = n) ∧ defect = 1 := by
  obtain ⟨p,a⟩ := separateMinimal hn (by omega) z
  have h (e : subsize = size) := same e p
  by_cases c : onCurve
  · have := dual c
    exact ⟨by omega, fun _ => ⟨by omega,c⟩, fun _ => .inl c, by omega⟩
  · have ne : subsize ≠ size := fun e => c (h e)
    have := factors (by omega) (by omega) (fun e => c (perf e))
    exact ⟨by omega,fun _ => by omega,fun _ => .inr (by omega),by omega⟩

end MSW.Neutral
