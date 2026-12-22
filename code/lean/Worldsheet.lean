import Std

/-!
# MSW charges and counting identities, Sections 2–4
Integer scalings used in individual lemmas are displayed explicitly.
The modular orbit data, wall inputs and geometric identifications are
external. The algebraic consequences are proved here.
-/

namespace MSW.Worldsheet


section Charges

def central (κ c r : Rat) := κ * r^3 + c*r
def reduced (K q₁ q₀ : Rat) := q₀ - q₁^2/(2*K)
def level (κ c r qhat : Rat) := central κ c r/24 - qhat

/-- K = κr, arbitrary integral flux shift n. -/
theorem flow (K q₁ q₀ n : Rat) (nz : K ≠ 0) :
    reduced K (q₁-n*K) (q₀-n*q₁+n*n*K/2) = reduced K q₁ q₀ := by
  unfold reduced
  grind

theorem threshold (κ c s k qhat : Rat) (hk : k ≠ 0) :
    level κ c s (qhat/k) =
    level κ c (k*s) qhat / k - κ*(k*s)^3/(24*k)*(1-1/k^2) := by
  unfold level central
  grind

/-- Clearing the positive denominator in the lower-level test. Here E and e
are the levels multiplied by 24. -/
theorem correction_test (κ s k E e : Int)
    (covering : E = k*e + κ*((k*s)^3-k*s^3)) (positive : 0 < k) :
    0 ≤ e ↔ κ*((k*s)^3-k*s^3) ≤ E := by
  constructor
  · intro h
    have := Int.mul_nonneg (Int.le_of_lt positive) h
    omega
  · intro h
    by_cases g : 0 ≤ e
    · exact g
    · have := Int.mul_pos positive (by omega : 0 < -e)
      rw [Int.mul_neg] at this
      omega

theorem lower_charge (K q₁ q₀ k : Rat) (hk : k ≠ 0) (hn : K ≠ 0) :
    reduced (K/k) (q₁/k) (q₀/k) = reduced K q₁ q₀ / k := by
  unfold reduced
  grind

/-- The shift from linear to quadratic normalization is always integral. -/
theorem even_quadratic (κ s : Int) : ∃ m : Int, κ*s*(s-1) = 2*m := by
  have h : s = 2*(s/2) ∨ s = 2*(s/2)+1 := by omega
  rcases h with h|h
  · exact ⟨κ*(s/2)*(s-1), by grind⟩
  · exact ⟨κ*s*(s/2), by grind⟩

/-- q = q₁ − κr/2 and r = ks. Integrality of the lower degree d'
is equivalent to divisibility of the shifted D2 charge. -/
theorem shifted_divisibility (κ s k q : Int) :
    (∃ d' : Int, 2*q = k*(κ*s*(s-1)-2*d')) ↔ k ∣ q := by
  obtain ⟨m,hm⟩ := even_quadratic κ s
  constructor
  · rintro ⟨d,hd⟩
    refine ⟨m-d, ?_⟩
    rw [hm] at hd; grind
  · rintro ⟨v,hv⟩
    refine ⟨m-v, ?_⟩
    rw [hm]; grind


theorem gcd_criterion (κ r q χ : Int) (k : Nat) :
    k ∣ Int.gcd (Int.gcd r q) χ ↔
      ∃ s d χ' : Int, r = k*s ∧ 2*q = k*(κ*s*(s-1)-2*d) ∧ χ = k*χ' := by
  constructor
  · intro h
    have g := Int.natCast_dvd_natCast.mp (Int.dvd_trans
      (Int.natCast_dvd_natCast.mpr h) (Int.gcd_dvd_left (Int.gcd r q) χ))
    obtain ⟨s,hs⟩ := Int.dvd_trans (Int.natCast_dvd_natCast.mpr g) (Int.gcd_dvd_left r q)
    obtain ⟨v,hv⟩ := Int.dvd_trans (Int.natCast_dvd_natCast.mpr h)
      (Int.gcd_dvd_right (Int.gcd r q) χ)
    obtain ⟨d,hd⟩ := (shifted_divisibility κ s k q).mpr
      (Int.dvd_trans (Int.natCast_dvd_natCast.mpr g) (Int.gcd_dvd_right r q))
    exact ⟨s,d,v,hs,hd,hv⟩
  · rintro ⟨s,d,v,hs,hd,hv⟩
    have hq := (shifted_divisibility κ s k q).mp ⟨d,hd⟩
    exact Int.dvd_gcd (Int.natCast_dvd_natCast.mpr
      (Int.dvd_gcd (show (k:Int) ∣ r from ⟨s,hs⟩) hq)) ⟨v,hv⟩

def divisors (n : Nat) : List Nat :=
  (List.range (n+1)).filter (fun k => 2 ≤ k && n%k == 0)

/-- Multicover transform along one primitive ray. Here n is the gcd. -/
def cover (f : Nat → Rat) (n : Nat) : Rat :=
  f n + ((divisors n).map fun k => f (n/k) / (k:Rat)^2).sum

theorem proper_divisor {n k : Nat} (h : k ∈ divisors n) :
    n/k < n ∧ k ∣ n := by
  simp [divisors] at h
  exact ⟨Nat.div_lt_self (by omega) (by omega), Nat.dvd_of_mod_eq_zero h.2.2⟩

theorem cover_injective {f g : Nat → Rat} (h : ∀ n, cover f n = cover g n) :
    ∀ n, f n = g n := by
  intro n
  induction n using Nat.strongRecOn with
  | ind n ih =>
    have hp : (divisors n).map (fun k => f (n/k) / (k:Rat)^2) =
        (divisors n).map (fun k => g (n/k) / (k:Rat)^2) := by
      apply List.map_congr_left
      intro k hk
      rw [ih _ (proper_divisor hk).1]
    have eq := h n
    unfold cover at eq
    rw [hp] at eq
    grind

/-- Iterative subtraction of proper covers. At step m the first m
indices have stabilized, on the image of the transform. -/
def invert (F : Nat → Rat) : Nat → Nat → Rat
  | 0 => fun _ => 0
  | m+1 => fun n => F n - ((divisors n).map fun k =>
      invert F m (n/k) / (k:Rat)^2).sum

theorem recovers (f : Nat → Rat) (m n : Nat) (bound : n < m) :
    invert (cover f) m n = f n := by
  induction m generalizing n with
  | zero => omega
  | succ m ih =>
    have prev : (divisors n).map (fun k => invert (cover f) m (n/k) / (k:Rat)^2) =
        (divisors n).map (fun k => f (n/k) / (k:Rat)^2) := by
      apply List.map_congr_left
      intro k hk
      have := (proper_divisor hk).1
      rw [ih _ (by omega)]
    simp only [invert,prev]
    unfold cover
    grind

theorem fourth_rank :
    cover (fun n => if n = 1 then 3 else if n = 2 then -6 else 82812) 4 =
      1324971/16 ∧
    cover (fun n => if n = 1 then 7 else -815310) 2 = -3261233/4 := by
  unfold cover
  rw [show divisors 4 = [2,4] by decide, show divisors 2 = [2] by decide]
  simp
  grind

end Charges

section Joining

def D (κ a b : Rat) := κ*a*b*(a+b)

/-- Relative charge after multiplying both sides by 2D. -/
theorem relative_charge (a b x y : Rat) :
    b*(a+b)*x^2 + a*(a+b)*y^2 =
      a*b*(x+y)^2 + (b*x-a*y)^2 := by grind

theorem shift_join (κ a b m μ : Rat) :
    let x := m + κ*a^2/2
    let q := μ + κ*(a+b)^2/2
    b*x-a*(q-x) = (a+b)*m-a*μ-D κ a b/2 ∧
    q-x-κ*b^2/2 = μ-m+κ*a*b := by
  dsimp [D]
  constructor <;> grind

theorem current (κ a b : Rat) :
    κ*(a*b^2+b*a^2) = D κ a b ∧ a*b + b*(-a) = 0 := by
  unfold D
  constructor <;> grind

theorem central_jump (κ c a b : Rat) :
    central κ c (a+b) - central κ c a - central κ c b = 3 * D κ a b := by
  unfold central D
  grind

/-- Arbitrary binary shapes for the sequence of joins. -/
inductive Tree
  | leaf
  | join : Tree → Tree → Tree

def Tree.size : Tree → Int
  | .leaf => 1
  | .join a b => a.size + b.size

/-- Sum of D/κ over all internal vertices. -/
def Tree.mass : Tree → Int
  | .leaf => 0
  | .join a b => a.mass+b.mass+a.size*b.size*(a.size+b.size)

theorem tree_weight (t : Tree) : 3*t.mass = t.size^3 - t.size := by
  induction t with
  | leaf => decide
  | join a b ia ib =>
    rw [Tree.size,Tree.mass]
    grind

/-- Stop at identical clusters of size s. Result is 24 times the
threshold in Section 2, with the factor κ removed. -/
theorem clustered (t : Tree) (s : Int) :
    3*t.mass*s^3 = (t.size*s)^3 - t.size*s^3 := by
  have := tree_weight t
  grind

/-- q is the sum of squares of the integral exceptional fluxes. -/
def q (z : List Int) := (z.map (fun x => x*x)).sum

theorem integer_min (z : List Int) :
    z.sum ≤ q z ∧ (z.sum = q z ↔ ∀ x ∈ z, x = 0 ∨ x = 1) := by
  induction z with
  | nil => simp [q]
  | cons x z ih =>
    have sq : x ≤ x*x := by
      by_cases h : x ≤ 0
      · have := Int.mul_nonneg (by omega : 0 ≤ -x) (by omega : 0 ≤ -x); grind
      · have := Int.mul_nonneg (by omega : 0 ≤ x) (by omega : 0 ≤ x-1); grind
    have eq : x = x*x ↔ x = 0 ∨ x = 1 := by
      constructor
      · intro h
        have : x*(x-1) = 0 := by grind
        rcases Int.mul_eq_zero.mp this with h|h <;> omega
      · rintro (rfl|rfl) <;> decide
    rw [List.sum_cons,show q (x::z) = x*x+q z by simp [q]]
    simp only [List.forall_mem_cons]
    grind

theorem min_attained (S D : Nat) (h : S ≤ D) :
    ∃ z : List Int, z.length = D ∧ z.sum = S ∧ q z = S := by
  have a : ∀ n : Nat, (List.replicate n (1:Int)).sum = n := by
    intro n
    induction n with
    | zero => decide
    | succ n ih => rw [List.replicate_succ, List.sum_cons, ih]; omega
  have b : ∀ n : Nat, (List.replicate n (0:Int)).sum = 0 := by
    intro n
    induction n with
    | zero => decide
    | succ n ih => rw [List.replicate_succ, List.sum_cons, ih]; omega
  have app : ∀ a b : List Int, (a ++ b).sum = a.sum + b.sum := by
    intro x y
    induction x with
    | nil => simp
    | cons _ _ ih => simp only [List.cons_append,List.sum_cons,ih]; omega
  refine ⟨List.replicate S 1 ++ List.replicate (D-S) 0,?_,?_,?_⟩
  · simp; omega
  · simp [app,a,b]
  · simp [q,List.map_replicate,app,a,b]

/-- Relative and complementary energies combine to D/8. -/
theorem join_energy (S D : Rat) (h : D ≠ 0) :
    (S-D/2)^2/(2*D) + S*(D-S)/(2*D) = D/8 := by grind

end Joining

section Variance

def dist (x : Int) (z : List Int) : Int := (z.map (fun y => (x-y)^2)).sum

def pairs : List Int → Int
  | [] => 0
  | x::z => dist x z + pairs z

theorem distance_formula (x : Int) (z : List Int) :
    dist x z = (z.length:Int)*x*x - 2*x*z.sum + q z := by
  induction z with
  | nil => simp [dist,q]
  | cons y z ih =>
    unfold dist q at *
    simp only [List.length_cons,List.map_cons,List.sum_cons]
    grind

theorem variance_formula (z : List Int) :
    pairs z = (z.length:Int)*q z - z.sum^2 := by
  induction z with
  | nil => decide
  | cons x z ih =>
    rw [pairs, distance_formula, ih, List.length_cons,List.sum_cons,
      show q (x::z) = x*x+q z by simp [q]]
    grind

/-- Scaled decreasing slopes. A step D represents one unit. -/
inductive Chain (D : Int) : List Int → Prop
  | nil : Chain D []
  | single {x : Int} : Chain D [x]
  | step {x y : Int} {z : List Int} :
      y ≤ x → x ≤ y + D → Chain D (y::z) → Chain D (x::y::z)

def squareSum (n : Int) := n*(n+1)*(2*n+1)

theorem dist_bound (D x y k : Int) (z : List Int)
    (hd : 0 ≤ D) (hx : y ≤ x) (hk : x-y ≤ k*D) (hc : Chain D (y::z)) :
    6*dist x (y::z) ≤ (squareSum (k+z.length) - squareSum (k-1))*D^2 := by
  have quad : (x-y)^2 ≤ k^2*D^2 := by
    have := Int.mul_nonneg (by omega : 0 ≤ k*D-(x-y)) (by omega : 0 ≤ k*D+(x-y))
    grind
  induction z generalizing y k with
  | nil =>
    simp [dist]
    unfold squareSum
    grind
  | cons u z ih =>
    cases hc with
    | step hu hu' chain =>
      have ih' := ih u (k+1) (by omega) (by grind) chain
      have q' : (x-u)^2 ≤ (k+1)^2*D^2 := by
        have := Int.mul_nonneg (show 0 ≤ (k+1)*D-(x-u) by grind)
          (show 0 ≤ (k+1)*D+(x-u) by grind)
        grind
      have bound := ih' q'
      rw [show dist x (y::u::z) = (x-y)^2+dist x (u::z) by simp [dist],
        List.length_cons]
      unfold squareSum at *
      grind

/-- The within-block bound N·V(N), after clearing 12 and the
common denominator of all slopes. -/
theorem chain_bound {D : Int} (hd : 0 ≤ D) {z : List Int} (hc : Chain D z) :
    12*pairs z ≤ (z.length:Int)*((z.length:Int)^3-z.length)*D^2 := by
  induction hc with
  | nil => simp [pairs]
  | single => simp [pairs,dist]
  | @step x y z h₁ h₂ chain ih =>
    have b := dist_bound D x y 1 z hd h₁ (by grind) chain
    unfold squareSum at b
    rw [pairs]
    simp only [List.length_cons] at *
    grind

/-- Minimum projected norm. The combined left-hand side is 8D times
the join energy for S = sum z and D = length z. -/
theorem least_norm (z : List Int) (nz : 0 < z.length) :
    let S := z.sum
    let N := (z.length:Int)
    N^2 ≤ (2*S-N)^2 + 4*pairs z ∧
    ((2*S-N)^2 + 4*pairs z = N^2 ↔ ∀ x ∈ z, x = 0 ∨ x = 1) := by
  dsimp
  obtain ⟨hq,he⟩ := integer_min z
  rw [variance_formula]
  have identity : (2*z.sum-(z.length:Int))^2 +
      4*((z.length:Int)*q z - z.sum^2) =
      (z.length:Int)^2 + 4*(z.length:Int)*(q z-z.sum) := by grind
  rw [identity, ← he]
  have pos : 0 < 4*(z.length:Int) := by omega
  have := Int.mul_nonneg (Int.le_of_lt pos) (by omega : 0 ≤ q z-z.sum)
  refine ⟨by omega, ⟨?_,?_⟩⟩
  · intro e
    have h : 4*(z.length:Int)*(q z-z.sum) = 0 := by omega
    rcases Int.mul_eq_zero.mp h with h|h <;> omega
  · intro e
    rw [e]
    grind

theorem translate (z : List Int) (c : Int) :
    (z.map (·+c)).sum = z.sum + (z.length:Int)*c ∧
    pairs (z.map (·+c)) = pairs z := by
  induction z with
  | nil => simp [pairs]
  | cons x z ih =>
    have inv : dist (x+c) (z.map (·+c)) = dist x z := by
      unfold dist
      rw [List.map_map]
      congr 1
      apply List.map_congr_left
      intro y _
      simp only [Function.comp_apply]
      grind
    rw [List.map_cons,List.sum_cons,List.sum_cons,List.length_cons,pairs,pairs,inv,ih.1,ih.2]
    grind

theorem centered (x : Int) (z : List Int) (mean : (z.length:Int)*x = z.sum) :
    (z.length:Int)*dist x z = pairs z := by
  rw [distance_formula,variance_formula]
  grind

/-- Rank one, two blocks, energy at most one. -/
theorem rank_one_gap (u v : Int) (deg : u+v = -5)
    (ord : v ≤ u) (bounded : u-v ≤ 5)
    (energy : 25-(u-v)^2 ≤ 8) : u = 0 ∧ v = -5 := by
  by_cases e : u-v = 5
  · omega
  · have : 0 ≤ (4-(u-v))*(4+(u-v)) := Int.mul_nonneg (by omega) (by omega)
    have iden : (4-(u-v))*(4+(u-v)) = 16 - (u-v)^2 := by grind
    omega

end Variance

section Flux

theorem perpendicular (K r d vSq p c : Rat) (h : K ≠ 0) :
    let q₁ := r*K/2-d
    let q₀ := c/24 + (vSq-r*d+r^2*K/4)/2 - p
    c/24 - reduced K q₁ q₀ = p - (vSq-d^2/K)/2 := by
  dsimp [reduced]
  grind

theorem slope (a b Qa Qb : Rat) :
    -(a+b)*Qa + a*(Qa+Qb) = -(b*Qa-a*Qb) := by grind

theorem defect_level (m χ r K d p : Rat) :
    m-(χ-p)-r*d/2+d^2/(2*K) = (m-χ-r*d/2+d^2/(2*K)) + p := by grind

theorem first_slope (w n m deg dm dp p : Rat)
    (image : dp = 2*deg-dm-w*p)
    (upper : dp ≤ m*(n+p)) (lower : dm ≤ m*(n-p)) (size : p ≤ n)
    (weight : 0 ≤ w) :
    2*deg ≤ (2*m+w)*n := by
  have : 0 ≤ w*(n-p) := by
    apply Rat.mul_nonneg weight
    grind
  grind

theorem section_test (K r s d : Int) (hK : 0 < K)
    (window : 2*d < K) (small : s ≤ r)
    (stability : K*(r-s) ≤ 2*d) : s = r := by
  by_cases e : s = r
  · assumption
  · have := Int.mul_nonneg (by omega : 0 ≤ K) (by omega : 0 ≤ r-s-1)
    grind

end Flux

section Modular

/-- Orbit character after compactification. -/
theorem orbits (ξ : Rat) :
    (2*ξ^4-2560*ξ) + (ξ^4-992*ξ) - 8*ξ = 3*ξ^4-3560*ξ := by grind

theorem primitive_numerator (E₄ E₆ Δ : Rat) (disc : 1728*Δ = E₄^3-E₆^2) :
    3*E₄^4-3560*E₄*Δ = (203*E₄^4+445*E₄*E₆^2)/216 := by grind

theorem trace_match :
    3*4*(248:Int)-3560 = -584 ∧
    3*4*(248:Int)-3560+3*3 = 2*(-288:Int)+1 ∧
    2*(-288:Int)+1 = -575 ∧ (40995:Int)+230960 = 271955 := by decide

def vacuum (x y : Rat) := x/12 + 29*y/160
def excited (x y : Rat) := -301*x/12 + 2315*y/32

theorem determinant :
    (1:Rat)/12*(2315/32) - 29/160*(-301/12) = 423/40 := by grind

/-- Invert both current measurements for any pair of polar indices. -/
theorem inverse_response (x y p q : Rat) :
    (vacuum x y = p ∧ excited x y = q) ↔
    (423*x = 40*(2315*p/32 - 29*q/160) ∧
     423*y = 40*(301*p/12 + q/12)) := by
  unfold vacuum excited
  grind

theorem compact_response (x y : Rat) :
    (vacuum x y = 3 ∧ excited x y = -575) ↔
    (x = 12850/423 ∧ y = 3280/1269) := by
  rw [inverse_response]
  grind

/-- The formula applies coefficient by coefficient whenever the numerator
is a linear combination of the two measured series. -/
theorem reconstruction (B₁₁ B₀₂ H : Nat → Rat) (x y : Rat)
    (span : ∀ n, H n = x*B₁₁ n + y*B₀₂ n)
    (b₀ : B₁₁ 0 = 1/12) (c₀ : B₀₂ 0 = 29/160)
    (b₁ : B₁₁ 1 = -301/12) (c₁ : B₀₂ 1 = 2315/32)
    (p₀ : H 0 = 3) (p₁ : H 1 = -575) :
    ∀ n, H n = (12850/423)*B₁₁ n + (3280/1269)*B₀₂ n := by
  rw [span,b₀,c₀] at p₀
  rw [span,b₁,c₁] at p₁
  have polar : vacuum x y = 3 ∧ excited x y = -575 := by
    unfold vacuum excited
    grind
  obtain ⟨rfl,rfl⟩ := (compact_response x y).mp polar
  exact span

/-- Cancellation of the zero-mode factors for the two intervals. After
extracting (1−t)⁻⁴ their regular numerator and denominator are N and M. -/
def N (t : Rat) := t^2*(1+t^2)*(1+t^3)
def M (t : Rat) := (1+t)^3*(1+t+t^2)

theorem zero_modes (t : Rat) :
    t^2*(1-t^4)*(1-t^6) * ((1-t)^4*M t) =
    (1-t^2)^4*(1-t^3)^2 * N t := by
  unfold N M
  grind

theorem zero_mode_residue : N 1 = 4 ∧ M 1 = 24 ∧ N 1 / M 1 = 1/6 := by
  unfold N M
  grind

end Modular

section Curves

theorem empty_pair (Q j e : Int) (half : 2*e < Q-1) (low : 0 ≤ e)
    (strip : j < Q-2) (bound : e*(Q-1-e) ≤ j) : e = 0 := by
  by_cases h : e = 0
  · assumption
  have := Int.mul_nonneg (show 0 ≤ e-1 by omega) (show 0 ≤ Q-2-e by omega)
  have : (e-1)*(Q-2-e) = e*(Q-1-e)-(Q-2) := by grind
  omega

def cross : List Int → Int
  | [] => 0
  | a::as => a*as.sum + cross as

theorem positive_cross (xs : List Int) (h : ∀ a ∈ xs, 1 ≤ a) :
    0 ≤ xs.sum ∧ 0 ≤ cross xs := by
  induction xs with
  | nil => decide
  | cons x xs ih =>
    obtain ⟨hx,hxs⟩ := List.forall_mem_cons.mp h
    obtain ⟨hs,hc⟩ := ih hxs
    have := Int.mul_nonneg (show 0 ≤ x by omega) hs
    rw [List.sum_cons,cross]
    omega

theorem splitting_loss (xs : List Int) (h : ∀ a ∈ xs, 1 ≤ a)
    (two : 2 ≤ xs.length) : xs.sum-1 ≤ cross xs := by
  match xs with
  | [] | [_] => simp at two
  | a::b::ys =>
    obtain ⟨ha,hs⟩ := List.forall_mem_cons.mp h
    have hb := (List.forall_mem_cons.mp hs).1
    have hn := (positive_cross _ (List.forall_mem_cons.mp hs).2).1
    have hc := (positive_cross _ hs).2
    let S := (b::ys).sum
    have ht : 1 ≤ S := by unfold S; rw [List.sum_cons]; omega
    have := Int.mul_nonneg (show 0 ≤ a-1 by omega) (show 0 ≤ S-1 by omega)
    have iden : (a-1)*(S-1) = a*S-a-S+1 := by grind
    rw [List.sum_cons,cross]
    change a+S-1 ≤ a*S+cross (b::ys)
    omega

def choose : Nat → Nat → Int
  | _, 0 => 1
  | 0, _+1 => 0
  | n+1, k+1 => choose n k + choose n (k+1)

/-- The contribution of previously determined GV invariants. Index a
denotes genus L+1−a. -/
def prior (L j : Nat) (G : Nat → Int) :=
  ((List.range j).map fun a => choose (2*(L-a)) (j-a)*G a).sum

def gvToPT (L : Nat) (G : Nat → Int) (j : Nat) := prior L j G + G j

theorem triangular_form (L j : Nat) (G : Nat → Int) :
    gvToPT L G j =
    ((List.range (j+1)).map fun a => choose (2*(L-a)) (j-a)*G a).sum := by
  rw [List.range_succ,List.map_append]
  have app : ∀ xs : List Int, (xs ++ [choose (2*(L-j)) (j-j)*G j]).sum =
      xs.sum + G j := by
    intro xs
    induction xs with
    | nil => simp [choose]
    | cons _ _ ih => rw [List.cons_append,List.sum_cons,ih,List.sum_cons]; omega
  simp only [List.map_cons,List.map_nil]
  rw [app]
  rfl

/-- Triangular uniqueness on any valid initial interval. -/
theorem gv_unique (L N : Nat) (F G : Nat → Int)
    (h : ∀ j < N, gvToPT L F j = gvToPT L G j) :
    ∀ j < N, F j = G j := by
  intro j
  induction j using Nat.strongRecOn with
  | ind j ih =>
    intro bound
    have earlier : prior L j F = prior L j G := by
      unfold prior
      congr 1
      apply List.map_congr_left
      intro a ha
      have lt := List.mem_range.mp ha
      rw [ih a lt (by omega)]
    have now := h j bound
    unfold gvToPT at now
    omega

/-- The degree-five example uses the wall formula evaluated with
the three coefficients in the manuscript. -/
def degreeFive (a : Nat) : Int :=
  match a with
  | 0 => 39
  | 1 => 5730
  | _ => 2814100

theorem degree_five :
    gvToPT 15 degreeFive 0 = 13*3 ∧
    gvToPT 15 degreeFive 1 = -12*(-575) ∧
    gvToPT 15 degreeFive 2 = 11*271955 := by decide

end Curves

section HarmonicFields

theorem chirality (κ r c m : Rat) (rr : 12*m = 2*κ*r^3 + c*r) :
    let n := m-1
    let ell := 8*n+9-κ*r^3
    3+4*n+ell = central κ c r ∧ 6*m = κ*r^3+c*r/2 := by
  dsimp [central]
  grind

def linearSum (x : Int) : Nat → Int
  | 0 => 0
  | n+1 => linearSum x n + (x-2*n)

def quadraticSum (x : Int) : Nat → Int
  | 0 => 0
  | n+1 => quadraticSum x n + (x-2*n)^2

theorem linear_sum (x : Int) (n : Nat) :
    linearSum x n = (n:Int)*(x-n+1) := by
  induction n with
  | zero => simp [linearSum]
  | succ n ih => rw [linearSum,ih]; grind

theorem quadratic_sum (x : Int) (n : Nat) :
    3 * quadraticSum x n =
    (n:Int)*(3*x*x - 6*x*(n-1:Int) + 2*(n-1:Int)*(2*n-1:Int)) := by
  induction n with
  | zero => simp [quadraticSum]
  | succ n ih => rw [quadraticSum]; grind

/-- Orthogonality to the diagonal current and three times the norm of 2ρ. -/
theorem weyl (r : Nat) :
    linearSum ((r:Int)-1) r = 0 ∧
    3*quadraticSum ((r:Int)-1) r = (r:Int)^3-r := by
  rw [linear_sum,quadratic_sum]
  constructor <;> grind

/-- The two projected sheets have centered shifts twice the actual
slopes. The left side is twelve times the unfluxed variance. -/
theorem unfluxed (r : Nat) (w : Int) :
    3*(quadraticSum ((r:Int)-1+w) r + quadraticSum ((r:Int)-1-w) r) =
      2*((r:Int)^3-r)+6*w^2*r := by
  rw [Int.mul_add,quadratic_sum,quadratic_sum]
  grind

end HarmonicFields

end MSW.Worldsheet
