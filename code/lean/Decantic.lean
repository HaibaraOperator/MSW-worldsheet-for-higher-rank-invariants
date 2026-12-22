import Std

/-!
# Numerical steps in the decantic argument (Appendix E)

All slope and character inequalities in E.1–E.3 are rational. Denominators
are cleared with positive factors. The rank and degree tests use integers.
The geometric steps producing the filtrations, Euler bounds and signs remain
outside this module. Each theorem lists the numerical inputs it uses.
-/

namespace MSW.Decantic

private theorem rsq {a b : Rat} (ha : 0 ≤ a) (hab : a ≤ b) : a*a ≤ b*b := by
  have := Rat.mul_nonneg (a := b-a) (b := b+a) (by grind) (by grind)
  grind

private theorem isq {a b : Int} (ha : 0 ≤ a) (hab : a ≤ b) : a*a ≤ b*b := by
  have := Int.mul_nonneg (a := b-a) (b := b+a) (by omega) (by omega)
  grind

/-! ## E.1. Two elementary modifications -/

/-- The five affine pieces of the continued threefold penalty on [0,1].
Including the reflected pieces avoids division or decimal constants. -/
def PenaltyX (x D : Rat) : Prop :=
  5*D ≤ 6*x ∧ 5*D ≤ 6*(1-x) ∧ 12*D ≤ 4+3*x ∧
  12*D ≤ 4+3*(1-x) ∧ 9*D ≤ 4 ∧
  (5*D = 6*x ∨ 5*D = 6*(1-x) ∨ 12*D = 4+3*x ∨
    12*D = 4+3*(1-x) ∨ 9*D = 4)

/-- Surface penalty on the half-interval. -/
def PenaltyS (x D : Rat) : Prop :=
  D ≤ 4*x ∧ 5*D ≤ 4 ∧ (D = 4*x ∨ 5*D = 4)

/-- Strict decrease of discriminant for the lower elementary transform.
A lower-band violation in particular has ν < x. -/
theorem lowerTransform {x h ν : Rat} (hh : 0 < h) (h1 : h ≤ 1)
    (hν : ν < x) :
    (x-h)^2 + h*(2*ν-1) < x^2 := by
  have := Rat.mul_pos hh (b := 2*x+1-h-2*ν) (by grind)
  grind

theorem upperTransform {x h ν : Rat} (hh : 0 < h) (h1 : h ≤ 1)
    (hν : x < ν) :
    (x+h)^2 - h*(2*ν+1) < x^2 := by
  have := Rat.mul_pos hh (b := 2*ν+1-h-2*x) (by grind)
  grind

/-- In the surface band, the two endpoints are in [-3,2]. -/
theorem surfaceBand {x D l h : Rat} (hx : 0 < x) (hx' : 2*x ≤ 1)
    (hs : PenaltyS x D) (hl : x*l = x-D) (hh : (1-x)*h = D) :
    -3 ≤ l ∧ h ≤ 2 := by
  obtain ⟨ha, hb, _⟩ := hs
  constructor
  · apply Rat.le_of_mul_le_mul_left _ hx
    grind
  · apply Rat.le_of_mul_le_mul_left (c := 1-x) _ (by grind)
    grind

/-- The chord estimate for the section count implies the surface bound.
Here z₂ is twice the normalized second Chern character. -/
theorem surfaceSections {x D z₂ : Rat} (hs : PenaltyS x D)
    (hRR : 6-x+z₂ ≤ 4 + (if D ≤ 3*x then 0 else 2*(D-3*x))) :
    z₂ ≤ x - 2*D := by
  unfold PenaltyS at hs
  split at hRR <;> grind

/-- The quadratic comparison used in passing from the surface to the threefold.
The second interval uses (4-9x)(69x-20) ≥ 0. -/
theorem threefoldQuadratic {x D : Rat} (hx : 0 ≤ x) (hx' : 9*x ≤ 4)
    (hp : PenaltyX x D) : 5*D*D ≤ 4*x*(1-x) := by
  obtain ⟨ha, _, hb, _, _, hc⟩ := hp
  have hd : 0 ≤ D := by grind
  rcases Rat.le_total (a := 57*x) (b := 20) with h | h
  · have := rsq (a := 5*D) (by grind) ha
    have := Rat.mul_nonneg hx (b := 5-14*x) (by grind)
    grind
  · have := rsq (a := 12*D) (by grind) hb
    have := Rat.mul_nonneg (a := 4-9*x) (b := 69*x-20) (by grind) (by grind)
    grind

/-- The two branches of the mean penalty in the low-slope band.
For h = D/(1-x), the second branch is mean ≥ 4x/(5h). -/
theorem lowMeanPenalty {x D h mean : Rat} (hx : 0 < x) (hx' : 9*x ≤ 4)
    (hp : PenaltyX x D) (hh : (1-x)*h = D)
    (hc : 4*x ≤ mean ∨ 4*x ≤ 5*h*mean) :
    D ≤ mean := by
  have hq := threefoldQuadratic (x := x) (by grind) hx' hp
  obtain ⟨_, _, _, _, _, _⟩ := hp
  rcases hc with h₁ | h₂
  · grind
  · have hD : 0 < D := by grind
    have hu := Rat.mul_le_mul_of_nonneg_left h₂ (c := 1-x) (by grind)
    have he : (1-x)*(5*h*mean) = 5*D*mean := by rw [← hh]; grind
    apply Rat.le_of_mul_le_mul_left _ hD
    grind

theorem highMeanPenalty {x D l h : Rat} (hx : 4 ≤ 9*x) (hx' : 2*x ≤ 1)
    (hp : PenaltyX x D) (hl : x*l = x-D) (hh : (1-x)*h = D) :
    D = 4*x*l + 4*(1-x)*(1-h) := by
  unfold PenaltyX at hp
  grind


/-- The surface and threefold penalties are symmetric lower envelopes
of affine functions with nonnegative intercept. -/
def Penalty (surface : Bool) (x D : Rat) : Prop :=
  if surface then
    D ≤ 4*x ∧ D ≤ 4*(1-x) ∧ 5*D ≤ 4 ∧
    (D = 4*x ∨ D = 4*(1-x) ∨ 5*D = 4)
  else PenaltyX x D

theorem reflectPenalty {b : Bool} {x D : Rat} (hp : Penalty b x D) :
    Penalty b (1-x) D := by
  cases b <;> simp [Penalty, PenaltyX] at * <;> grind

theorem penaltyFloor {b : Bool} {x D : Rat} (hx : 0 ≤ x) (hx' : 2*x ≤ 1)
    (hp : Penalty b x D) : x*(1-x) ≤ D := by
  have := Rat.mul_nonneg hx hx
  have := Rat.mul_nonneg (a := 1-2*x) (b := 1-2*x) (by grind) (by grind)
  cases b <;> simp [Penalty, PenaltyX] at hp <;> grind

/-- Monotonicity of penalty divided by the slope, without division. -/
theorem ratioPenalty {b : Bool} {x y D E : Rat} (hy : 0 ≤ y)
    (hxy : y ≤ x) (hp : Penalty b x D) (hq : Penalty b y E) :
    y*D ≤ x*E := by
  cases b with
  | false =>
    change PenaltyX x D at hp
    change PenaltyX y E at hq
    obtain ⟨a,c,e,f,g,_⟩ := hp
    have := Rat.mul_le_mul_of_nonneg_left a hy
    have := Rat.mul_le_mul_of_nonneg_left c hy
    have := Rat.mul_le_mul_of_nonneg_left e hy
    have := Rat.mul_le_mul_of_nonneg_left f hy
    have := Rat.mul_le_mul_of_nonneg_left g hy
    obtain ⟨_,_,_,_,_,u⟩ := hq
    rcases u with h | h | h | h | h <;>
      have := congrArg (fun t : Rat => x*t) h <;> grind
  | true =>
    simp [Penalty] at hp hq
    obtain ⟨a,c,e,_⟩ := hp
    have := Rat.mul_le_mul_of_nonneg_left a hy
    have := Rat.mul_le_mul_of_nonneg_left c hy
    have := Rat.mul_le_mul_of_nonneg_left e hy
    obtain ⟨_,_,_,u⟩ := hq
    rcases u with h | h | h <;>
      have := congrArg (fun t : Rat => x*t) h <;> grind

/-- A slope x with penalty D has left and right ratios R = D/x and
S = D/(1-x). Their sum is at least one. -/
theorem ratioSum {x D R S : Rat} (hx : 0 < x) (hx' : x < 1)
    (hd : x*(1-x) ≤ D) (hr : x*R = D) (hs : (1-x)*S = D) :
    1 ≤ R+S := by
  have ht := Rat.mul_pos hx (b := 1-x) (by grind)
  apply Rat.le_of_mul_le_mul_left _ ht
  have := congrArg (fun v : Rat => (1-x)*v) hr
  have := congrArg (fun v : Rat => x*v) hs
  grind

/-- Both line comparisons for arguments of the form y ≥ 0 or -y ≤ 0.
Here c is the ratio of the penalty at the interval endpoint. -/
theorem positiveLine {b : Bool} {x y D E c : Rat}
    (hx : 0 < x) (hy : 0 ≤ y) (hxy : y ≤ x)
    (hp : Penalty b x D) (hq : Penalty b y E) (hc : x*c = D) :
    y - 2*E ≤ y*(1-2*c) := by
  have := ratioPenalty hy hxy hp hq
  have := congrArg (fun v : Rat => y*v) hc
  apply Rat.le_of_mul_le_mul_left _ hx
  grind

theorem continuedLines {b : Bool} {x y D E R S : Rat}
    (hx : 0 < x) (hx' : 2*x ≤ 1)
    (hp : Penalty b x D) (hr : x*R = D) (hs : (1-x)*S = D)
    (hy : 0 ≤ y) (hq : Penalty b y E) :
    (y ≤ 1-x → y-2*E ≤ (-y)*(1-2*R)) ∧
    (y ≤ x → y-2*E+2*y+1 ≤ 1+y+2*y*S) := by
  have hf := penaltyFloor (by grind) hx' hp
  have hsum := ratioSum hx (by grind) hf hr hs
  have := Rat.mul_le_mul_of_nonneg_left hsum hy
  constructor
  · intro ht
    have := positiveLine (by grind) hy ht (reflectPenalty hp) hq hs
    grind
  · intro ht
    have := positiveLine hx hy ht hp hq hr
    grind


/-- If a transform is bounded by its supporting line, the slope violation
is impossible. Otherwise the corresponding discriminant decreases. -/
theorem lowerBand {x D z₂ h ν R : Rat}
    (hh : 0 < h) (hh' : h ≤ 1) (hr : x*R = D) (hl : 1-R ≤ x)
    (hz : x-2*D < z₂)
    (hd : z₂-h*(2*ν-1) ≤ (x-h)*(1-2*R) ∨ x^2 ≤ (x-h)^2 + h*(2*ν-1)) :
    1-R ≤ ν := by
  rcases Rat.le_total (a := 1-R) (b := ν) with hν | hν
  · exact hν
  · by_cases ht : ν < 1-R
    · have := Rat.mul_pos hh (b := 1-R-ν) (by grind)
      have := lowerTransform hh hh' (show ν < x by grind)
      grind
    · grind

theorem upperBand {x D z₂ h ν S : Rat}
    (hh : 0 < h) (hh' : h ≤ 1) (hs : (1-x)*S = D) (hu : x ≤ S)
    (hz : x-2*D < z₂)
    (hd : z₂+h*(2*ν+1) ≤ x+h+2*(x+h-1)*S ∨ x^2 ≤ (x+h)^2 - h*(2*ν+1)) :
    ν ≤ S := by
  by_cases ht : S < ν
  · have := Rat.mul_pos hh (b := ν-S) (by grind)
    have := upperTransform hh hh' (show x < ν by grind)
    grind
  · grind

theorem threefoldBand {x D l h : Rat} (hx : 0 < x) (hx' : 2*x ≤ 1)
    (hp : PenaltyX x D) (hl : x*l = x-D) (hh : (1-x)*h = D) :
    (9*x ≤ 4 → -1 ≤ 5*l ∧ l ≤ 0 ∧ 5*h ≤ 4) ∧
    (4 ≤ 9*x → 0 ≤ l ∧ 9*l ≤ 1 ∧ 4 ≤ 5*h ∧ 9*h ≤ 8) := by
  have hx₁ : 0 < 1-x := by grind
  unfold PenaltyX at hp
  constructor
  · intro h₁
    refine ⟨?_,?_,?_⟩
    · apply Rat.le_of_mul_le_mul_left _ hx; grind
    · apply Rat.le_of_mul_le_mul_left _ hx; grind
    · apply Rat.le_of_mul_le_mul_left _ hx₁; grind
  · intro h₂
    refine ⟨?_,?_,?_,?_⟩
    · apply Rat.le_of_mul_le_mul_left _ hx; grind
    · apply Rat.le_of_mul_le_mul_left _ hx; grind
    · apply Rat.le_of_mul_le_mul_left _ hx₁; grind
    · apply Rat.le_of_mul_le_mul_left _ hx₁; grind

/-- The low-band comparison with the two possible straight lines.
For negative u the continued penalty is E+u with E the reflected value. -/
theorem lowBandPoint {h u E : Rat} (hh' : 5*h ≤ 4)
    (hu : -1 ≤ 5*u) (hu' : u ≤ h)
    (hp : (0 ≤ u ∧ Penalty true u E) ∨ (u ≤ 0 ∧ Penalty true (-u) (E-u))) :
    (5*h ≤ 1 → 4*u ≤ E) ∧ (1 ≤ 5*h → 4*u ≤ 5*h*E) := by
  simp [Penalty] at hp
  have he : 0 ≤ E := by grind
  have h₁ : u ≤ 0 ∨ E = 4*u ∨ 5*E = 4 := by grind
  constructor
  · intro hs
    grind
  · intro hs
    have := Rat.mul_le_mul_of_nonneg_right hs he
    have h₂ : 5*E = 4 → 5*h*E = 4*h := by
      intro he'
      have := congrArg (fun v : Rat => h*v) he'
      grind
    grind


structure Factor where
  weight : Rat
  slope : Rat
  penalty : Rat

def avg (f : Factor → Rat) : List Factor → Rat
  | [] => 0
  | b :: bs => b.weight * f b + avg f bs

theorem meanLine (bs : List Factor) (k a c : Rat)
    (h : ∀ b ∈ bs, 0 ≤ b.weight ∧ a*b.slope + c ≤ k*b.penalty) :
    a * avg Factor.slope bs + c * avg (fun _ => 1) bs ≤ k * avg Factor.penalty bs := by
  induction bs with
  | nil => simp [avg]; grind
  | cons b bs ih =>
    obtain ⟨hw, hp⟩ := h b (by simp)
    have := Rat.mul_le_mul_of_nonneg_left hp hw
    have := ih (by intro t ht; exact h t (by simp [ht]))
    simp only [avg]
    grind

/-- Surface penalty dominates its endpoint chord in the upper band. -/
theorem highBandPoint {l h u E : Rat} (hl : 0 ≤ l) (hl' : 9*l ≤ 1) (hh : 4 ≤ 5*h)
    (hu : l ≤ u) (hu' : u ≤ h)
    (hp : (0 ≤ u ∧ Penalty true u E) ∨ (u ≤ 0 ∧ Penalty true (-u) (E-u))) :
    4*(1-h-l)*u + 4*l*(2*h-1) ≤ (h-l)*E := by
  simp [Penalty] at hp
  have h₁ := Rat.mul_nonneg (a := 2*h-1) (b := u-l) (by grind) (by grind)
  have h₂ := Rat.mul_nonneg (a := 1-2*l) (b := h-u) (by grind) (by grind)
  have h₃ := Rat.mul_nonneg (a := 1-5*l) (b := h-u) (by grind) (by grind)
  have h₄ := Rat.mul_nonneg (a := 5*h-4) (b := u-l) (by grind) (by grind)
  have hE : E = 4*u ∨ E = 4*(1-u) ∨ 5*E = 4 := by grind
  rcases hE with hE | hE | hE <;>
    have := congrArg (fun v : Rat => (h-l)*v) hE <;> grind

/-- A finite list of restriction factors with normalized weights and
mean slope x satisfies the threefold mean penalty estimate. -/
theorem threefoldMean (bs : List Factor) {x D l h : Rat}
    (hx : 0 < x) (hx' : 2*x ≤ 1) (hp : PenaltyX x D)
    (hl : x*l = x-D) (hh : (1-x)*h = D)
    (hw : avg (fun _ => 1) bs = 1) (hm : avg Factor.slope bs = x)
    (hb : ∀ b ∈ bs, 0 ≤ b.weight ∧ l ≤ b.slope ∧ b.slope ≤ h ∧
      ((0 ≤ b.slope ∧ Penalty true b.slope b.penalty) ∨
       (b.slope ≤ 0 ∧ Penalty true (-b.slope) (b.penalty-b.slope)))) :
    D ≤ avg Factor.penalty bs := by
  obtain ⟨hb₁,hb₂⟩ := threefoldBand hx hx' hp hl hh
  rcases Rat.le_total (a := 9*x) (b := 4) with h₀ | h₀
  · obtain ⟨hl',_,hh'⟩ := hb₁ h₀
    apply lowMeanPenalty hx h₀ hp hh
    rcases Rat.le_total (a := 5*h) (b := 1) with hc | hc
    · left
      have hs : ∀ b ∈ bs, 0 ≤ b.weight ∧ 4*b.slope + 0 ≤ 1*b.penalty := by
        intro b ht
        obtain ⟨hw',hu,hu',he⟩ := hb b ht
        have := (lowBandPoint hh' (by grind) hu' he).1 hc
        exact ⟨hw',by grind⟩
      have := meanLine bs 1 4 0 hs
      grind
    · right
      have hs : ∀ b ∈ bs, 0 ≤ b.weight ∧ 4*b.slope + 0 ≤ 5*h*b.penalty := by
        intro b ht
        obtain ⟨hw',hu,hu',he⟩ := hb b ht
        have := (lowBandPoint hh' (by grind) hu' he).2 hc
        exact ⟨hw',by grind⟩
      have := meanLine bs (5*h) 4 0 hs
      grind
  · obtain ⟨hl₀,hl₁,hh₀,_⟩ := hb₂ h₀
    have hs := meanLine bs (h-l) (4*(1-h-l)) (4*l*(2*h-1)) (by
      intro b ht
      obtain ⟨hw',hu,hu',he⟩ := hb b ht
      exact ⟨hw',highBandPoint hl₀ hl₁ hh₀ hu hu' he⟩)
    rw [hw, hm] at hs
    have hD := highMeanPenalty h₀ hx' hp hl hh
    have hline : 4*(1-h-l)*x + 4*l*(2*h-1) = (h-l)*D := by
      have := congrArg (fun v : Rat => (h-l)*v) hD
      have := congrArg (fun v : Rat => (1-h-l)*v) hl
      have := congrArg (fun v : Rat => (1-h-l)*v) hh
      grind
    apply Rat.le_of_mul_le_mul_left (c := h-l) _ (by grind)
    grind


/-- For a surface restriction, use Factor.penalty as the excess section
count above two. The cohomological estimates on the genus-two curve are
encoded in the last disjunction of hb. -/
theorem surfaceMean (bs : List Factor) {x D l h z₂ : Rat}
    (hx : 0 < x) (hx' : 2*x ≤ 1) (hp : PenaltyS x D)
    (hl : x*l = x-D) (hh : (1-x)*h = D)
    (hw : avg (fun _ => 1) bs = 1) (hm : avg Factor.slope bs = x)
    (hb : ∀ b ∈ bs, 0 ≤ b.weight ∧ l ≤ b.slope ∧ b.slope ≤ h ∧
      (b.penalty ≤ 0 ∨ b.penalty ≤ -2-b.slope))
    (hRR : 6-x+z₂ ≤ 4 + 2*avg Factor.penalty bs) :
    z₂ ≤ x-2*D := by
  apply surfaceSections hp
  have h₀ : 0 < h := by
    have hp' := hp
    unfold PenaltyS at hp'
    by_cases h' : h ≤ 0
    · have := Rat.mul_le_mul_of_nonneg_left h' (c := 1-x) (by grind)
      grind
    · grind
  split
  next hD =>
    have hl' : -2 ≤ l := by apply Rat.le_of_mul_le_mul_left _ hx; grind
    have hs := meanLine bs (-1) 0 0 (by
      intro b ht
      obtain ⟨hw',hu,_,he⟩ := hb b ht
      exact ⟨hw',by grind⟩)
    grind
  next hD =>
    have hl' : l < -2 := by
      by_cases ht : -2 ≤ l
      · have := Rat.mul_le_mul_of_nonneg_left ht (c := x) (by grind)
        grind
      · grind
    have hs := meanLine bs (l-h) (-2-l) (h*(2+l)) (by
      intro b ht
      obtain ⟨hw',hu,hu',he⟩ := hb b ht
      have he₁ := Rat.mul_nonneg (a := h-b.slope) (b := -2-l) (by grind) (by grind)
      have he₂ := Rat.mul_nonneg (a := b.slope-l) (b := h+2) (by grind) (by grind)
      refine ⟨hw',?_⟩
      rcases he with he | he <;>
        have := Rat.mul_le_mul_of_nonneg_left he (c := h-l) (by grind) <;> grind)
    rw [hw, hm] at hs
    have hc : avg Factor.penalty bs ≤ D-3*x := by
      apply Rat.le_of_mul_le_mul_left (c := h-l) _ (by grind)
      have h₁ : D-3*x = x*(-2-l) := by grind
      have h₂ : (h-l)*x = h-x := by grind
      rw [h₁, ← Rat.mul_assoc, h₂]
      grind
    grind


/-! ## E.2. Brill–Noether ranks and the numerical target -/

/-- Positive rank bound when the final quotient has slope u.
The alternative with u ≥ 1 needs no penalty input. -/
theorem positiveRank {a u t D : Rat} (hu : 0 < u) (hau : u*a ≤ 1)
    (ht : 0 ≤ t) (ht' : 2*t ≤ 1)
    (hp : 1 ≤ u ∨ (PenaltyX u D ∧ 2*t*u ≤ u-2*D)) :
    2*a ≤ 3-2*t := by
  have ht0 := Rat.mul_nonneg ht (b := u) (by grind)
  have ht1 := Rat.mul_le_mul_of_nonneg_right ht' (c := u) (by grind)
  apply Rat.le_of_mul_le_mul_left _ hu
  unfold PenaltyX at hp
  grind

/-- Negative rank bound with M at least both affine pieces. -/
theorem negativeRank {a u t D M : Rat} (hu : 0 < u) (hau : -1 ≤ u*a)
    (ht : 0 ≤ t) (ht' : 2*t ≤ 1)
    (hM₁ : 3+2*t ≤ 2*M) (hM₂ : 9+18*t ≤ 8*M)
    (hp : 1 ≤ u ∨ (PenaltyX u D ∧ 2*D ≤ u+2*t*u)) :
    -M ≤ a := by
  have ht0 := Rat.mul_nonneg ht (b := u) (by grind)
  have ht1 := Rat.mul_le_mul_of_nonneg_right ht' (c := u) (by grind)
  have hm := Rat.mul_le_mul_of_nonneg_right hM₁ (c := u) (by grind)
  have hn := Rat.mul_le_mul_of_nonneg_right hM₂ (c := u) (by grind)
  apply Rat.le_of_mul_le_mul_left _ hu
  unfold PenaltyX at hp
  grind

/-- Applying the bounds to the universal extension and evaluation kernel.
χ, h and k are normalized by the positive first character. -/
theorem brillNoetherTarget {χ a h k t M : Rat}
    (ht : 0 ≤ t) (ht' : 2*t ≤ 1) (ha : 2*a ≤ 3-2*t)
    (hU : -M ≤ a-h) (hV : 2*(a+k) ≤ 3-2*t) (hχ : χ ≤ h+k)
    (hM : 2*M = 3+2*t ∨ 8*M = 9+18*t) :
    12*χ ≤ 40 + 8*t*t - 6*a*t := by
  have hb := Rat.mul_le_mul_of_nonneg_right ha ht
  have h₁ : 0 ≤ (28*t-9)*(28*t-9) := by
    rcases Rat.le_total (a := 0) (b := 28*t-9) with h | h
    · exact Rat.mul_nonneg h h
    · have := Rat.mul_nonneg (a := 9-28*t) (b := 9-28*t) (by grind) (by grind)
      grind
  have h₂ := Rat.mul_nonneg (a := 1-2*t) (b := 17-14*t) (by grind) (by grind)
  grind

/-- Specialization of the rank-zero character inequality, clearing 6r. -/
theorem staticBound {r q c₃ : Rat} (hr : 0 < r)
    (hQ : 0 ≤ q*r*r - 6*r*(c₃-r/2)) : 6*c₃ ≤ r*(q+3) := by
  have h : 2*(r/2) = r := by grind
  have hq : q*r*r - 6*r*(c₃-r/2) = r*(r*(q+3)-6*c₃) := by grind
  apply Rat.le_of_mul_le_mul_left _ hr
  grind

/-! ## E.3. Numerical consequences of the map test -/

/-- qₛ is q star and q is the lower test point. The two equalities are
the charged character and the chosen energy ceiling. -/
theorem testContradiction {r E K q qₛ c₃ : Rat} (hr : 0 < r)
    (hc : 24*c₃ = r*r*r-24*E) (hk : 4*r*(qₛ+3) = r*r*r - 24*K)
    (hE : E ≤ K) (hq : q < qₛ) :
    ¬ (0 ≤ q*r*r - 6*r*(c₃-r/2)) := by
  intro h
  have := staticBound hr h
  have := Rat.mul_lt_mul_of_pos_left hq hr
  grind

/-- The two-ideal energy identity, including both genus deficits.
`E₂` and `E₀₂` are the energies multiplied by 2r. -/
theorem ladderEnergy (r x e pC pU ℓ E₂ E₀₂ εC εU : Rat)
    (hE : E₂ = r*r*(2*x+e)+e*e-2*r*(pC+pU-ℓ))
    (h₀ : E₀₂ = (r-1)*e*(r-e))
    (hc : 2*εC = x*(x+1)-2*pC)
    (hu : 2*εU = (x+e)*(x+e+1)-2*pU) :
    E₂ - E₀₂ = 2*r*(x*(r-e-x-1)+εC+εU+ℓ) := by
  grind


/-! ## E.4. Neutral reduction and the lift obstruction

Use U = 2ru, V = 2rv and Q = 4r²qₛ in the cleared map test.
The sum of the two distances is bounded by 2r².
-/

def neutralQ (r : Int) : Int := r*r*r*r - 36*r*r + 24*r

private theorem squareInt (a : Int) : 0 ≤ a*a := by
  by_cases h : 0 ≤ a
  · exact Int.mul_nonneg h h
  · have := Int.mul_nonneg (a := -a) (b := -a) (by omega) (by omega)
    grind

theorem neutralThreshold {r : Int} (hr : 10 ≤ r) :
    (r*r-2*r)*(r*r-2*r) < neutralQ r ∧
    r*r*r*r < 2*neutralQ r := by
  have hr₂ := isq (a := 10) (by decide) hr
  have := Int.mul_nonneg (a := r*r) (b := r-10) (by grind) (by omega)
  have := Int.mul_nonneg (a := r*r) (b := r*r-72) (by grind) (by grind)
  unfold neutralQ
  grind

/-- The two distance inequalities exclude higher rank of the auxiliary object. -/
theorem distanceRank {r k U V Q : Int} (hk : 1 ≤ k)
    (hU : 0 ≤ U) (hV : 0 ≤ V) (hs : U+V ≤ 2*r*r)
    (hu : k*Q ≤ U*U) (hv : k*Q ≤ V*V)
    (hg : r*r*r*r < 2*Q) : k = 1 := by
  have hq : 0 < Q := by have := squareInt (r*r); grind
  have hm : k*Q ≤ r*r*r*r := by
    by_cases h : U ≤ r*r
    · have := isq hU h
      grind
    · have := isq hV (show V ≤ r*r by grind)
      grind
  by_cases h : 2 ≤ k
  · have := Int.mul_le_mul_of_nonneg_right h (c := Q) (by omega)
    grind
  · omega

/-- The distance lattice at zero flux allows only the full support and zero twist.
The last bound is the first allowance from (Dcost). -/
theorem neutralMap {r k a s t U V x : Int}
    (hr : 10 ≤ r) (hk : 1 ≤ k) (hs : s ≤ r) (ht : 0 ≤ t)
    (hU : 0 ≤ U) (hV : 0 ≤ V)
    (hsum : U+V = 2*r*(s-t)) (ha : U = 2*r*a+k*r*r)
    (hu : k*neutralQ r ≤ U*U) (hv : k*neutralQ r ≤ V*V)
    (hx : 8*r*r*x ≤ U*U - neutralQ r) :
    k = 1 ∧ a = 0 ∧ t = 0 ∧ s = r ∧ U = r*r ∧ V = r*r ∧ x ≤ 4 := by
  obtain ⟨hg,hkq⟩ := neutralThreshold hr
  have hsum' : U+V ≤ 2*r*r := by
    have := Int.mul_le_mul_of_nonneg_left (show s-t ≤ r by omega) (c := 2*r) (by omega)
    grind
  have h1 := distanceRank hk hU hV hsum' hu hv hkq
  have h2 : r*r-2*r < U ∧ r*r-2*r < V := by
    constructor
    · by_cases h : U ≤ r*r-2*r
      · have := isq hU h
        grind
      · omega
    · by_cases h : V ≤ r*r-2*r
      · have := isq hV h
        grind
      · omega
  have h3 : a = 0 := by
    have l : -1 < a := by
      by_cases h : a ≤ -1
      · have := Int.mul_le_mul_of_nonneg_left h (c := 2*r) (by omega)
        grind
      · omega
    have h : a < 1 := by
      by_cases h : 1 ≤ a
      · have := Int.mul_le_mul_of_nonneg_left h (c := 2*r) (by omega)
        grind
      · omega
    omega
  have h4 : s-t = r := by
    by_cases h : s-t ≤ r-1
    · have := Int.mul_le_mul_of_nonneg_left h (c := 2*r) (by omega)
      grind
    · omega
  have hx' : x ≤ 4 := by
    by_cases h : 5 ≤ x
    · have hr₂ := squareInt r
      have := Int.mul_le_mul_of_nonneg_left h (c := 8*r*r) (by grind)
      have huu : U = r*r := by grind
      rw [huu] at hx
      unfold neutralQ at hx
      grind
    · omega
  have h5 : t = 0 ∧ s = r := by omega
  grind

/-- The large neutral rank cost also applies to the nine-brane exceptional lists. -/
theorem neutralCost {r x e₁ e₂ ℓ p : Int} (hr : 9 ≤ r)
    (hx : 0 ≤ x) (hx' : x ≤ 4) (h₁ : 0 ≤ e₁) (h₂ : 0 ≤ e₂)
    (hl : 0 ≤ ℓ) (hp : 0 ≤ p)
    (hE : x*(r-1-x)+e₁+e₂+ℓ+p ≤ r-1) :
    x = 0 ∨ (x = 1 ∧ e₁+e₂+ℓ+p ≤ 1) := by
  have : x = 0 ∨ x = 1 ∨ x = 2 ∨ x = 3 ∨ x = 4 := by omega
  grind

/-- A positive degree i below half of a costs at least a-1.
For i ≥ 2 the sharp lower bound is 2(a-2). -/
theorem liftCost {a i : Int} (hi : 1 ≤ i) (hm : 2*i < a) :
    a-1 ≤ i*(a-i) ∧ (i = 1 ∨ 2*(a-2) ≤ i*(a-i)) := by
  have := Int.mul_nonneg (a := i-1) (b := a-i-1) (by omega) (by omega)
  by_cases h : i = 1
  · grind
  · have := Int.mul_nonneg (a := i-2) (b := a-i-2) (by omega) (by omega)
    grind

theorem neutralLift {a i e e' : Int} (hi : 0 ≤ i)
    (hm : 2*i < a) (he : 0 ≤ e) (he' : 0 ≤ e')
    (hE : i*(a-i)+e+e' ≤ a) :
    i = 0 ∨ (i = 1 ∧ e+e' ≤ 1) := by
  by_cases h : i = 0
  · exact .inl h
  · have := liftCost (show 1 ≤ i by omega) hm
    omega

theorem sevenChargedLift {d i u : Int} (hd : 1 ≤ d) (hd' : d ≤ 3)
    (hi : 0 ≤ i) (hm : 2*i < 6-d)
    (hu : 0 ≤ u) (hμ : 7*u ≤ 21-6*d)
    (hE : u*(6-d-u)+i*(6-d-i) ≤ if d = 1 then 2 else 1) :
    u = 0 ∧ i = 0 := by
  have hu' : 2*u < 6-d := by omega
  have ub : u = 0 ∧ u*(6-d-u) = 0 ∨ 6-d-1 ≤ u*(6-d-u) := by
    by_cases h : u = 0
    · grind
    · exact .inr (liftCost (by omega : 1 ≤ u) hu').1
  have ib : i = 0 ∧ i*(6-d-i) = 0 ∨ 6-d-1 ≤ i*(6-d-i) := by
    by_cases h : i = 0
    · grind
    · exact .inr (liftCost (by omega : 1 ≤ i) hm).1
  split at hE <;> omega


/-! ## E.5. Uniform charged estimates -/

def depth (d : Int) := if d = 1 then (2 : Int) else 1

/-- 4r² q star at ceiling E₀(r,d)+p. -/
def chargedQ (r d p : Int) := r*r*r*r - 12*r*r - 12*d*(r-1)*(r-d) - 24*r*p

/-- The numerator of X₀ in units of 1/(8r²). -/
def allowanceX (r d p : Int) := (r*r-2*d)*(r*r-2*d) - chargedQ r d p

/-- The numerator of Y₀ in the same units. -/
def allowanceY (r d p : Int) := (r*r-2*r+2*d)*(r*r-2*r+2*d) - chargedQ r d p

theorem highRankQ {r d p : Int} (hr : 11 ≤ r) (hp : p ≤ 2) :
    r*r*r*r < 2 * chargedQ r d p := by
  have hr₂ := isq (a := 11) (by decide) hr
  have := Int.mul_le_mul_of_nonneg_left hp (c := r) (by omega)
  have := Int.mul_nonneg (squareInt (r-2*d)) (b := r-1) (by omega)
  have := Int.mul_nonneg (a := r-11) (b := r*r) (by omega) (by grind)
  have hb : 0 < r*r*r - 6*r*r - 18*r - 96 := by
    have := Int.mul_nonneg (a := r-11) (b := r) (by omega) (by omega)
    grind
  have := Int.mul_pos (a := r) (by omega) hb
  unfold chargedQ
  grind

theorem highRankGap {r d p : Int} (hr : 11 ≤ r) (hd : 1 ≤ d)
    (hd' : 2*d ≤ r) (hp : p ≤ 2) :
    (r*r-2*r-2*d)*(r*r-2*r-2*d) < chargedQ r d p := by
  have := Int.mul_le_mul_of_nonneg_left hp (c := r) (by omega)
  have := Int.mul_nonneg (squareInt (r-3*d)) (b := r) (by omega)
  have := Int.mul_nonneg (a := 2*r+8*d) (b := r-2*d) (by omega) (by omega)
  have := Int.mul_nonneg (a := r-11) (b := r) (by omega) (by omega)
  have hb : 0 < 8*r*r - 54*r - 144 := by grind
  have := Int.mul_pos (a := r) (by omega) hb
  unfold chargedQ
  grind

theorem highRankAllowance {r d p : Int} (hd : 1 ≤ d) (hd' : 2*d ≤ r)
    (hp : p ≤ 2) :
    3 * allowanceX r d p ≤ 36*r*r + 4*r*r*r + 144*r := by
  have := Int.mul_le_mul_of_nonneg_left hp (c := r) (by omega)
  have := Int.mul_nonneg (squareInt (r-3*d)) (b := r) (by omega)
  have := Int.mul_nonneg (a := d) (b := 3*r-4*d) (by omega) (by omega)
  unfold allowanceX chargedQ
  grind

/-- For r = 8, 9, 10 the finite test includes d = 1 at p = 2.
The two exceptional pairs are retained for the rank test below. -/
theorem transitionQ {r d : Int} (hr : 8 ≤ r) (hr' : r ≤ 10)
    (hd : 1 ≤ d) (hd' : 2*d ≤ r) :
    (r*r-2*r-2*d)*(r*r-2*r-2*d) < chargedQ r d (depth d) ∧
    (r*r*r*r < 2*chargedQ r d (depth d) ∨ (r = 8 ∧ (d = 3 ∨ d = 4))) ∧
    allowanceX r d (depth d) < 32*r*r ∧
    (allowanceX r d (depth d) < 24*r*r ∨
      (r = 9 ∧ d = 3) ∨ (r = 10 ∧ (d = 3 ∨ d = 4))) := by
  have hs : r = 8 ∨ r = 9 ∨ r = 10 := by omega
  have ht : d = 1 ∨ d = 2 ∨ d = 3 ∨ d = 4 ∨ d = 5 := by omega
  rcases hs with rfl | rfl | rfl <;>
    rcases ht with rfl | rfl | rfl | rfl | rfl <;>
    first | decide | omega

theorem gapEveryRank {r d : Int} (hr : 8 ≤ r) (hd : 1 ≤ d)
    (hd' : 2*d ≤ r) :
    (r*r-2*r-2*d)*(r*r-2*r-2*d) < chargedQ r d (depth d) := by
  by_cases h : r ≤ 10
  · exact (transitionQ hr h hd hd').1
  · exact highRankGap (by omega) hd hd' (by unfold depth; split <;> omega)

theorem allowanceYStrict {r d : Int} (hr : 8 ≤ r) (hd : 1 ≤ d)
    (hd' : 2*d ≤ r) :
    allowanceY r d (depth d) < 8*r*r*d := by
  have := gapEveryRank hr hd hd'
  have := Int.mul_nonneg (a := r) (b := d) (by omega) (by omega)
  unfold allowanceY
  grind

theorem chargedProduct {r d x : Int} (hr : 8 ≤ r) (hd : 1 ≤ d)
    (hd' : 2*d ≤ r) (hx : 1 ≤ x)
    (hu : 8*r*r*x ≤ allowanceX r d (depth d)) :
    depth d < x*(r-d-1-x) := by
  have hp : depth d ≤ 2 := by unfold depth; split <;> omega
  have hr₂ := isq (a := 8) (by decide) hr
  have hs : 1 ≤ r-d-1-x := by
    by_cases h : r ≤ 10
    · obtain ⟨_,_,h4,h3⟩ := transitionQ hr h hd hd'
      have h4x : x ≤ 3 := by
        by_cases h' : 4 ≤ x
        · have := Int.mul_le_mul_of_nonneg_left h' (c := 8*r*r) (by grind)
          grind
        · omega
      by_cases h' : x = 3
      · rw [h'] at hu
        have : 24*r*r ≤ allowanceX r d (depth d) := by grind
        omega
      · omega
    · have ht := highRankAllowance hd hd' hp
      have h₁ : 24*r*x ≤ 36*r + 4*r*r + 144 := by
        apply Int.le_of_mul_le_mul_left _ (show 0 < r by omega)
        grind
      have hx' : 6*x ≤ r+13 := by
        apply Int.le_of_mul_le_mul_left _ (show 0 < r by omega)
        grind
      omega
  by_cases h : x = 1
  · subst x
    unfold depth
    split <;> grind
  by_cases h' : x = 2
  · subst x
    unfold depth
    split <;> grind
  · have := Int.mul_le_mul_of_nonneg_left hs (c := x) (by omega)
    grind


private theorem middleEight {k U V a d : Int} (hk : 1 ≤ k)
    (hd : d = 3 ∨ d = 4) (hu : 0 ≤ U) (hv : 0 ≤ V)
    (hs : U+V ≤ 128) (hgrid : ∃ n : Int, U+V = 16*n) (ha : U = 16*a+k*(64-2*d))
    (hU : k*chargedQ 8 d (depth d) ≤ U*U)
    (hV : k*chargedQ 8 d (depth d) ≤ V*V) :
    k = 1 ∨ (d = 4 ∧ k = 2 ∧ U = 64 ∧ V = 64) := by
  have hq : chargedQ 8 d (depth d) = 1876 ∧ d = 3 ∨
      chargedQ 8 d (depth d) = 1792 ∧ d = 4 := by
    rcases hd with rfl | rfl <;> decide
  by_cases h : k = 1
  · exact .inl h
  have hb : k*chargedQ 8 d (depth d) ≤ 64*64 := by
    by_cases h' : U ≤ 64
    · have := isq hu h'
      omega
    · have := isq hv (show V ≤ 64 by omega)
      omega
  have hk' : k = 2 := by grind
  have ha' : 60 ≤ U ∧ 60 ≤ V := by
    constructor
    · by_cases h' : U ≤ 59
      · have := isq hu h'
        grind
      · omega
    · by_cases h' : V ≤ 59
      · have := isq hv h'
        grind
      · omega
  have : d = 4 ∧ U = 64 := by
    have ha'' : U = 16*a+2*(64-2*d) := by grind
    by_cases h3 : d = 3
    · have hh : 62 ≤ U ∧ 62 ≤ V := by
        constructor
        · by_cases h' : U ≤ 61
          · have := isq hu h'
            grind
          · omega
        · by_cases h' : V ≤ 61
          · have := isq hv h'
            grind
          · omega
      omega
    · omega
  obtain ⟨n, hn⟩ := hgrid
  omega

/-- The exceptional auxiliary rank-two slot requires twice the Chern bound
to reach 14. A semistable factor contributes at most 8, and two positive
integral slope factors contribute at most 10. -/
theorem middleEightImpossible {z : Int} (hz : 14 ≤ z)
    (hslope : z ≤ 8 ∨ ∃ l m : Int, 1 ≤ l ∧ 1 ≤ m ∧ l+m = 4 ∧ z ≤ l*l + m*m) :
    False := by
  rcases hslope with h|⟨l,m,hl,hm,h,hz'⟩
  · omega
  · have := Int.mul_nonneg (a := l-1) (b := m-1) (by omega) (by omega)
    have hl' : l = 1 ∨ l = 2 ∨ l = 3 := by omega
    rcases hl' with rfl | rfl | rfl <;> grind

/-- Integer lattice classification in the first charged window.
The single exceptional distance tuple is handled by middleEightImpossible. -/
theorem chargedMap {r d k a s t U V : Int}
    (hr : 8 ≤ r) (hd : 1 ≤ d) (hd' : 2*d ≤ r)
    (hk : 1 ≤ k) (hs : s ≤ r) (ht : 0 ≤ t)
    (hU : 0 ≤ U) (hV : 0 ≤ V) (hsum : U+V = 2*r*(s-t))
    (ha : U = 2*r*a+k*(r*r-2*d))
    (hu : k*chargedQ r d (depth d) ≤ U*U)
    (hv : k*chargedQ r d (depth d) ≤ V*V) :
    (k = 1 ∧ 0 ≤ a ∧ a+t+(r-s) ≤ 1) ∨
    (r = 8 ∧ d = 4 ∧ k = 2 ∧ U = 64 ∧ V = 64) := by
  have hsum' : U+V ≤ 2*r*r := by
    have := Int.mul_le_mul_of_nonneg_left (show s-t ≤ r by omega) (c := 2*r) (by omega)
    grind
  have hk' : k = 1 ∨ (r = 8 ∧ d = 4 ∧ k = 2 ∧ U = 64 ∧ V = 64) := by
    by_cases h : r ≤ 10
    · rcases (transitionQ hr h hd hd').2.1 with hq|⟨rfl,hq⟩
      · exact .inl (distanceRank hk hU hV hsum' hu hv hq)
      · have hma : U = 16*a+k*(64-2*d) := by grind
        have hem := middleEight hk hq hU hV (by omega) ⟨s-t,by grind⟩ hma hu hv
        omega
    · apply Or.inl
      apply distanceRank hk hU hV hsum' hu hv
      exact highRankQ (by omega) (by unfold depth; split <;> omega)
  rcases hk' with h1|he
  · left
    have hg := gapEveryRank hr hd hd'
    have hm : r*r-2*r-2*d < U ∧ r*r-2*r-2*d < V := by
      constructor
      · by_cases h : U ≤ r*r-2*r-2*d
        · have := isq hU h
          grind
        · omega
      · by_cases h : V ≤ r*r-2*r-2*d
        · have := isq hV h
          grind
        · omega
    refine ⟨h1, ?_, ?_⟩
    · by_cases h : a ≤ -1
      · have := Int.mul_le_mul_of_nonneg_left h (c := 2*r) (by omega)
        grind
      · omega
    · by_cases h : 2 ≤ a+t+(r-s)
      · have := Int.mul_le_mul_of_nonneg_left h (c := 2*r) (by omega)
        grind
      · omega
  · exact .inr he

/-- This handles both the full case (y = 0) and the two proper cases.
In the latter cases the slope bound gives y ≤ x or y < d. -/
theorem chargedExclusion {r d x y loss : Int}
    (hr : 8 ≤ r) (hd : 1 ≤ d) (hd' : 2*d ≤ r)
    (hx : 0 ≤ x) (hy : 0 ≤ y) (hcase : y ≤ x ∨ y < d)
    (hloss : 0 ≤ loss) (hu : 8*r*r*x ≤ allowanceX r d (depth d))
    (he : x*(r-d-1-x) + y*(d-1-y) + x*y + loss ≤ depth d) :
    x = 0 ∧ loss ≤ depth d := by
  have hy' := Int.mul_nonneg hy (b := d-1-y+x) (by omega)
  by_cases h : x = 0
  · grind
  · have := chargedProduct hr hd hd' (show 1 ≤ x by omega) hu
    grind

/-- Both strict slope comparisons for the middle charge. -/
theorem middleSlope {r : Int} (hr : 7 ≤ r) :
    24 < (r-2)*(r-1) ∧ 24 < (r-2)*r := by
  have := Int.mul_nonneg (a := r-7) (b := r) (by omega) (by omega)
  grind


/-! ## Remaining transition estimates -/

/-- The two equal-slope alternatives on nine branes exceed the budget.
Each input energy is multiplied by eight. -/
theorem nineSplit {i p q : Int} (hi : i = 1 ∨ i = 2)
    (hp : 0 ≤ p) (hq : 0 ≤ q) : 8*8 < 9*i*(9-i)+p+q := by
  grind

/-- At rank nine the distance unit is 1/18. The input Q is 4r²qₛ.
For U=63 (distance 7/2), the allowance clears to 108/648. -/
theorem nineDistance {U deficit : Int} (hU : 0 ≤ U)
    (hlat : ∃ m : Int, U = 81+18*m)
    (h : 0 ≤ deficit) (h' : 648*deficit ≤ U*U - neutralQ 9) :
    81 ≤ U ∨ (U = 63 ∧ deficit = 0) := by
  obtain ⟨m,hm⟩ := hlat
  unfold neutralQ at h'
  by_cases hlo : U ≤ 62
  · have := isq hU hlo
    grind
  · by_cases hh : 81 ≤ U
    · exact .inl hh
    · have : U = 63 := by omega
      grind

/-- A proper neutral section at r-2 exceeds the available energy. -/
theorem properNeutralSplit {r : Int} (hr : 7 ≤ r) :
    4*(r-1) < r*(r-2) := by
  have := Int.mul_nonneg (a := r-7) (b := r) (by omega) (by omega)
  grind

/-- In the r-1 case the integral gain is at most one. -/
theorem properNeutralGain {r u ε e : Int} (hr : 7 ≤ r) (hu : 0 ≤ u)
    (hs : 2*u ≤ r-1) (he : 0 ≤ ε) (hq : 0 ≤ e)
    (hE : u*(r-1-u)+ε+e ≤ r-1) : u = 0 ∨ (u = 1 ∧ ε+e ≤ 1) := by
  by_cases h : u ≤ 1
  · have : u = 0 ∨ u = 1 := by omega
    grind
  · have := Int.mul_nonneg (a := u-2) (b := r-3-u) (by omega) (by omega)
    grind

/-- The exceptional seven-brane ideal of degree at most three has
strictly greater slope than the target on every proper support. -/
theorem sevenProperSlope {k : Int} (hk : 1 ≤ k) (hk' : k < 7) :
    7*k*k + 42 < 55*k := by
  have := Int.mul_nonneg (a := k-1) (b := 6-k) (by omega) (by omega)
  have hs : k = 1 ∨ k = 2 ∨ k = 3 ∨ k = 4 ∨ k = 5 ∨ k = 6 := by omega
  grind

/-- Section on P₅ at the exceptional seven-brane flux. -/
theorem sevenFiveSupport {u A B : Int} (hu : 0 ≤ u) (hu' : u ≤ 2)
    (ha : A ≤ if u = 0 then 35 else if u = 1 then 31 else 28)
    (hb : B ≤ if u = 0 then 7 else if u = 1 then 9 else 12) :
    A+B < 43 := by
  split at ha <;> split at hb <;> grind

/-- Section on P₆ at the exceptional seven-brane flux. -/
theorem sevenSixSupport {u ε e : Int} (hu : u ≤ 5)
    (he : 0 ≤ ε) (hq : 0 ≤ e)
    (hE : -18+u*(9-u)+ε+e ≤ 1) : u ≤ 3 := by
  by_cases h : u ≤ 3
  · exact h
  · have : u = 4 ∨ u = 5 := by omega
    grind


end MSW.Decantic
