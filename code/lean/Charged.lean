import Std

/-!
# Section 8.4. Fixed residue on the decantic

All inequalities are over the integers with positive denominators cleared.
Q = 4r² q*, U = 2r u, V = 2r v. The existence of a test object
satisfying the two slope bounds is the geometric input of Appendix E.
None of the proofs below searches over a finite range of ranks.
-/
namespace MSW.Charged

def N (r d : Int) := r - d - 2

def Q (r d : Int) :=
  r^4 - 12*r^2 - 12*(r-1)*d*(r-d) - 24*r*N r d

def T (r d : Int) := r*r - 2*r + 2*d

def U (r d a : Int) := 2*r*a + r*r - 2*d

/-- The identity in the sharp map test, multiplied by 4r². -/
theorem sharpIdentity (r d : Int) :
    Q r d - T r d * T r d =
    4*((r-3*d-11)*r*(r-d) + (r-2*d)*(r+2*d) + 12*r) := by
  unfold Q N T
  grind

theorem sharpMap {r d : Int} (hd : 0 < d) (hr : 3*d+11 ≤ r) :
    T r d * T r d < Q r d := by
  have p := Int.mul_nonneg
    (Int.mul_nonneg (show 0 ≤ r-3*d-11 by omega) (show 0 ≤ r by omega))
    (show 0 ≤ r-d by omega)
  have q := Int.mul_pos (show 0 < r-2*d by omega) (show 0 < r+2*d by omega)
  have := sharpIdentity r d
  omega

theorem threshold {r d : Int} (hd : 0 < d) (hr : 3*d+11 ≤ r) :
    0 < T r d ∧ (r*r)*(r*r) < 2*Q r d := by
  have p := Int.mul_pos (show 0 < r by omega) (show 0 < r-8 by omega)
  have e : r*(r-8) = r*r - 8*r := by grind
  have t : 0 < T r d := by unfold T; omega
  have a : 0 < 4*T r d - 3*(r*r) := by unfold T; omega
  have b : 0 < 4*T r d + 3*(r*r) := by omega
  have h := Int.mul_pos a b
  have eq : (4*T r d - 3*(r*r)) * (4*T r d + 3*(r*r)) =
      16*(T r d*T r d) - 9*((r*r)*(r*r)) := by grind
  have sq := Int.mul_pos t t
  have := sharpMap hd hr
  constructor <;> omega

private theorem squareMono {a b : Int} (ha : 0 ≤ a) (hab : a ≤ b) :
    a*a ≤ b*b := Int.mul_le_mul hab hab ha (by omega)

/-- Simultaneous bounds on the rank and both centered slopes. -/
theorem rankTest {r d k u v : Int} (hd : 0 < d) (hr : 3*d+11 ≤ r)
    (hk : 1 ≤ k) (hu : 0 ≤ u) (hv : 0 ≤ v) (hs : u+v ≤ 2*(r*r))
    (lu : k*Q r d ≤ u*u) (lv : k*Q r d ≤ v*v) :
    k = 1 ∧ T r d < u ∧ T r d < v := by
  obtain ⟨ht, hq⟩ := threshold hd hr
  have lt := sharpMap hd hr
  have qp : 0 < Q r d := Int.lt_trans (Int.mul_pos ht ht) lt
  have bound : k*Q r d ≤ (r*r)*(r*r) := by
    by_cases c : u ≤ r*r
    · exact Int.le_trans lu (squareMono hu c)
    · exact Int.le_trans lv (squareMono hv (by omega))
  have one : k = 1 := by
    apply Classical.byContradiction
    intro ne
    have := Int.mul_le_mul_of_nonneg_right (show 2 ≤ k by omega) (Int.le_of_lt qp)
    omega
  subst k
  simp only [Int.one_mul] at lu lv
  refine ⟨rfl, ?_, ?_⟩
  · apply Classical.byContradiction
    intro ng
    have := squareMono hu (show u ≤ T r d by omega)
    omega
  · apply Classical.byContradiction
    intro ng
    have := squareMono hv (show v ≤ T r d by omega)
    omega

/-- The integral twist and the two surface degrees are forced. -/
theorem fullDegree {r d a s t v : Int} (hd : 0 < d) (hr : 3*d+11 ≤ r)
    (hs : s ≤ r) (ht : 0 ≤ t) (hv : U r d a + v = 2*r*(s-t))
    (lo : T r d < U r d a) (hi : T r d < v) :
    a = 0 ∧ s = r ∧ t = 0 := by
  have pos : 0 ≤ 2*r := by omega
  have sum := Int.mul_le_mul_of_nonneg_left (show s-t ≤ r by omega) pos
  have eq : 2*r*r = 2*(r*r) := by grind
  unfold T U at *
  have az : a = 0 := by
    by_cases neg : a ≤ -1
    · have p := Int.mul_le_mul_of_nonneg_left neg pos
      simp only [Int.mul_neg, Int.mul_one] at p
      omega
    by_cases big : 1 ≤ a
    · have p := Int.mul_le_mul_of_nonneg_left big pos
      simp only [Int.mul_one] at p
      omega
    omega
  subst a
  simp only [Int.mul_zero] at hv
  by_cases gap : s-t ≤ r-1
  · have p := Int.mul_le_mul_of_nonneg_left gap pos
    have e : 2*r*(r-1) = 2*(r*r)-2*r := by grind
    omega
  · omega

/-- Exact slack of the first allowance relative to the forbidden degree d+5. -/
theorem allowanceIdentity (r d : Int) :
    8*(r*r)*(d+5) - (U r d 0 * U r d 0 - Q r d) =
    4*((r-d)*(r+d) + 3*d*(r*d+(r-d)) + 6*r*(d+2)) := by
  unfold U Q N
  grind

theorem degreeBound {r d x : Int} (hd : 0 < d) (hr : 3*d+11 ≤ r)
    (hx : 8*(r*r)*x ≤ U r d 0 * U r d 0 - Q r d) :
    x ≤ d+4 ∧ x < N r d := by
  have rp : 0 < r := by omega
  have a := Int.mul_pos (show 0 < r-d by omega) (show 0 < r+d by omega)
  have rd := Int.mul_pos rp hd
  have b := Int.mul_pos (show 0 < 3*d by omega) (show 0 < r*d+(r-d) by omega)
  have c := Int.mul_pos (show 0 < 6*r by omega) (show 0 < d+2 by omega)
  have eq := allowanceIdentity r d
  have rs := Int.mul_pos rp rp
  have lt : x < d+5 :=
    Int.lt_of_mul_lt_mul_left (a := 8*(r*r)) (by omega) (by omega)
  unfold N
  omega

/-- Joint result, with the rank-one-only formula and allowance explicitly guarded. -/
theorem mapReduction {r d k u v a s t x : Int} (hd : 0 < d) (hr : 3*d+11 ≤ r)
    (hk : 1 ≤ k) (hu : 0 ≤ u) (hv : 0 ≤ v)
    (hs : s ≤ r) (ht : 0 ≤ t) (sum : u+v = 2*r*(s-t))
    (lu : k*Q r d ≤ u*u) (lv : k*Q r d ≤ v*v)
    (twist : k = 1 → u = U r d a)
    (allowance : k = 1 → t = 0 → s = r → 8*(r*r)*x ≤ u*u-Q r d) :
    k = 1 ∧ a = 0 ∧ s = r ∧ t = 0 ∧ x ≤ d+4 ∧ x < N r d := by
  have bound := Int.mul_le_mul_of_nonneg_left (show s-t ≤ r by omega)
    (show 0 ≤ 2*r by omega)
  have eq : 2*r*r = 2*(r*r) := by grind
  obtain ⟨one,lo,hi⟩ := rankTest hd hr hk hu hv (by omega) lu lv
  rw [twist one] at sum lo
  obtain ⟨az,sr,tz⟩ := fullDegree hd hr hs ht sum lo hi
  have h := allowance one tz sr
  rw [twist one,az] at h
  exact ⟨one, az, sr, tz, degreeBound hd hr h⟩


def excitation (r d x ec eu ell p : Int) :=
  x*(r-d-1-x) + ec + eu + ell + p

theorem gapFactor (r d x : Int) :
    x*(r-d-1-x) - N r d = (x-1)*(N r d-x) := by
  unfold N
  grind

/-- Every cost is forced at the boundary when the first curve is nonempty. -/
theorem alternatives {r d x ec eu ell p i : Int}
    (hx : 0 ≤ x) (small : x < N r d)
    (hc : 0 ≤ ec) (hu : 0 ≤ eu) (hl : 0 ≤ ell) (hp : 0 ≤ p)
    (h : i = excitation r d x ec eu ell p) (cap : i ≤ N r d) :
    (x = 0 ∧ i = ec + eu + ell + p) ∨
    (x = 1 ∧ i = N r d ∧ ec = 0 ∧ eu = 0 ∧ ell = 0 ∧ p = 0) := by
  unfold excitation at h
  by_cases hz : x = 0
  · left
    subst x
    simp only [Int.zero_mul, Int.zero_add] at h
    exact ⟨rfl,h⟩
  have f := gapFactor r d x
  have nn := Int.mul_nonneg (show 0 ≤ x-1 by omega) (show 0 ≤ N r d-x by omega)
  have one : x = 1 := by
    by_cases big : 1 < x
    · have := Int.mul_pos (show 0 < x-1 by omega) (show 0 < N r d-x by omega)
      omega
    · omega
  right
  omega

/-- Numerical inputs from the slope test, depth argument and genus bound. -/
structure Certificate (r d i : Int) where
  k : Int
  u : Int
  v : Int
  a : Int
  s : Int
  t : Int
  x : Int
  y : Int
  ec : Int
  eu : Int
  ell : Int
  points : Int
  rankPos : 1 ≤ k
  leftPos : 0 ≤ u
  rightPos : 0 ≤ v
  subdegree : s ≤ r
  torsion : 0 ≤ t
  slopes : u+v = 2*r*(s-t)
  leftBound : k*Q r d ≤ u*u
  rightBound : k*Q r d ≤ v*v
  twist : k = 1 → u = U r d a
  allowance : k = 1 → t = 0 → s = r → 8*(r*r)*x ≤ u*u-Q r d
  degree : 0 ≤ x
  difference : y-x = d-r*a
  genusC : 0 ≤ ec
  genusU : 0 ≤ eu
  colength : 0 ≤ ell
  length : 0 ≤ points
  empty : x = 0 → ec = 0 ∧ ell = 0
  budget : k = 1 → a = 0 → s = r → t = 0 → i = excitation r d x ec eu ell points


/-- Theorem 8.4, classification of the two-ideal data, endpoint included. -/
theorem fixedFlux {r d i : Int} (hd : 0 < d) (hr : 3*d+11 ≤ r)
    (c : Certificate r d i) (cap : i ≤ N r d) :
    c.k = 1 ∧ c.a = 0 ∧ c.s = r ∧ c.t = 0 ∧
    ((c.x = 0 ∧ c.y = d ∧ c.ell = 0 ∧ i = c.eu + c.points) ∨
     (i = N r d ∧ c.x = 1 ∧ c.y = d+1 ∧ c.ec = 0 ∧
        c.eu = 0 ∧ c.ell = 0 ∧ c.points = 0)) := by
  obtain ⟨ok,oa,os,ot,_,lt⟩ := mapReduction hd hr c.rankPos c.leftPos c.rightPos
    c.subdegree c.torsion c.slopes c.leftBound c.rightBound c.twist c.allowance
  have dy := c.difference
  rw [oa, Int.mul_zero] at dy
  refine ⟨ok,oa,os,ot,?_⟩
  rcases alternatives c.degree lt c.genusC c.genusU c.colength c.length
      (c.budget ok oa os ot) cap with h | h
  · have := c.empty h.1
    left
    omega
  · right
    omega

theorem strictWindow {r d i : Int} (hd : 0 < d) (hr : 3*d+11 ≤ r)
    (c : Certificate r d i) (cap : i < N r d) :
    c.x = 0 ∧ c.y = d ∧ c.ell = 0 ∧ i = c.eu + c.points ∧
    0 ≤ c.eu ∧ c.eu ≤ i ∧ c.points = i-c.eu := by
  have := fixedFlux hd hr c (Int.le_of_lt cap)
  have := c.genusU
  have := c.length
  omega

/-- No positive-degree subcurve can satisfy the two duality inequalities. -/
theorem noSection {r d a g : Int} (hd : 0 < d) (hr : 3*d+11 ≤ r)
    (ha : 0 < a) (had : a ≤ d) (dual : r*a ≤ 2*g-2) (genus : 2*g-2 ≤ a*(a+1)) :
    False := by
  have h := Int.mul_lt_mul_of_pos_right (show a+1 < r by omega) ha
  rw [Int.mul_comm (a+1) a] at h
  omega

theorem endpointCost (r d : Int) : excitation r d 1 0 0 0 0 = N r d := by
  unfold excitation N
  grind


/-- Strict slope inequality for the endpoint kernel, multiplied by 2rk. -/
theorem endpointStable {r d k : Int} (hd : 0 < d) (hr : 3*d+11 ≤ r)
    (hk : 0 < k) (sub : k < r) :
    -r*r*k - r*k*(r-k) + 2*r*(d+1) < -r*r*k + 2*k*d := by
  have e : k*(r-k) - (r-1) = (k-1)*(r-k-1) := by grind
  have nn := Int.mul_nonneg (show 0 ≤ k-1 by omega) (show 0 ≤ r-k-1 by omega)
  have l := Int.mul_lt_mul_of_pos_left (show 2*(d+1) < k*(r-k) by omega)
    (show 0 < r by omega)
  have p := Int.mul_pos (show 0 < 2*k by omega) hd
  have f : r*(k*(r-k)) = r*k*(r-k) := by grind
  have g : r*(2*(d+1)) = 2*r*(d+1) := by grind
  omega

/-- Realizing this numerical branch by an actual CM kernel requires geometry. -/
theorem endpointData {r d : Int} (hd : 0 < d) (hr : 3*d+11 ≤ r) :
    ∃ x y : Int, x ≠ 0 ∧ x < N r d ∧ y-x = d ∧
      excitation r d x 0 0 0 0 = N r d ∧
      ∀ k : Int, 0 < k → k < r →
        -r*r*k-r*k*(r-k)+2*r*y < -r*r*k+2*k*d := by
  exact ⟨1,d+1,by decide,by unfold N; omega,by omega,endpointCost r d,
    fun _ hk hkr => endpointStable hd hr hk hkr⟩

/-- Twice r times the energy, for integer excitation i above E₀. -/
def energy (r d i : Int) := (r-1)*d*(r-d)+2*r*i

theorem energyBound {r d i : Int} (hd : 0 < d) (hr : 3*d+11 ≤ r)
    (hi : i < N r d) : 16*energy r d i < (r*r)*(r*r) := by
  unfold N at hi
  have rp : 0 < r := by omega
  have rs := Int.mul_pos rp rp
  have rd := Int.mul_pos rp hd
  have l := Int.mul_lt_mul_of_pos_left (show i < r by omega) (show 0 < 2*r by omega)
  have a := Int.mul_pos hd (show 0 < r*d+(r-d) by omega)
  have e : (r-1)*d*(r-d) = (r*r)*d - d*(r*d+(r-d)) := by grind
  have w := Int.mul_pos rp (show 0 < r-6 by omega)
  have f : r*(r-6) = r*r - 6*r := by grind
  have b := Int.mul_lt_mul_of_pos_left (show 16*(d+2) < r*r by omega) rs
  have g : (r*r)*(16*(d+2)) = 16*((r*r)*d)+32*(r*r) := by grind
  have u : 2*r*r = 2*(r*r) := by grind
  unfold energy
  omega


/-- No divisor k ≥ 2 can have an occupied lower level in the strict window.
The final hypothesis is the scaled level threshold E ≥ r³(1-1/k²)/24. -/
theorem noMulticover {r d i k : Int} (hd : 0 < d) (hr : 3*d+11 ≤ r)
    (hi : i < N r d) (hk : 2 ≤ k)
    (occ : (r*r)*(r*r)*(k*k-1) ≤ 12*energy r d i*(k*k)) : False := by
  have h := energyBound hd hr hi
  have kp : 0 < k := by omega
  have ks := Int.mul_pos kp kp
  have k4 := squareMono (show (0:Int) ≤ 2 by decide) hk
  have rp : 0 < r := by omega
  have rs := Int.mul_pos rp rp
  have p := Int.mul_nonneg (Int.le_of_lt (Int.mul_pos rs rs)) (show 0 ≤ k*k-4 by omega)
  have l := Int.mul_lt_mul_of_pos_right h ks
  have a : (r*r)*(r*r)*(k*k-4) =
      4*((r*r)*(r*r)*(k*k-1))-3*((r*r)*(r*r)*(k*k)) := by grind
  have b : 3*(16*energy r d i*(k*k)) = 4*(12*energy r d i*(k*k)) := by grind
  omega

theorem fixedDepth {r d i : Int} (hd : 0 < d) (hr : max (3*d+11) (d+i+3) ≤ r)
    (c : Certificate r d i) :
    c.x = 0 ∧ c.y = d ∧ 0 ≤ c.eu ∧ c.eu ≤ i ∧ c.points = i-c.eu ∧
    16*energy r d i < (r*r)*(r*r) := by
  have hl : 3*d+11 ≤ r := by omega
  have cap : i < N r d := by unfold N; omega
  have a := strictWindow hd hl c cap
  have b := energyBound hd hl cap
  omega


/-- A lower bound on the first allowance. Together with degreeBound this
shows that numerical endpoint examples are compatible with the entire test. -/
theorem positiveAllowance {r d : Int} (hd : 0 < d) (hr : 3*d+11 ≤ r) :
    8*(r*r) ≤ U r d 0 * U r d 0 - Q r d := by
  have rp : 0 < r := by omega
  have rs := Int.mul_pos rp rp
  have ds := Int.mul_pos hd hd
  have e : U r d 0 * U r d 0 - Q r d - 8*(r*r) =
      4*(r*r + d*d + d*(r*(r-3*d-3) + r*r + 3*d) + 6*r*N r d) := by
    unfold U Q N
    grind
  have a := Int.mul_pos rp (show 0 < r-3*d-3 by omega)
  have b := Int.mul_pos hd (show 0 < r*(r-3*d-3) + r*r + 3*d by omega)
  have c := Int.mul_pos (show 0 < 6*r by omega) (show 0 < N r d by unfold N; omega)
  omega

/-- Every split i = deficit + length, as well as the extra endpoint,
has a certificate. The converse here is numerical, before realization. -/
def makeCertificate {r d : Int} (hd : 0 < d) (hr : 3*d+11 ≤ r)
    (x e p : Int) (hx : x = 0 ∨ x = 1) (he : 0 ≤ e) (hp : 0 ≤ p) :
    Certificate r d (excitation r d x 0 e 0 p) := by
  have rp : 0 < r := by omega
  have rs := Int.mul_pos rp rp
  have ht := (threshold hd hr).1
  have up : 0 ≤ U r d 0 := by
    unfold T at ht
    unfold U
    simp only [Int.mul_zero]
    omega
  have vp : U r d 0 ≤ r*r+2*d := by
    unfold U
    simp only [Int.mul_zero]
    omega
  have l := positiveAllowance hd hr
  have v := squareMono up vp

  exact {
    k := 1, u := U r d 0, v := r*r+2*d, a := 0, s := r, t := 0,
    x := x, y := d+x, ec := 0, eu := e, ell := 0, points := p,
    rankPos := by decide, leftPos := up, rightPos := by omega,
    subdegree := Int.le_refl r, torsion := by decide,
    slopes := by unfold U; grind,
    leftBound := by rw [Int.one_mul]; omega,
    rightBound := by rw [Int.one_mul]; omega,
    twist := fun _ => rfl,
    allowance := by
      intro _ _ _
      rcases hx with q | q
      · rw [q, Int.mul_zero]; omega
      · rw [q, Int.mul_one]; exact l,
    degree := by omega,
    difference := by grind,
    genusC := by decide, genusU := he, colength := by decide, length := hp,
    empty := fun _ => ⟨rfl,rfl⟩, budget := fun _ _ _ _ => rfl }

/-- Sharpness *in the system of slope and degree inequalities*. -/
theorem sharpWitness {r d : Int} (hd : 0 < d) (hr : 3*d+11 ≤ r) :
    ∃ c : Certificate r d (N r d), c.x = 1 ∧ c.y = d+1 ∧ c.points = 0 := by
  rw [← endpointCost r d]
  exact ⟨makeCertificate hd hr 1 0 0 (.inr rfl) (by decide) (by decide), rfl, rfl, rfl⟩

theorem splitWitness {r d i e : Int} (hd : 0 < d) (hr : 3*d+11 ≤ r)
    (he : 0 ≤ e) (hi : e ≤ i) :
    ∃ c : Certificate r d i, c.x = 0 ∧ c.y = d ∧ c.eu = e ∧ c.points = i-e := by
  let c := makeCertificate hd hr 0 e (i-e) (.inl rfl) he (by omega)
  have eq : excitation r d 0 0 e 0 (i-e) = i := by unfold excitation; grind
  have hex : ∃ z : Certificate r d (excitation r d 0 0 e 0 (i-e)),
      z.x = 0 ∧ z.y = d ∧ z.eu = e ∧ z.points = i-e :=
    ⟨c, rfl, Int.add_zero _, rfl, rfl⟩
  rw [eq] at hex
  exact hex

end MSW.Charged
