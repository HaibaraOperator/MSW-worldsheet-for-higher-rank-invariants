import Incidence

/-!
# Theorem 8.4 as a reduction to geometric inputs

Objects of a type are taken up to the equivalence appropriate to that type.
Sections here are projective classes of nonzero sections. The interface
specifies the geometric constructions required to apply the argument.
-/
namespace MSW.Reconstruction

open MSW.Charged

theorem slopeGap {r d k : Int} (hr : 2*d < r) (rp : 0 < r)
    (hk : 0 < k) (hlt : k < r) : -((r-k)*(r*k-2*d)) < 0 := by
  have h := Int.mul_le_mul_of_nonneg_left (show 1 ≤ k by omega) (Int.le_of_lt rp)
  rw [Int.mul_one] at h
  have := Int.mul_pos (show 0 < r-k by omega) (show 0 < r*k-2*d by omega)
  omega

/-- A second independent line gives a positive-degree subcurve by
the duality step. p is the arithmetic genus less one. -/
def DualityObstruction (r d : Int) : Prop :=
  ∃ (a : Nat) (p : Int), 0 < a ∧ (a:Int) ≤ d ∧
    Nonempty (Genus.HilbertCut a p) ∧ r*(a:Int) ≤ 2*p

theorem dualityExclusion {r d : Int} (hd : 0 < d) (hr : 3*d+11 ≤ r) :
    ¬ DualityObstruction r d := by
  rintro ⟨a,p,ha,had,⟨cut⟩,h⟩
  have := Genus.genus_bound cut
  exact noSection (g:=p+1) hd hr (by omega) had (by omega) (by omega)

/-- F denotes the sheaves, B the incidence of quotient presentations,
H the hulls, C the curves, S the supports and L the projective line classes.
The test for a subobject uses the slope difference multiplied by 2rk. -/
structure Data (r d i : Int) (F B H C S L : Type) where
  cert : F → Certificate r d i
  kernel : B → F
  support : B → S
  determinant : F → S
  curve : B → C
  hull : F → H
  dualIdeal : B → H
  line : B → L
  recover : H → L → C
  detKernel : ∀ b, determinant (kernel b) = support b
  hullKernel : ∀ b, hull (kernel b) = dualIdeal b
  dualize : ∀ b, recover (dualIdeal b) (line b) = curve b
  twoSections : ∀ b c, dualIdeal b = dualIdeal c → line b ≠ line c →
    DualityObstruction r d
  quotExt : ∀ b c, support b = support c → curve b = curve c →
    kernel b = kernel c → b = c
  depth : ∀ f, (cert f).x = 0 → (cert f).ell = 0 →
    (cert f).y = d → ∃ b, kernel b = f
  subobject : F → Int → Int → Prop
  estimate : ∀ b k μ, subobject (kernel b) k μ →
    0 < k ∧ k < r ∧ μ ≤ -((r-k)*(r*k-2*d))

variable {F B H C S L : Type} {r d i : Int}
variable (D : Data r d i F B H C S L)

/-- One-dimensionality after the duality exclusion recovers the
curve, then the quotient, from its kernel. -/
theorem unique {b c : B} (hd : 0 < d) (hr : 3*d+11 ≤ r)
    (h : D.kernel b = D.kernel c) : b = c := by
  have hs : D.support b = D.support c := by
    rw [← D.detKernel, ← D.detKernel, h]
  have hu : D.dualIdeal b = D.dualIdeal c := by
    rw [← D.hullKernel, ← D.hullKernel, h]
  have hl : D.line b = D.line c :=
    Classical.byContradiction (fun n => dualityExclusion hd hr (D.twoSections b c hu n))
  apply D.quotExt b c hs _ h
  rw [← D.dualize, ← D.dualize, hu, hl]

theorem stableKernel (hd : 0 < d) (hr : 3*d+11 ≤ r) (b : B) :
    ∀ k μ, D.subobject (D.kernel b) k μ → μ < 0 := by
  intro k μ h
  obtain ⟨pos,sub,est⟩ := D.estimate b k μ h
  exact Int.lt_of_le_of_lt est (slopeGap (by omega) (by omega) pos sub)

/-- The strict-window bijection and stability result from the stated
geometric inputs. No hypothesis asserts that the map is bijective. -/
theorem fixedFluxReduction (hd : 0 < d) (hr : 3*d+11 ≤ r)
    (hi : i < N r d) (f : F) :
    (∃ b, D.kernel b = f ∧ ∀ c, D.kernel c = f → c = b) ∧
    (∀ k μ, D.subobject f k μ → μ < 0) ∧
    i = (D.cert f).eu + (D.cert f).points := by
  obtain ⟨hx,hy,hl,budget,_⟩ := strictWindow hd hr (D.cert f) hi
  obtain ⟨b,hb⟩ := D.depth f hx hl hy
  refine ⟨⟨b,hb,fun c hc => unique D hd hr (hc.trans hb.symm)⟩,?_,budget⟩
  rw [← hb]
  exact stableKernel D hd hr b

section Presentation
variable {A B' : Type} [Lean.Grind.CommRing A] [Lean.Grind.CommRing B']

/-- The two columns in the flag resolution of D_U on a coordinate chart. -/
structure Matrix (A : Type) where
  a : A
  l : A
  b : A
  d : A

def Matrix.det (M : Matrix A) := M.a*M.d - M.l*M.b

def relation (M : Matrix A) (v w : A × A) : Prop :=
  ∃ x y : A, w.1 = v.1 + M.a*x + M.l*y ∧ w.2 = v.2 + M.b*x + M.d*y

abbrev Presented (M : Matrix A) := Quot (relation M)
def proj (M : Matrix A) (v : A × A) : Presented M := Quot.mk (relation M) v

/-- The adjugate identity, with no domain or smoothness assumption. -/
theorem annihilated (M : Matrix A) (x y : A) :
    proj M (M.det*x, M.det*y) = proj M (0,0) := by
  symm
  apply Quot.sound
  refine ⟨M.d*x-M.l*y,M.a*y-M.b*x,?_,?_⟩ <;> simp only [Matrix.det] <;> grind

/-- Restriction to the pencil C₁. The bottom two entries must vanish there. -/
structure Restriction (M : Matrix A) (B' : Type) [Lean.Grind.CommRing B'] where
  res : A → B'
  add : ∀ a b, res (a+b) = res a + res b
  mul : ∀ a b, res (a*b) = res a * res b
  zero : res 0 = 0
  onto : ∀ b, ∃ a, res a = b
  bottom₁ : res M.b = 0
  bottom₂ : res M.d = 0

variable {M : Matrix A} (ρ : Restriction M B')

def toCurve : Presented M → B' :=
  Quot.lift (fun v : A × A => ρ.res v.2) (by
    intro v w h
    obtain ⟨x,y,_,e⟩ := h
    change ρ.res v.2 = ρ.res w.2
    rw [e,ρ.add,ρ.add,ρ.mul,ρ.mul,ρ.bottom₁,ρ.bottom₂]
    grind)

theorem surjection (b : B') : ∃ z, toCurve ρ z = b := by
  obtain ⟨a,h⟩ := ρ.onto b
  exact ⟨proj M (0,a),h⟩

theorem intersection (a : A) : toCurve ρ (proj M (0,a)) = 0 ↔ ρ.res a = 0 := Iff.rfl

theorem kernelDescription (z : Presented M) :
    toCurve ρ z = 0 ↔ ∃ x y : A, ρ.res y = 0 ∧ z = proj M (x,y) := by
  constructor
  · refine Quot.inductionOn z ?_
    intro v hv
    exact ⟨v.1,v.2,hv,rfl⟩
  · rintro ⟨x,y,hy,rfl⟩
    exact hy

/-- Translation by a multiple of the distinguished section. -/
def translate (M : Matrix A) (a : A) : Presented M → Presented M :=
  Quot.lift (fun v : A × A => proj M (v.1,v.2+a)) (by
    intro v w h
    obtain ⟨x,y,e,f⟩ := h
    apply Quot.sound
    refine ⟨x,y,e,?_⟩
    change w.2+a = v.2+a+M.b*x+M.d*y
    grind)

/-- The kernel together with the distinguished section generates D_U. -/
theorem generate (z : Presented M) :
    ∃ w a, toCurve ρ w = 0 ∧ z = translate M a w := by
  refine Quot.inductionOn z ?_
  intro v
  refine ⟨proj M (v.1,0), v.2, ρ.zero, ?_⟩
  change proj M v = proj M (v.1, 0+v.2)
  rw [show (0:A)+v.2 = v.2 by grind]

/-- On the global sections from constants, the kernel has no nonzero section. -/
theorem sectionless (z : Presented M) (constants : A → Prop)
    (inj : ∀ c, constants c → ρ.res c = 0 → c = 0)
    (global : ∃ c, constants c ∧ z = proj M (0,c))
    (inKernel : toCurve ρ z = 0) : z = proj M (0,0) := by
  obtain ⟨c,hc,rfl⟩ := global
  rw [inj c hc inKernel]

end Presentation

end MSW.Reconstruction
