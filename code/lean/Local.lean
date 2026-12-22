import Genus

/-!
# Local algebra of Lemma 8.10 and the second correction

All algebra up to the graded Hilbert function works over a commutative ring.
The regular sequence property is an input, and the calculations do not
identify the moduli space with a critical chart.
-/
namespace MSW.Local

open MSW.Genus

section Ideals
variable {R : Type} [Lean.Grind.CommRing R]

def pair (l s f : R) : Prop := ∃ a b, f = l*a+s*b

/-- (l,s) ∩ (l,t) = (l,st) when s is regular modulo (l,t). -/
theorem intersection {l s t : R} (reg : ∀ b, pair l t (s*b) → pair l t b) (f : R) :
    pair l s f ∧ pair l t f ↔ pair l (s*t) f := by
  constructor
  · rintro ⟨⟨a,b,e⟩,⟨c,d,h⟩⟩
    have sb : pair l t (s*b) := ⟨c-a,d,by grind⟩
    obtain ⟨u,v,hb⟩ := reg b sb
    exact ⟨a+s*u,v,by grind⟩
  · rintro ⟨a,b,e⟩
    exact ⟨⟨a,t*b,by grind⟩,⟨a,s*b,by grind⟩⟩

/-- Successive non-zero-divisor tests, stated using explicit generators. -/
structure Regular (d x y z : R) : Prop where
  d0 : ∀ a, d*a = 0 → a = 0
  x1 : ∀ a b, x*a = d*b → ∃ u, a = d*u
  y2 : ∀ a b c, y*a = d*b+x*c → ∃ u v, a = d*u+x*v
  z3 : ∀ a b c e, z*a = d*b+x*c+y*e → ∃ u v w, a = d*u+x*v+y*w

/-- Construct all six alternating entries by lifting one coordinate at a time. -/
theorem koszulExact {d x y z : R} (h : Regular d x y z) (a b c e : R)
    (vanish : d*a + x*b + y*c + z*e = 0) :
    ∃ F : TwoForm R, a = -x*F.a01-y*F.a02-z*F.a03 ∧
      b = d*F.a01-y*F.a12-z*F.a13 ∧
      c = d*F.a02+x*F.a12-z*F.a23 ∧
      e = d*F.a03+x*F.a13+y*F.a23 := by
  obtain ⟨u,v,w,he⟩ := h.z3 e (-a) (-b) (-c) (by grind)
  have eq : y*(c+z*w) = d*(-a-z*u)+x*(-b-z*v) := by
    rw [he] at vanish
    grind
  obtain ⟨m,n,hc⟩ := h.y2 _ _ _ eq
  have eq' : x*(b+z*v+y*n) = d*(-a-z*u-y*m) := by
    rw [hc] at eq
    grind
  obtain ⟨p,hb⟩ := h.x1 _ _ eq'
  have ha : a+z*u+y*m+x*p = 0 := by
    apply h.d0
    rw [hb] at eq'
    grind
  exact ⟨⟨p,m,u,n,v,w⟩,by dsimp; grind,by dsimp; grind,by dsimp; grind,he⟩
end Ideals

/-- A monomial in y has even degree. Reduction by the monic quadratic
in z leaves two possible z exponents, 0 and 1. -/
def evenTerm (n : Int) : Int := if 0 ≤ n ∧ n%2 = 0 then 1 else 0
def base (n : Int) := evenTerm n + evenTerm (n-5)
def h (r n : Int) := base n - base (n-(r-1))

theorem baseFormula (n : Int) :
    base n = if 0 ≤ n ∧ n ≠ 1 ∧ n ≠ 3 then 1 else 0 := by
  unfold base evenTerm
  split <;> split <;> split <;> omega

/-- Coefficient identity after multiplication by (1-t²)(1-t⁵). -/
theorem hilbertIdentity (r n : Int) :
    h r n - h r (n-2) - h r (n-5) + h r (n-7) =
      (if n = 0 then 1 else 0) - (if n = 10 then 1 else 0) -
      (if n = r-1 then 1 else 0) + (if n = r+9 then 1 else 0) := by
  have f (i : Int) : evenTerm i - evenTerm (i-2) = if i = 0 then 1 else 0 := by
    unfold evenTerm
    split <;> split <;> split <;> omega
  have g (i : Int) : base i-base (i-2)-base (i-5)+base (i-7) =
      (if i = 0 then 1 else 0) - (if i = 10 then 1 else 0) := by
    unfold base
    have u := f i
    have v := f (i-10)
    rw [show i-2-5 = i-7 by omega,show i-5-5 = i-10 by omega,
        show i-7-5 = i-10-2 by omega]
    simp only [show (i-10 = 0) = (i = 10) by apply propext; omega] at v
    omega
  have a := g n
  have b := g (n-(r-1))
  simp only [show (n-(r-1) = 0) = (n = r-1) by apply propext; omega,
      show (n-(r-1) = 10) = (n = r+9) by apply propext; omega] at b
  unfold h
  rw [show n-2-(r-1) = n-(r-1)-2 by omega, show n-5-(r-1) = n-(r-1)-5 by omega,
      show n-7-(r-1) = n-(r-1)-7 by omega]
  omega

theorem socle {r : Int} (hr : 5 ≤ r) :
    h r 2 = 1 ∧ h r r = 1 ∧ h r (r+2) = 1 ∧ (∀ j, r+2 < j → h r j = 0) ∧
    h r 4 = (if r = 5 then 0 else 1) := by
  have g (j : Int) (h : 4 ≤ j) : base j = 1 := by
    rw [baseFormula, if_pos (by omega)]
  have l (j : Int) (h : j < 0) : base j = 0 := by
    rw [baseFormula, if_neg (by omega)]
  unfold h
  rw [l (2-(r-1)) (by omega),g r (by omega)]
  refine ⟨by decide,?_,?_,?_,?_⟩
  · rw [show r-(r-1) = 1 by omega]
    decide
  · rw [g (r+2) (by omega),show r+2-(r-1) = 3 by omega]
    decide
  · intro j hj
    rw [g j (by omega),g (j-(r-1)) (by omega)]
    decide
  · split
    · subst r
      decide
    · rw [l (4-(r-1)) (by omega)]
      decide

section Pairing
variable {R : Type} [Lean.Grind.CommRing R]

def W (P Q T a b x y u : R) := P*x*x + 2*Q*x*y + T*y*y + u*(a*x+b*y)
def β (P Q T a b : R) := P*b*b - 2*Q*a*b + T*a*a

/-- Chart where the first pencil difference a is a unit. The equation is
polynomial, so the identity itself also holds on the complement. -/
theorem splitPair (P Q T a b s v u : R) :
    W P Q T a b (s-b*v) (a*v) u =
      s*(a*u+P*s+2*(Q*a-P*b)*v) + β P Q T a b*v*v := by
  unfold W β
  grind

theorem invertChart (P Q a b i x y u : R) (inverse : i*a = 1) :
    let v := i*y
    let s := x+b*v
    let w := a*u+P*s+2*(Q*a-P*b)*v
    s-b*v = x ∧ a*v = y ∧ i*(w-P*s-2*(Q*a-P*b)*v) = u := by
  dsimp
  constructor
  · grind
  constructor
  · calc
      _ = (i*a)*y := by grind
      _ = y := by rw [inverse]; grind
  · calc
      _ = (i*a)*u := by grind
      _ = u := by rw [inverse]; grind

theorem swapChart (P Q T a b x y u : R) :
    W P Q T a b x y u = W T Q P b a y x u ∧ β P Q T a b = β T Q P b a := by
  unfold W β
  constructor <;> grind

theorem freeCoefficient (P Q a b i t : R) (inverse : i*a = 1) :
    ∃ T, β P Q T a b = t := by
  refine ⟨(t-P*b*b+2*Q*a*b)*i*i,?_⟩
  unfold β
  calc
    _ = P*b*b-2*Q*a*b + (t-P*b*b+2*Q*a*b)*(i*a)*(i*a) := by grind
    _ = t := by rw [inverse]; grind

end Pairing

end MSW.Local
