import Std

/-!
# Higher-charge effects and other hypersurfaces (Sections 7 and 9)

The geometric decomposition and localization prescriptions are inputs.
The finite integrations below use exact arithmetic in the Lean kernel.
-/
namespace MSW.Effects


/-! ## Section 7. Quadratic matrices, one missing equation and coincident points -/

/-- A quadratic matrix written as a column times a row is singular. -/
theorem rankOne (a b c d : Int) :
    (a*c)*(b*d) - (a*d)*(b*c) = 0 := by grind

/-- Polynomial cancellation before specialization at Q = 1. The first
expression has also been multiplied by Q³, a unit at that point. -/
theorem extensionFactors (Q : Int) :
    -3*((2*Q^3-1)-Q^3) = (Q-1)*(-3*(Q^2+Q+1)) ∧
    (2*Q^4-1)-Q^4 = (Q-1)*(Q^3+Q^2+Q+1) := by
  constructor <;> grind

def neutralQuadratic4 (m p V excluded kernel4 : Int) :=
  -4*((m-2)*p + 9*V) + 4*excluded + kernel4

theorem rankFourChannels :
    neutralQuadratic4 22 40752 (4*7-4*3+1) (3*3) (-497) = -3261233 ∧
    (-1365 : Int) - 16*(-3*(1+1+1)) = -1221 ∧
    16*(82887 : Int)-1221 = 1324971 := by decide

/-- On the branch with t ≠ 0 the critical equations force both
coordinate tuples to vanish. Vanishing of W then gives h = 0. -/
theorem reverseVariable {ι : Type} (u v : ι → Rat) (t h : Rat)
    (pair : (ι → Rat) → (ι → Rat) → Rat)
    (hzero : pair (fun _ => 0) (fun _ => 0) = 0)
    (ht : t ≠ 0)
    (hu : ∀ i, t*u i = 0) (hv : ∀ i, t*v i = 0)
    (hW : t*(pair u v + h) = 0) :
    (∀ i, u i = 0) ∧ (∀ i, v i = 0) ∧ h = 0 := by
  have u₀ : u = fun _ => 0 := by
    funext i
    exact (Rat.mul_eq_zero.mp (hu i)).resolve_left ht
  have v₀ : v = fun _ => 0 := by
    funext i
    exact (Rat.mul_eq_zero.mp (hv i)).resolve_left ht
  rw [u₀,v₀,hzero] at hW
  have := (Rat.mul_eq_zero.mp hW).resolve_left ht
  grind

/-- A nontrivial phase acting on t cannot fix a nonzero nearby level. -/
theorem noFixedLevel {α : Type} (action : α → α) (t level : α → Rat)
    (s : Rat) (hs : s ≠ 1)
    (ht : ∀ x, t (action x) = s*t x)
    (hw : ∀ x, t x = 0 → level x = 0)
    (p : α) (hp : level p ≠ 0) : action p ≠ p := by
  intro he
  have ha := ht p
  rw [he] at ha
  have hm : (s-1)*t p = 0 := by grind
  have hs' : s-1 ≠ 0 := by grind
  exact hp (hw p ((Rat.mul_eq_zero.mp hm).resolve_left hs'))

theorem localDimensions :
    [(3,1,13,3),(4,2,22,3),(5,3,35,6),(6,4,53,8)].map
      (fun z : Int × Int × Int × Int => z.2.2.1+2*z.2.1-1-(2*z.2.2.2-2))
      = [10,21,30,46] := by decide

/-- Coordinates a,b,c stand for the traceless matrix with rows (a,b)
and (c,-a). This expands the trace of X[Y,Z] in those coordinates. -/
theorem tracelessCubic (a b c d e f g h i : Int) :
    a*(d*g+e*i-g*d-h*f) + b*(f*g-d*i-i*d+g*f)
    + c*(d*h-e*g-g*e+h*d) - a*(f*h+d*g-i*e-g*d)
    = 2*(a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)) := by grind

/-- The three row charts factor by M-2 after summing Euler units. -/
theorem rowCharts (M : Int) :
    (M-3)+1 = M-2 ∧ (M-4)+M = 2*(M-2) := by omega

/-- Twice the unordered sum. For a fibre with Euler number c and s
singular points, the weighted diagonal removed from the ordered square
is e+3c. The collision count includes the extra row on the curve and
the extra tangent direction at each singularity. -/
theorem collisionPolynomial (e c s : Int) :
    (e+c)^2 - (e+3*c) + 2*(3*e+2*c+s) =
      e^2 + 5*e + 2*e*c + (c^2+c+2*s) := by grind

def cusp : Int := 10*8*6/2
def node : Int := (-520-(2-39*38))/2-cusp
def smoothBase : Int := 3-(-520-node)
def simpleBranch : Int := -520-cusp-2*node
def moment₁ := -2*smoothBase - simpleBranch
def moment₂ := 4*smoothBase + simpleBranch
def hilbCurve₂ := (moment₂-moment₁)/2 + moment₁ - 520
def twoPoints (e : Int) := 3*((e*e+5*e)/2)+e*moment₁+hilbCurve₂

theorem moments :
    cusp = 240 ∧ node = 240 ∧ moment₁ = -286 ∧ moment₂ = 1812 ∧
    hilbCurve₂ = 243 ∧ twoPoints (-288) = 204867 := by decide

/-- The two representations for the number of surface coefficients
agree at all degrees where the three Hilbert polynomials apply. -/
theorem graphSupports (r : Int) :
    2*((r-1)^3+17*(r-1)) - ((r-2)^3+17*(r-2)) - 12 =
      r^3+17*r-6*(r+1) := by grind

def graphCount : Int := 80000 - (6*7*8*9*10/2)*(-10)-node

def quadraticCubic : Int := (7*6/2)*(2*13-3)-9*(7-3)
def cornerFamily : Int := 3*12*25-12*2

theorem chargedTotals :
    graphCount = 230960 ∧ 40995+graphCount = 271955 ∧
    quadraticCubic = 447 ∧ cornerFamily = 876 ∧
    29*(twoPoints (-288)+graphCount)+6*(3+1)+quadraticCubic+cornerFamily = 12640330 ∧
    -46*(twoPoints (-288)+graphCount) = -20048042 := by decide


/-- At fixed flux degree one, the deficit is 2-g. The impossible
genus-one case is excluded by the geometric input. -/
theorem twoExcitations {p g : Int} (hg : 0 ≤ g) (hg' : g ≤ 2)
    (hgap : g ≠ 1) (he : 2-g+p = 2) :
    (g = 0 ∧ p = 0) ∨ (g = 2 ∧ p = 2) := by omega

/-- The expected point incidence and the neighbouring component have
the same parity in the one- and two-equation models. -/
theorem localParity (m n k ell : Int) :
    (m+2*n-1-(2*k-2))%2 = (m-1)%2 ∧
    (m+2*n-1-2*(ell-2))%2 = (m-1)%2 := by omega

/-- The nonpolar graph flux and the intrinsic Euler computation agree. -/
theorem graphFlux {v₂ χ E : Int} (hv : v₂ = 1-2-3)
    (hχ : χ = 3-2) (he : 2*E = -v₂) :
    E = 2 ∧ E = 3-χ ∧ -35+24*E = 13 := by omega


/-! ## Chern-root calculations for the graph integrals -/

/-- The first five coefficients of a polynomial in the Chern parameter. -/
structure Jet where
  z : Int
  a : Int
  b : Int
  c : Int
  d : Int

def unitJet : Jet := ⟨1,0,0,0,0⟩

/-- Multiply by s + t w modulo t⁵. -/
def mul (s w : Int) (j : Jet) : Jet :=
  ⟨s*j.z, s*j.a+w*j.z, s*j.b+w*j.a, s*j.c+w*j.b, s*j.d+w*j.c⟩

def divide (w : Int) (j : Jet) : Jet :=
  let a := j.a-w*j.z
  let b := j.b-w*a
  let c := j.c-w*b
  ⟨j.z,a,b,c,j.d-w*c⟩

theorem divideCorrect (w : Int) (j : Jet) : mul 1 w (divide w j) = j := by
  cases j
  simp [mul, divide]

/-- The roots of Symⁿ R on a two-coordinate fixed plane. -/
def roots (n : Nat) (x y : Int) : List Int :=
  (List.range (n+1)).map fun i => i*x+(n-i : Nat)*y

def numerator (s : Int) (ws : List Int) : Jet :=
  ws.foldl (fun j w => mul s w j) unitJet

def quotient (v : Jet) (ws : List Int) : Jet :=
  ws.foldl (fun j w => divide w j) v

/-- Each root has been rescaled by ten, so the second coefficient
of the ratio is scaled by a hundred. -/
def graphRoot (x y : Int) :=
  (quotient (numerator 1 (roots 10 x y))
    (((roots 2 x y).map (5*·)) ++ ((roots 5 x y).map (2*·)))).b

/-- At the three fixed points on Gr(2,3), tangent weights multiply to
2, -1 and 2. Clearing the 100 from graphRoot gives the factor 200. -/
theorem fullGraph :
    10^11 * (graphRoot 0 1 - 2*graphRoot 0 2 + graphRoot 1 2) =
      80000 * 200 * 2^3 * 5^6 := by decide +kernel

/-- The parameter h in the cover formula denotes
the covering degree. The degree-four coefficient absorbs h^(hw+1). -/
def graphLine (h w : Nat) (x y : Int) :=
  (quotient (numerator h (roots (h*w) x y)) (roots w x y)).d

/-- Twelve times the localized integral on Gr(2,4) with weights 0,1,2,3. -/
def localize24 (f : Int → Int → Int) :=
  f 0 1 - 4*f 0 2 + 3*f 0 3 + 3*f 1 2 - 4*f 1 3 + f 2 3

theorem coverLines :
    localize24 (graphLine 3 2) = 12*7884 ∧
    localize24 (graphLine 2 4) = 12*29504 := by decide +kernel

def quinticRoot (x y : Int) : Int := (roots 5 x y).foldl (· * ·) 1

/-- Weights 0 through 4. The four omitted fixed planes have a zero root. -/
theorem quinticLines :
    6*quinticRoot 1 2 - 16*quinticRoot 1 3 + 9*quinticRoot 1 4 +
      6*quinticRoot 2 3 - 6*quinticRoot 2 4 + quinticRoot 3 4 = 144*2875 := by decide

/-- The degree-three term of (1+h+u)^4/(1+h) reduces to -10hc²
on the flag space, where u = c+h and c is pulled back from the plane. -/
theorem flagCoefficient (h c : Int) :
    4*(2*h+c)^3 - 6*h*(2*h+c)^2 + 4*h^2*(2*h+c) - h^3 =
      -10*h*c^2 - 9*c^3 + (15*h+13*c)*(h^2+c*h+c^2) := by grind


/-- Symmetric monomial weights in three variables. -/
def triple (n : Nat) (x y z : Int) : List Int :=
  (List.range (n+1)).flatMap fun i =>
    (roots (n-i) y z).map fun w => i*x+w

def prod (ws : List Int) := ws.foldl (· * ·) 1

/-- Numerator and denominator are kept separate through the entire sum. -/
def conicTerms (x y z u v : Int) : List (Int × Int) :=
  let quadratic := triple 2 x y z
  let num := prod (triple 5 x y z)
  let grass := (x-u)*(x-v)*(y-u)*(y-v)*(z-u)*(z-v)
  quadratic.map fun q =>
    let fibre := prod ((quadratic.filter (· != q)).map (· - q))
    let equations := prod ((triple 3 x y z).map (q + ·))
    (num,grass*fibre*equations)

def conicTable (a b c d e : Int) :=
  conicTerms a b c d e ++ conicTerms a b d c e ++ conicTerms a b e c d ++
  conicTerms a c d b e ++ conicTerms a c e b d ++ conicTerms a d e b c ++
  conicTerms b c d a e ++ conicTerms b c e a d ++ conicTerms b d e a c ++
  conicTerms c d e a b

def plus (s t : Int × Int) := (s.1*t.2 + s.2*t.1, s.2*t.2)

def conicTotal := (conicTable 1 11 101 1009 10007).foldl plus (0,1)

set_option maxHeartbeats 2000000 in
theorem quinticConics :
    (conicTable 1 11 101 1009 10007).length = 60 ∧
    conicTotal.2 ≠ 0 ∧ conicTotal.1 = 609250*conicTotal.2 := by decide +kernel


/-- The tangent denominator for a two-plane with complementary weights cs. -/
def tangent (x y : Int) (cs : List Int) := prod (cs.map fun z => (x-z)*(y-z))

theorem localizedDenominators :
    [tangent 0 1 [2], tangent 0 2 [1], tangent 1 2 [0]] = [2,-1,2] ∧
    [tangent 0 1 [2,3], tangent 0 2 [1,3], tangent 0 3 [1,2],
     tangent 1 2 [0,3], tangent 1 3 [0,2], tangent 2 3 [0,1]] =
      [12,-3,4,4,-3,12] ∧
    [tangent 1 2 [0,3,4], tangent 1 3 [0,2,4], tangent 1 4 [0,2,3],
     tangent 2 3 [0,1,4], tangent 2 4 [0,1,3], tangent 3 4 [0,1,2]] =
      [24,-9,16,24,-24,144] := by decide +kernel

def regularQuadratics (x y z : Int) :=
  let qs := triple 2 x y z
  (qs.eraseDups.length == 6) && (qs.length == 6)

/-- In particular the filter removing the selected q from the tangent
Euler class deletes exactly one quadratic monomial at each fixed point. -/
theorem conicWeightsDistinct :
    let a : Int := 1
    let b : Int := 11
    let c : Int := 101
    let d : Int := 1009
    let e : Int := 10007
    [regularQuadratics a b c, regularQuadratics a b d, regularQuadratics a b e,
     regularQuadratics a c d, regularQuadratics a c e, regularQuadratics a d e,
     regularQuadratics b c d, regularQuadratics b c e, regularQuadratics b d e,
     regularQuadratics c d e].all id = true := by decide +kernel

/-- Recover the graph number directly from the fixed-point calculation
and the excess terms after clearing the common positive denominator. -/
theorem graphTotalFromRoots :
    10^11 * (graphRoot 0 1 - 2*graphRoot 0 2 + graphRoot 1 2)
    - ((6*7*8*9*10/2)*(-10)+node) * (200*2^3*5^6) =
      230960 * (200*2^3*5^6) := by
  rw [fullGraph]
  decide


/-! ## Section 9. Cover transitions and induced charges -/

/-- The adjunction factor is computed modulo terms of degree five.
The result lists κ, c₂, e_X, m₁ and ℓ₁, in that order. -/
def adjunction (ws : List Int) :=
  let D := ws.foldl (· + ·) 0
  let k := D / prod ws
  let c := divide D (numerator 1 ws)
  let c₂ := k*c.b
  let m := (2*k+c₂)/12
  (k, c₂, k*c.c, m, 8*(m-1)+9-k)

theorem familyData :
    adjunction [1,1,1,2,5] = (1,34,-288,3,24) ∧
    adjunction [1,1,1,1,1] = (5,50,-200,5,36) ∧
    adjunction [1,1,1,1,2] = (3,42,-204,4,30) ∧
    adjunction [1,1,1,1,4] = (2,44,-296,4,31) := by decide +kernel

theorem doubleCover (A B C u : Rat) (h : A*u^2+B*u+C = 0) :
    (2*A*u+B)^2 = B^2-4*A*C := by
  have := congrArg (fun v : Rat => 4*A*v) h
  grind

theorem transitionEuler : (-204 : Int)+4-2*(2*4*6) = -296 := by decide

theorem quinticElimination (L B D Q ε u : Rat) (hq : Q = ε*u)
    (h : L*u^2+2*B*u-D = 0) :
    L*Q^2+2*B*ε*Q-ε^2*D = 0 ∧ (L*u+B)^2 = B^2+L*D := by
  rw [hq]
  have := congrArg (fun v : Rat => ε^2*v) h
  have := congrArg (fun v : Rat => L*v) h
  constructor <;> grind

theorem decanticElimination (L A B C D E z u : Rat)
    (hl : L*z+A*u+B = 0) (hz : z^2 = C*u^2+D*u+E) :
    (A^2-L^2*C)*u^2 + (2*A*B-L^2*D)*u + (B^2-L^2*E) = 0 := by
  have hu : L*z = -(A*u+B) := by grind
  have := congrArg (fun v : Rat => v^2) hu
  have := congrArg (fun v : Rat => L^2*v) hz
  grind

/-- The discriminant has a factor L², and four clears the remaining
denominator in the equation for the decantic. -/
theorem decanticDiscriminant (A B C D E L : Rat) :
    (2*A*B-L^2*D)^2 - 4*(A^2-L^2*C)*(B^2-L^2*E) =
    L^2*(4*(A^2*E-A*B*D+B^2*C)+L^2*(D^2-4*C*E)) := by grind

/-- Ternary gluing. The two generators span nine distinct classes,
because the first and last coordinates recover the parameters. -/
def ternary (a b : Int) := (a%3, (a+b)%3, (a-b)%3, b%3)

theorem isotropic (a b : Int) :
    a^2+(a+b)^2+(a-b)^2+b^2 = 3*(a^2+b^2) := by grind

theorem ternaryInjective {a b x y : Int}
    (h : ternary a b = ternary x y) : a%3 = x%3 ∧ b%3 = y%3 := by
  simp [ternary] at h
  exact ⟨h.1,h.2.2.2⟩

/-- k denotes the triple intersection. The left hand side is the
projected flux energy multiplied by 2kr. -/
theorem fluxEnergy (r k d g C₂ : Int) (adj : C₂ = 2*g-2-r*d) :
    -(k*r*C₂-2*d*d+d*d) =
      (r-1)*d*(k*r-d) + r*(k*d+d*d+2*k*(1-g)) := by
  rw [adj]
  grind

/-- The residue term is 2k times the primitive energy.
Changing d by k and changing g by d+k preserves it. -/
def residueCost (k d g : Int) := k*d+d*d+2*k*(1-g)

theorem residueShift (k d g : Int) :
    residueCost k (d+k) (g+d+k) = residueCost k d g ∧
    residueCost k (-d) (g-d) = residueCost k d g := by
  unfold residueCost
  constructor <;> grind

theorem residueValues :
    residueCost 5 0 1 = 0 ∧ residueCost 5 1 0 = 16 ∧ residueCost 5 2 0 = 24 ∧
    residueCost 3 0 1 = 0 ∧ residueCost 3 1 0 = 10 ∧
    residueCost 2 0 1 = 0 ∧ residueCost 2 1 0 = 7 ∧
    12*24 > 55*5 := by decide

theorem octicCosts (a : Int) :
    residueCost 2 (2*a) (1+a+a*a) = 0 ∧
    residueCost 2 (2*a-1) (a*a-1) = 7 := by
  unfold residueCost
  constructor <;> grind

def support (k c r d g : Int) := (2*k*r^3+c*r)/12 - r*d - 1 + g

def parity (u : Int) : Int := if u%2 = 0 then 1 else -1

def first (dim B V : Int) := parity (dim+V-1)*B*V

def nextPoint (dim B V e U : Int) := parity (dim+V-1)*(V-1)*(B*e+U)

/-- Leading and one-point line coefficients, with V computed from
the hypersurface data and the graph genus. -/
theorem lineExamples :
    first 0 2875 (support 5 50 2 1 0) = -34500 ∧
    nextPoint 0 2875 (support 5 50 2 1 0) (-200) (2*2875) = 6261750 ∧
    first 0 7884 (support 3 42 2 1 0) = -63072 ∧
    nextPoint 0 7884 (support 3 42 2 1 0) (-204) (2*7884) = 11147976 ∧
    first 0 29504 (support 2 44 4 1 0) = 914624 ∧
    nextPoint 0 29504 (support 2 44 4 1 0) (-296) (2*29504) = -260225280 := by decide

theorem residualExamples :
    first 0 609250 (support 5 50 2 2 0) = -6092500 ∧
    first 4 (2*4*609250) (support 5 50 3 7 7) = -97480000 ∧
    first 0 7884 (support 3 42 2 2 1) = 55188 ∧
    first 4 (2*4*7884) (support 3 42 4 5 6) = 1955232 ∧
    first 3 (2*3*29504) (support 2 44 4 3 3) = 4602624 ∧
    nextPoint 4 6 (support 2 44 4 2 3) (-296) (3*(-296)) = 77256 := by decide

theorem weightFive :
    support 1 34 10 5 16 = 160 ∧
    first 14 39 160 = -6240 ∧
    nextPoint 14 39 160 (-288) (12*(2*(-288)+1)) = 2882988 := by decide


/-! ## Other-target formulas in Appendix F -/

def linePair (k c r e n : Int) :=
  let V := support k c r 1 0
  (first 0 n V, nextPoint 0 n V e (2*n))

theorem rankFiveSixLines :
    linePair 5 50 5 (-200) 2875 = (342125,-67171500) ∧
    linePair 5 50 6 (-200) 2875 = (-569250,112142250) ∧
    linePair 3 42 5 (-204) 7884 = (-583416,116257464) ∧
    linePair 3 42 6 (-204) 7884 = (-961848,192700728) ∧
    linePair 2 44 5 (-296) 29504 = (-1593216,459731328) ∧
    linePair 2 44 6 (-296) 29504 = (2566848,-745979136) := by decide

def octicEven (r a : Int) :=
  let V := support 2 44 r (2*a) (1+a+a*a)
  let b := (4*a^3+44*a)/12 - (4*(a-1)^3+44*(a-1))/12
  let (dim,B,U) := if a = 1 then (4,6,3*(-296)) else
    (b+2,4*b,3*(b-1)*(-296))
  (first dim B V, nextPoint dim B V (-296) U)

def octicOdd (r a : Int) :=
  let V := support 2 44 r (2*a-1) (a*a-1)
  let t := a*(a+1)/2
  first t (2*t*29504) V

theorem octicEvenRows :
    octicEven 4 2 = (-624,288600) ∧
    octicEven 5 1 = (-312,135864) ∧
    octicEven 5 2 = (-1104,519480) ∧
    octicEven 6 1 = (-504,221112) ∧
    octicEven 6 2 = (-1824,865800) ∧
    octicEven 6 3 = (-2800,1368408) := by decide

theorem octicOddRows :
    octicOdd 3 2 = -2301312 ∧ octicOdd 4 2 = 4602624 ∧
    octicOdd 5 2 = -8320128 ∧ octicOdd 5 3 = -14870016 ∧
    octicOdd 6 2 = 13807872 ∧ octicOdd 6 3 = 25137408 := by decide


end MSW.Effects
