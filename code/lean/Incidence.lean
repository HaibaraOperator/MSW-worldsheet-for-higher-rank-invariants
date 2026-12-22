import Charged
import Neutral
import Genus

/-!
# The two corrections and the incidence formula

Euler data are integers on strata where all input weights are constant.
Geometric identifications required in passing to the strata are hypotheses.
This includes the sign prescription at the second correction.
-/
namespace MSW.Incidence

open MSW.Neutral

/-- Six times the positive-degree Hilbert polynomial of X₁₀. -/
def hilb6 (r : Int) := r^3 + 17*r

theorem hilbertDifferences (r : Int) :
    4*hilb6 (r-2) - 4*hilb6 (r-3) + hilb6 (r-4) = hilb6 r - 12*r + 12 ∧
    hilb6 (r-2) - 2*hilb6 (r-3) + hilb6 (r-4) = 6*(r-3) ∧
    hilb6 r - 3*hilb6 (r-1) + 3*hilb6 (r-2) - hilb6 (r-3) = 6 := by
  unfold hilb6
  constructor
  · grind
  · constructor <;> grind

theorem dimensions {m : Int → Int} (poly : ∀ j, 0 < j → 6*m j = hilb6 j)
    {r : Int} (hr : 5 ≤ r) :
    4*m (r-2) - 4*m (r-3) + m (r-4) = m r - 2*r + 2 ∧
    m (r-2) - 2*m (r-3) + m (r-4) = r-3 ∧
    m r - 3*m (r-1) + 3*m (r-2) - m (r-3) = 1 := by
  have := poly r (by omega)
  have := poly (r-1) (by omega)
  have := poly (r-2) (by omega)
  have := poly (r-3) (by omega)
  have := poly (r-4) (by omega)
  have := hilbertDifferences r
  omega

theorem corankDimensions (m r : Int) :
    let n := r-2
    let V := m-2*r+2
    2*(n-1)+2 = 2*n ∧ 3*n-2*n = n ∧ V+3 = m+2*n-1-4*n+2 ∧
      sign (V+5) = sign (m-1) := by
  dsimp [sign]
  split <;> split <;> omega

theorem firstCorrection (r m h V P : Int) :
    sign (m-1)*((m-r+2)*P + 3*h + (9*V-3*h)) =
    sign (m-1)*((m-r+2)*P + 9*V) := by grind

def nested (e h : Int) := 3*h*e + 2*(h-1)*(e+2)
def markedTotal (e h V : Int) :=
  (e-1)*Genus.marked V 1 h + Genus.marked V 3 h

theorem ordinaryExcess (e h V : Int) :
    nested e h + (e+2) + markedTotal e h V + 0 + 6 =
    3*(5*e+4)*(V-1) := by
  unfold nested markedTotal
  rw [Genus.marking_formula, Genus.marking_formula]
  grind

/-- The five signed terms are not fixed by the ordinary Euler calculation. -/
theorem secondCorrection {r m e h V P a b c d f : Int}
    (nestedWeight : a = sign (m-1)*nested e h)
    (extraWeight : b = sign (m-1)*(e+2))
    (markedWeight : c = sign (m-1)*markedTotal e h V)
    (diagonal : d = 0)
    (offDiagonal : f = 6*sign (m-1)) :
    sign (m-1)*((m-r+1)*P) + a+b+c+d+f =
      sign (m-1)*((m-r+1)*P + 3*(5*e+4)*(V-1)) := by
  rw [← ordinaryExcess e h V,nestedWeight,extraWeight,markedWeight,diagonal,offDiagonal]
  grind

/-- Finite Euler integration on a common stratification. Values may have either sign. -/
def integral {A : Type} (χ w : A → Int) : List A → Int
  | [] => 0
  | a :: as => χ a * w a + integral χ w as

theorem remainder {A : Type} (χ actual model : A → Int) (l : List A) :
    integral χ actual l = integral χ model l +
      integral χ (fun a => actual a - model a) l := by
  induction l with
  | nil => rfl
  | cons a l ih =>
    simp only [integral]
    rw [ih]
    grind

/-- The relation between the two multiplicities on each stratum, when
the restricted weights really are pullbacks along the incidence map. -/
theorem pushforward {A : Type} (χ ν : A → Int) (fibres : A → List Int)
    (singleton : ∀ a, integral id (fun _ => 1) (fibres a) = 1)
    (l : List A) :
    integral χ ν l =
      integral χ (fun a => integral id (fun _ => ν a) (fibres a)) l := by
  have const (b : Int) (xs : List Int) :
      integral id (fun _ => b) xs = b*integral id (fun _ => 1) xs := by
    induction xs with
    | nil => simp [integral]
    | cons x xs ih =>
      simp only [integral,id] at *
      rw [ih]
      grind
  have eq : (fun a => integral id (fun _ => ν a) (fibres a)) = ν := by
    funext a
    rw [const, singleton, Int.mul_one]
  rw [eq]

/-- An excitation i is partitioned into deficit a and quotient length i-a.
Buckets are formed on the *same* stratification. -/
def bucket {A : Type} (w : A → Int) (δ : A → Nat) (k : Nat) (a : A) :=
  if δ a = k then w a else 0

def partialSum (f : Nat → Int) : Nat → Int
  | 0 => f 0
  | n+1 => partialSum f n + f (n+1)

theorem sumSingle (n d : Nat) (v : Int) :
    partialSum (fun k => if d = k then v else 0) n =
      if d ≤ n then v else 0 := by
  induction n with
  | zero =>
    rw [partialSum]
    split <;> split <;> omega
  | succ n ih =>
    rw [partialSum,ih]
    split <;> split <;> split <;> omega

theorem integralSum {A : Type} (χ : A → Int) (f : Nat → A → Int)
    (l : List A) (n : Nat) :
    partialSum (fun k => integral χ (f k) l) n =
    integral χ (fun a => partialSum (fun k => f k a) n) l := by
  induction l with
  | nil =>
    simp only [integral]
    induction n with
    | zero => rfl
    | succ n h => simp [partialSum,h]
  | cons a l ih =>
    simp only [integral]
    rw [← ih]
    clear ih
    induction n with
    | zero => rfl
    | succ n h =>
      rw [partialSum, h, partialSum, partialSum]
      grind

theorem fixedDepthSum {A : Type} {r d : Int} {i : Nat}
    (hd : 0 < d) (hr : max (3*d+11) (d+(i:Int)+3) ≤ r)
    (c : A → Charged.Certificate r d i)
    (χ ν : A → Int) (l : List A) (fibres : A → List Int)
    (one : ∀ a, integral id (fun _ => 1) (fibres a) = 1) :
    integral χ ν l =
      partialSum (fun k => integral χ
        (bucket (fun a => integral id (fun _ => ν a) (fibres a))
          (fun a => (c a).eu.toNat) k) l) i := by
  rw [pushforward χ ν fibres one, integralSum]
  congr 1
  funext a
  have h := Charged.fixedDepth hd hr (c a)
  unfold bucket
  rw [sumSingle, if_pos (show (c a).eu.toNat ≤ i by omega)]

/-- Chern–Mather evaluation in a finite common refinement.
The obstruction-to-Chern comparison on each component is an input. -/
theorem nashSum {A B : Type} (strata : List A) (components : List B)
    (χ : A → Int) (mult dim chern : B → Int) (obstruction : B → A → Int)
    (mather : ∀ b, integral χ (obstruction b) strata = chern b) :
    integral χ (fun a => integral (fun b => sign (dim b) * mult b)
      (fun b => obstruction b a) components) strata =
      integral (fun b => sign (dim b) * mult b) chern components := by
  have lin (w v : A → Int) (t : Int) (s : List A) :
      integral χ (fun a => t*w a + v a) s =
        t*integral χ w s + integral χ v s := by
    induction s with
    | nil => simp [integral]
    | cons a s ih =>
      simp only [integral]
      rw [ih]
      grind
  induction components with
  | nil =>
    simp only [integral]
    clear mather
    induction strata with
    | nil => rfl
    | cons a s ih => simp [integral,ih]
  | cons b bs ih =>
    simp only [integral]
    rw [lin, mather, ih]

end MSW.Incidence
