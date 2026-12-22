import Reconstruction

/-!
# Sections of a charged dual ideal, Theorem 8.4

We work in the homogeneous coordinate ring R of C and the graded canonical
module W. For a putative section e of degree -r we construct R / Ann(e),
identify Hom from this quotient into W by evaluation at 1 and prove the
twisted cyclic injection. The dimension comparison uses independence of
finite families. It requires neither reducedness nor an integral domain.

The external inputs are stated in Profiles and Sequence below. In
particular the Hilbert polynomials of the annihilator quotient and its
dual come from geometry. The bounds on the degree and genus *relative to
the twist* are consequences of these data.
-/
namespace MSW.DualSections

open Lean.Grind (CommRing Field AddCommGroup)
open MSW.Reconstruction (DualityObstruction dualityExclusion)

variable {K R W : Type} [Field K] [CommRing R] [AddCommGroup W]

/-- The scalar action, grading and absence of irrelevant torsion. -/
structure Graded (K R W : Type) [Field K] [CommRing R] [AddCommGroup W] where
  scalar : K → R
  preserveOne : scalar 1 = 1
  preserveMul : ∀ k l, scalar (k*l) = scalar k * scalar l
  preserveAdd : ∀ k l, scalar (k+l) = scalar k + scalar l
  act : R → W → W
  one : ∀ u, act 1 u = u
  zero : ∀ u, act 0 u = 0
  kill : ∀ a, act a 0 = 0
  add : ∀ a b u, act (a+b) u = act a u + act b u
  sum : ∀ a u v, act a (u+v) = act a u + act a v
  mul : ∀ a b u, act (a*b) u = act a (act b u)
  ringPiece : Int → R → Prop
  piece : Int → W → Prop
  shift : ∀ {i j a u}, ringPiece i a → piece j u → piece (i+j) (act a u)
  noTailTorsion : ∀ u, (∃ t : Int, ∀ n, t ≤ n → ∀ f, ringPiece n f → act f u = 0) → u = 0

variable (G : Graded K R W) (e : W)

/-- Equality modulo the annihilator of e. -/
def rel : Setoid R where
  r a b := G.act a e = G.act b e
  iseqv := ⟨fun _ => rfl, fun h => Eq.symm h, fun h k => Eq.trans h k⟩

abbrev Cyclic := Quotient (rel G e)
def cls (a : R) : Cyclic G e := Quotient.mk (rel G e) a

theorem sameClass (a b : R) : cls G e a = cls G e b ↔ G.act a e = G.act b e :=
  ⟨fun h => Quotient.exact h,fun h => Quotient.sound h⟩

theorem ann (a : R) : cls G e a = cls G e 0 ↔ G.act a e = 0 := by
  rw [sameClass,G.zero]

/-- The embedding of the cyclic module in W, of degree -r. -/
def embed : Cyclic G e → W :=
  Quotient.lift (fun a => G.act a e) (fun _ _ h => h)

theorem embedInjective (u v : Cyclic G e) (h : embed G e u = embed G e v) : u = v := by
  revert h
  refine Quotient.inductionOn₂ u v ?_
  intro a b h
  exact (sameClass G e a b).mpr h

/-- Linearity can be tested on representatives since every class is represented. -/
structure Dual where
  val : Cyclic G e → W
  add : ∀ a b, val (cls G e (a+b)) = val (cls G e a) + val (cls G e b)
  mul : ∀ a b, val (cls G e (a*b)) = G.act a (val (cls G e b))

def liftSection : Dual G e := ⟨embed G e,fun a b => G.add a b e,fun a b => G.mul a b e⟩

def killed (u : W) : Prop := ∀ a, G.act a e = 0 → G.act a u = 0

theorem evalOne (f : Dual G e) (a : R) :
    f.val (cls G e a) = G.act a (f.val (cls G e 1)) := by
  have := f.mul a 1
  rw [show a*1 = a by grind] at this
  exact this

theorem evalKilled (f : Dual G e) : killed G e (f.val (cls G e 1)) := by
  intro a h
  rw [←evalOne, (ann G e a).mpr h, evalOne G e f 0, G.zero]

theorem evalInjective (f g : Dual G e)
    (h : f.val (cls G e 1) = g.val (cls G e 1)) : f = g := by
  have eq : f.val = g.val := by
    funext v
    refine Quotient.inductionOn v ?_
    intro a
    rw [show Quotient.mk (rel G e) a = cls G e a from rfl,evalOne,evalOne G e g,h]
  cases f
  cases g
  congr

private theorem rightCancel {u v w : W} (h : u+v = w+v) : u = w := by
  have eq := congrArg (fun x => x + (-v)) h
  have cancel : v + (-v) = 0 := by
    rw [Lean.Grind.AddCommMonoid.add_comm,Lean.Grind.AddCommGroup.neg_add_cancel]
  simp only [Lean.Grind.AddCommMonoid.add_assoc, cancel, Lean.Grind.AddCommMonoid.add_zero] at eq
  exact eq

private theorem difference (a b : R) (u : W) :
    G.act (a-b) u + G.act b u = G.act a u := by
  rw [←G.add, show a-b+b = a by grind]

theorem congrAnn {u : W} (h : killed G e u) (a b : R)
    (eq : G.act a e = G.act b e) : G.act a u = G.act b u := by
  have hab : G.act (a-b) e = 0 := by
    apply rightCancel (v := G.act b e)
    rw [difference,eq,Lean.Grind.AddCommMonoid.add_comm (0:W),
      Lean.Grind.AddCommMonoid.add_zero]
  rw [←difference G a b u, h _ hab, Lean.Grind.AddCommMonoid.add_comm (0:W),
    Lean.Grind.AddCommMonoid.add_zero]

def liftKilled (u : W) (h : killed G e u) : Dual G e where
  val := Quotient.lift (fun a => G.act a u) (fun a b eq => congrAnn G e h a b eq)
  add := fun a b => G.add a b u
  mul := fun a b => G.mul a b u

/-- Evaluation identifies Hom(R/Ann(e), W) with the annihilated part of W. -/
theorem finiteDual (u : W) :
    (∃ f : Dual G e, f.val (cls G e 1) = u) ↔ killed G e u := by
  constructor
  · rintro ⟨f,rfl⟩
    exact evalKilled G e f
  · intro h
    exact ⟨liftKilled G e u h,G.one u⟩

theorem cyclicImage (a : R) : killed G e (G.act a e) := by
  intro b hb
  rw [← G.mul, show b*a=a*b by grind, G.mul, hb, G.kill]

/-- Linear combinations over the ground field, before and after passing to W. -/
def ringSum : List K → List R → R
  | k::ks, a::as => G.scalar k * a + ringSum ks as
  | _, _ => 0

def sectionSum : List K → List W → W
  | k::ks, u::us => G.act (G.scalar k) u + sectionSum ks us
  | _, _ => 0

theorem preservesSum (ks : List K) (as : List R) :
    G.act (ringSum G ks as) e = sectionSum G ks (as.map fun a => G.act a e) := by
  induction as generalizing ks with
  | nil => cases ks <;> exact G.zero e
  | cons a as ih =>
    cases ks with
    | nil => exact G.zero e
    | cons k ks =>
      simp only [List.map_cons,ringSum,sectionSum,G.add,G.mul,ih]

/-- Dimensions are expressed by the existence of an independent family
of maximal size. Representatives in R are independent modulo Ann(e). -/
def freeInQuotient (as : List R) : Prop :=
  ∀ ks : List K, ks.length = as.length →
    cls G e (ringSum G ks as) = cls G e 0 → ∀ k ∈ ks, k = 0

def freeInSections (us : List W) : Prop :=
  ∀ ks : List K, ks.length = us.length → sectionSum G ks us = 0 → ∀ k ∈ ks, k = 0

theorem preservesIndependence (as : List R) (h : freeInQuotient G e as) :
    freeInSections G (as.map fun a => G.act a e) := by
  intro ks len vanish
  apply h ks (by simpa only [List.length_map] using len)
  rw [ann,preservesSum]
  exact vanish

theorem singletonFree (a : R) (h : G.act a e ≠ 0) : freeInQuotient G e [a] := by
  intro ks len vanish
  cases ks with
  | nil => simp at len
  | cons k ks =>
    have nil : ks = [] := by simpa using len
    subst ks
    rw [ann] at vanish
    simp only [ringSum, Lean.Grind.Semiring.add_zero] at vanish
    have hk : k = 0 := by
      apply Classical.byContradiction
      intro nz
      have inv := Lean.Grind.Field.mul_inv_cancel nz
      have cancel : G.scalar k⁻¹ * (G.scalar k * a) = a := by
        rw [← Lean.Grind.Semiring.mul_assoc,
          Lean.Grind.CommSemiring.mul_comm (G.scalar k⁻¹), ← G.preserveMul,
          inv,G.preserveOne,Lean.Grind.Semiring.one_mul]
      apply h
      calc
        G.act a e = G.act (G.scalar k⁻¹ * (G.scalar k * a)) e := by rw [cancel]
        _ = 0 := by rw [G.mul,vanish,G.kill]
    simpa using hk

def rank {A : Type} (free : List A → Prop) (space : A → Prop) (n : Int) : Prop :=
  (∃ xs : List A, (∀ x ∈ xs, space x) ∧ free xs ∧ (xs.length:Int) = n) ∧
  ∀ xs : List A, (∀ x ∈ xs, space x) → free xs → (xs.length:Int) ≤ n

def dualPiece (n : Int) (u : W) : Prop :=
  G.piece n u ∧ ∃ f : Dual G e, f.val (cls G e 1) = u

theorem comparison {n j x y : Int} (he : G.piece j e)
    (src : rank (freeInQuotient G e) (G.ringPiece n) x)
    (dst : rank (freeInSections G) (dualPiece G e (n+j)) y) :
    x ≤ y := by
  obtain ⟨as,h,F,eq⟩ := src.1
  have imem : ∀ u ∈ as.map (fun a => G.act a e), dualPiece G e (n+j) u := by
    intro u hu
    obtain ⟨a,ha,rfl⟩ := List.mem_map.mp hu
    exact ⟨G.shift (h a ha) he,(finiteDual G e _).mpr (cyclicImage G e a)⟩
  have bound := dst.2 _ imem (preservesIndependence G e as F)
  rw [List.length_map,eq] at bound
  exact bound

theorem dualBound {n x y : Int}
    (src : rank (freeInSections G) (dualPiece G e n) x)
    (dst : rank (freeInSections G) (G.piece n) y) : x ≤ y := by
  obtain ⟨us,h,F,eq⟩ := src.1
  rw [← eq]
  exact dst.2 us (fun u hu => (h u hu).1) F

/-- Hilbert data for the annihilator subscheme. Here p is its arithmetic
genus minus one. The second polynomial is the duality input. -/
structure Profile (a : Nat) (p : Int) where
  start : Int
  coordinate : ∀ n, start ≤ n →
    rank (freeInQuotient G e) (G.ringPiece n) ((a:Int)*n-p)
  canonical : ∀ n, start ≤ n →
    rank (freeInSections G) (dualPiece G e n) ((a:Int)*n+p)

variable {a : Nat} {p d r : Int}

theorem positiveDegree (h : Profile G e a p) (ne : e ≠ 0) : 0 < a := by
  apply Classical.byContradiction
  intro nz
  have a0 : a = 0 := by omega
  subst a
  obtain ⟨xs,_,_,eq⟩ := (h.canonical h.start (Int.le_refl _)).1
  simp only [Int.natCast_zero,Int.zero_mul,Int.zero_add] at eq
  apply ne
  apply G.noTailTorsion
  refine ⟨h.start,?_⟩
  intro n hn f hf
  apply Classical.byContradiction
  intro nf
  have inc : ∀ x ∈ [f], G.ringPiece n x := by simpa using hf
  have bound := (h.coordinate n hn).2 _ inc (singletonFree G e f nf)
  simp at bound
  omega

theorem degreeBound (h : Profile G e a p)
    {q t : Int} (ambient : ∀ n, t ≤ n →
      rank (freeInSections G) (G.piece n) (d*n+q)) :
    (a:Int) ≤ d := by
  let n := max (max h.start t) (max (q-p+1) 1)
  have lo : h.start ≤ n ∧ t ≤ n ∧ q-p < n ∧ 0 < n := by unfold n; omega
  have dim := dualBound G e (h.canonical n lo.1) (ambient n lo.2.1)
  apply Classical.byContradiction
  intro bad
  have le := Int.mul_le_mul_of_nonneg_right (show d+1 ≤ (a:Int) by omega)
    (show 0 ≤ n by omega)
  rw [Int.add_mul,Int.one_mul] at le
  omega

theorem twistBound (h : Profile G e a p) (he : G.piece (-r) e) :
    r*(a:Int) ≤ 2*p := by
  let n := max h.start (h.start+r)
  have lo : h.start ≤ n ∧ h.start ≤ n + -r := by unfold n; omega
  have dim := comparison G e he (h.coordinate n lo.1) (h.canonical (n + -r) lo.2)
  rw [Int.mul_add,Int.mul_neg,Int.mul_comm (a:Int) r] at dim
  omega

/-- The ambient Hilbert polynomial, finite-duality profiles and geometric
hyperplane cuts are sufficient. There is no hypothesis comparing the degree
of a subcurve to d or bounding the twist r. -/
structure Profiles (d : Int) : Prop where
  ambient : ∃ q t : Int, ∀ n, t ≤ n →
    rank (freeInSections G) (G.piece n) (d*n+q)
  cyclic : ∀ j u, G.piece j u → u ≠ 0 →
    ∃ (i : Nat) (z : Int), Nonempty (Profile G u i z) ∧
      (0 < i → Nonempty (Genus.HilbertCut i z))

theorem obstruction (P : Profiles G d) (he : G.piece (-r) e) (ne : e ≠ 0) :
    DualityObstruction r d := by
  obtain ⟨q,t,amb⟩ := P.ambient
  obtain ⟨a,p,⟨h⟩,cut⟩ := P.cyclic (-r) e he ne
  have pos := positiveDegree G e h ne
  exact ⟨a,p,pos,degreeBound G e h amb,cut pos,twistBound G e h he⟩

theorem vanishing (P : Profiles G d) (he : G.piece (-r) e)
    (hd : 0 < d) (hr : 3*d+11 ≤ r) : e = 0 :=
  Classical.byContradiction (fun n => dualityExclusion hd hr (obstruction G e P he n))

/-- The left exact sequence on sections for a chosen presentation b.
Each class in the same hull is given by a nonzero vector in V. The line
map is invariant under rescaling. The residue maps into the degree -r
piece and its kernel is the image of constants. -/
structure Sequence (B H L V : Type) (r : Int) (U : B → H) (line : B → L) (b : B)
    (G : Graded K R W) where
  zero : V
  scale : K → V → V
  scaleZero : ∀ v, scale 0 v = zero
  scaleOne : ∀ v, scale 1 v = v
  project : V → L
  invariant : ∀ k v, k ≠ 0 → v ≠ zero → project (scale k v) = project v
  representative : B → V
  nz : ∀ c, U b = U c → representative c ≠ zero
  represents : ∀ c, U b = U c → project (representative c) = line c
  residue : V → W
  target : ∀ v, G.piece (-r) (residue v)
  exactAt : ∀ v, residue v = 0 ↔ ∃ k, v = scale k (representative b)

variable {B H L V : Type} {U : B → H} {line : B → L} {b c : B}

theorem kernelLine (S : Sequence B H L V r U line b G)
    (same : U b = U c) (zero : S.residue (S.representative c) = 0) :
    line b = line c := by
  obtain ⟨k,h⟩ := (S.exactAt _).mp zero
  have nk : k ≠ 0 := by
    intro eq
    rw [eq,S.scaleZero] at h
    exact S.nz c same h
  rw [← S.represents c same,h,S.invariant k _ nk (S.nz b rfl),S.represents b rfl]

theorem spansGlobal (P : Profiles G d) (S : Sequence B H L V r U line b G)
    (hd : 0 < d) (hr : 3*d+11 ≤ r) (v : V) :
    ∃ k, v = S.scale k (S.representative b) :=
  (S.exactAt v).mp (vanishing G _ P (S.target v) hd hr)

/-- The data are fiberwise in b. The coefficient field, coordinate ring
and module can vary along the family. The profiles are uniform in the
degree of the source section and independent of the choice of twist. -/
def SectionData (r d : Int) (U : B → H) (line : B → L) : Prop :=
  ∀ b : B, ∃ (K R W V : Type) (_ : Field K) (_ : CommRing R) (_ : AddCommGroup W)
    (G : Graded K R W), Profiles G d ∧ Nonempty (Sequence B H L V r U line b G)

theorem twoSections (data : SectionData r d U line) (b c : B)
    (same : U b = U c) (different : line b ≠ line c) : DualityObstruction r d := by
  obtain ⟨K',R',W',V',f,g,h,G',P,⟨S⟩⟩ := data b
  apply obstruction G' (S.residue (S.representative c)) P (S.target _)
  intro z
  exact different (kernelLine G' S same z)

theorem lineUnique (data : SectionData r d U line) (hd : 0 < d) (hr : 3*d+11 ≤ r)
    (same : U b = U c) : line b = line c :=
  Classical.byContradiction (fun ne =>
    dualityExclusion hd hr (twoSections data b c same ne))


/-!
## An alternative source of the two Hilbert functions

Use a finite map to the projective line induced by two forms of a common
positive degree m. A summand O(b) contributes the entry t = b+1. Its
dual with values in O(-2) contributes -t. We allow an arbitrary residue
modulo m, since one cannot assume that degree one is base point free.
-/

def euler : List Int → Int
  | [] => 0
  | t :: ts => t + euler ts

def sections (q : Int) : List Int → Int
  | [] => 0
  | t :: ts => max 0 (q+t) + sections q ts

def dualSections (q : Int) : List Int → Int
  | [] => 0
  | t :: ts => max 0 (q-t) + dualSections q ts

theorem eventuallyLinear (q : Int) (ts : List Int)
    (lo : ∀ t ∈ ts, -q ≤ t ∧ t ≤ q) :
    sections q ts = (ts.length:Int)*q + euler ts ∧
    dualSections q ts = (ts.length:Int)*q - euler ts := by
  induction ts with
  | nil => simp [sections,dualSections,euler]
  | cons t ts ih =>
    obtain ⟨a,b⟩ := ih (fun _ h => lo _ (List.mem_cons_of_mem _ h))
    have bound := lo t (List.mem_cons_self ..)
    simp only [sections,dualSections,euler,List.length_cons,
      Int.natCast_succ,Int.add_mul,Int.one_mul,a,b]
    omega

/-- The splitting type is recorded for each twist c with |c| < m.
The two ranks come from the same summands, using finite duality at -c
for the canonical module. The Euler input is the curve Riemann–Roch law.
A common lower bound allows passage to the saturated sections in high degrees. -/
structure Splitting (a : Nat) (p : Int) where
  m : Int
  pos : 0 < m
  threshold : Int
  terms : Int → List Int
  count : ∀ c, -m < c → c < m → ((terms c).length:Int) = (a:Int)*m
  chi : ∀ c, -m < c → c < m → euler (terms c) = (a:Int)*c-p
  bound : ∀ c, -m < c → c < m → ∀ t ∈ terms c, -threshold ≤ t ∧ t ≤ threshold
  source : ∀ q c, threshold ≤ q → 0 ≤ c → c < m →
    rank (freeInQuotient G e) (G.ringPiece (q*m+c)) (sections q (terms c))
  dual : ∀ q c, threshold ≤ q → 0 ≤ c → c < m →
    rank (freeInSections G) (dualPiece G e (q*m+c)) (dualSections q (terms (-c)))

theorem fromSplitting (S : Splitting G e a p) (n : Int) (hn : S.threshold*S.m ≤ n) :
    rank (freeInQuotient G e) (G.ringPiece n) ((a:Int)*n-p) ∧
    rank (freeInSections G) (dualPiece G e n) ((a:Int)*n+p) := by
  let q := n / S.m
  let c := n % S.m
  have pos := S.pos
  have large : S.threshold ≤ q := (Int.le_ediv_iff_mul_le pos).mpr hn
  have lo : 0 ≤ c := Int.emod_nonneg n (by omega)
  have hi : c < S.m := Int.emod_lt_of_pos n pos
  have dec : q*S.m+c = n := Int.ediv_mul_add_emod n S.m
  have bound (i : Int) (il : -S.m < i) (ih : i < S.m) :
      ∀ t ∈ S.terms i, -q ≤ t ∧ t ≤ q := by
    intro t ht
    have := S.bound i il ih t ht
    omega
  have H := S.source q c large lo hi
  have J := S.dual q c large lo hi
  have s := (eventuallyLinear q _ (bound c (by omega) hi)).1
  have u := (eventuallyLinear q _ (bound (-c) (by omega) (by omega))).2
  rw [S.count c (by omega) hi,S.chi c (by omega) hi] at s
  rw [S.count (-c) (by omega) (by omega),S.chi (-c) (by omega) (by omega)] at u
  rw [dec,s, show (a:Int)*S.m*q + ((a:Int)*c-p) = (a:Int)*n-p by
    rw [←dec]; grind] at H
  rw [dec,u, show (a:Int)*S.m*q - ((a:Int)*(-c)-p) = (a:Int)*n+p by
    rw [←dec]; grind] at J
  exact ⟨H,J⟩

def profileOfSplitting (S : Splitting G e a p) : Profile G e a p where
  start := S.threshold * S.m
  coordinate n hn := (fromSplitting G e S n hn).1
  canonical n hn := (fromSplitting G e S n hn).2

theorem profilesOfSplittings
    (ambient : ∃ q t : Int, ∀ n, t ≤ n →
      rank (freeInSections G) (G.piece n) (d*n+q))
    (cyclic : ∀ j u, G.piece j u → u ≠ 0 →
      ∃ (i : Nat) (z : Int), Nonempty (Splitting G u i z) ∧
        (0 < i → Nonempty (Genus.HilbertCut i z))) : Profiles G d := by
  refine ⟨ambient,?_⟩
  intro j u h ne
  obtain ⟨i,z,⟨split⟩,cut⟩ := cyclic j u h ne
  exact ⟨i,z,⟨profileOfSplitting G u split⟩,cut⟩


/-- Checking the kernel on an affine cover. The rings O and their
modules X may vary between opens. On an intersection, the injection
of functions is faithful. The final input identifies compatible local
functions with scalars on P. -/
structure Cover (K V W : Type) [AddCommGroup W]
    (residue : V → W) (constant : K → V) where
  I : Type
  O : I → Type
  X : I → Type
  onOpen : ∀ i, V → X i
  sep : ∀ v w, (∀ i, onOpen i v = onOpen i w) → v = w
  inc : ∀ i, O i → X i
  scalar : ∀ i, K → O i
  restrictConst : ∀ i k, onOpen i (constant k) = inc i (scalar i k)
  kernel : ∀ v, residue v = 0 ↔ ∀ i, ∃ f, onOpen i v = inc i f
  O₂ : I → I → Type
  X₂ : I → I → Type
  inc₂ : ∀ i j, O₂ i j → X₂ i j
  mono : ∀ i j u v, inc₂ i j u = inc₂ i j v → u = v
  l : ∀ i j, O i → O₂ i j
  r : ∀ i j, O j → O₂ i j
  l' : ∀ i j, X i → X₂ i j
  r' : ∀ i j, X j → X₂ i j
  leftSquare : ∀ i j f, l' i j (inc i f) = inc₂ i j (l i j f)
  rightSquare : ∀ i j f, r' i j (inc j f) = inc₂ i j (r i j f)
  agree : ∀ i j v, l' i j (onOpen i v) = r' i j (onOpen j v)
  constants : ∀ f : (i : I) → O i, (∀ i j, l i j (f i) = r i j (f j)) →
    ∃ k, ∀ i, f i = scalar i k

omit [Field K] in
theorem coverExact {residue : V → W} {constant : K → V}
    (D : Cover K V W residue constant) (v : V) :
    residue v = 0 ↔ ∃ k, v = constant k := by
  rw [D.kernel]
  constructor
  · intro h
    let f := fun i => Classical.choose (h i)
    have hf (i) : D.onOpen i v = D.inc i (f i) := Classical.choose_spec (h i)
    have match₂ (i j) : D.l i j (f i) = D.r i j (f j) := by
      apply D.mono
      rw [←D.leftSquare, ←D.rightSquare, ←hf, ←hf, D.agree]
    obtain ⟨k,hk⟩ := D.constants f match₂
    refine ⟨k,D.sep v _ ?_⟩
    intro i
    rw [hf, hk,D.restrictConst]
  · rintro ⟨k,rfl⟩ i
    exact ⟨D.scalar i k,D.restrictConst i k⟩

end MSW.DualSections
