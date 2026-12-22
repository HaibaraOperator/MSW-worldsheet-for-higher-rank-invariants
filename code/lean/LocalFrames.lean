import ChargedGeometry

/-!
# From a pair of principal opens to the point defect

Suppose multiplication by a power of each parameter factors through a
reflexive module. These factorizations are obtained, for instance, by
clearing denominators in two local frames. We construct the filtration of
the defect of evaluation F → F** and control the quotient F**/F. The same
argument applies to an ideal on the support surface. The exponents need
not agree. We work with explicit maps, without a localization library.
-/
namespace MSW.LocalFrames
open Lean.Grind MSW.Hull

variable {R : Type} [CommRing R] {A B : Hull.Mod R} {x y : R}

def Factors (A : Hull.Mod R) (x : R) (m : Nat) : Prop :=
  ∃ (P : Hull.Mod R) (u : Hom A P) (v : Hom P A),
    Reflexive P ∧ ∀ a, v.app (u.app a) = A.act (x^m) a

/-- Rank-one frames after clearing denominators. -/
theorem rankOne {m : Nat} (s : Form A) (e : A.elt)
    (frame : ∀ a, A.act (s.app a) e = A.act (x^m) a) : Factors A x m := by
  let v : Hom (ring R) A :=
    ⟨fun t => A.act t e,fun r t => A.add r t e,fun r t => A.mul r t e⟩
  exact ⟨ring R,s,v,unitReflexive R,frame⟩

theorem regularPower (h : Regular A x) (m : Nat) : Regular A (x^m) := by
  induction m with
  | zero =>
    intro a b e
    rw [show x^0=1 by grind,A.one,A.one] at e
    exact e
  | succ m ih =>
    intro a b e
    rw [show x^(m+1)=x^m*x by grind,A.mul,A.mul] at e
    exact h _ _ (ih _ _ e)

/-- Injectivity follows already on one chart when its parameter acts regularly. -/
theorem evaluationMono {m : Nat} (reg : Regular A x) (f : Factors A x m) :
    Mono (ev A) := by
  obtain ⟨P,u,v,refP,eq⟩ := f
  intro a b h
  have e : (ev P).app (u.app a) = (ev P).app (u.app b) :=
    congrArg (transpose (transpose u)).app h
  apply regularPower reg m
  rw [←eq,←eq,refP.1 _ _ e]

/-- Applying a double dual to a cleared frame makes a power of x lift. -/
theorem powerLift {m : Nat} (f : Factors A x m) (b : (dual (dual A)).elt) :
    ∃ a, (ev A).app a = (dual (dual A)).act (x^m) b := by
  obtain ⟨P,u,v,refP,eq⟩ := f
  obtain ⟨p,h⟩ := refP.2 ((transpose (transpose u)).app b)
  refine ⟨v.app p,?_⟩
  change (transpose (transpose v)).app ((ev P).app p) = _
  rw [h]
  apply homExt
  intro s
  change b.app (comp (comp s v) u) = (x^m : R)*b.app s
  have id : comp (comp s v) u = (dual A).act (x^m) s := by
    apply homExt
    intro a
    change s.app (v.app (u.app a)) = (x^m : R)*s.app a
    rw [eq]
    exact s.linear _ _
  rw [id]
  exact b.linear _ _

/-- If the two pure powers annihilate a class, every monomial of
total degree m+n annihilates that class as well. -/
theorem mixed (i : Hom A B) (b : B.elt) (m n : Nat)
    (l : ∃ a, i.app a = B.act (x^m) b)
    (r : ∃ a, i.app a = B.act (y^n) b) :
    level i x y (m+n) b := by
  induction m generalizing n b with
  | zero =>
    obtain ⟨a,h⟩ := l
    rw [show x^0=1 by grind,B.one] at h
    rw [←h]
    exact levelImage _ _ _ _ _
  | succ m ih =>
    induction n generalizing b with
    | zero =>
      obtain ⟨a,h⟩ := r
      rw [show y^0=1 by grind,B.one] at h
      rw [←h]
      exact levelImage _ _ _ _ _
    | succ n jh =>
      rw [show m+1+(n+1)=m+(n+1)+1 by omega,level]
      constructor
      · apply ih
        · rw [←B.mul,show x^m*x=x^(m+1) by grind]
          exact l
        · rw [actComm B (y^(n+1)) x]
          obtain ⟨a,h⟩ := r
          exact ⟨A.act x a,by rw [i.linear,h]⟩
      · rw [show m+(n+1)=m+1+n by omega]
        apply jh
        · rw [actComm B (x^(m+1)) y]
          obtain ⟨a,h⟩ := l
          exact ⟨A.act y a,by rw [i.linear,h]⟩
        · rw [←B.mul,show y^n*y=y^(n+1) by grind]
          exact r

theorem finiteDefect {m n : Nat} (reg : Regular A x)
    (fx : Factors A x m) (fy : Factors A y n) : Tower x y (ev A) :=
  fromPower (evaluationMono reg fx) (m+n)
    (fun b => mixed (ev A) b m n (powerLift fx b) (powerLift fy b))

/-- A map which is invertible on both principal opens. The inverse
matrices are supplied only after clearing powers of the parameters. -/
def InverseOff (i : Hom A B) (x : R) (m : Nat) : Prop :=
  ∃ v : Hom B A, (∀ a, v.app (i.app a) = A.act (x^m) a) ∧
    ∀ b, i.app (v.app b) = B.act (x^m) b

theorem modification {m n : Nat} {i : Hom A B} (reg : Regular A x)
    (fx : InverseOff i x m) (fy : InverseOff i y n) : Tower x y i := by
  obtain ⟨u,l,r⟩ := fx
  obtain ⟨v,_,s⟩ := fy
  have mono : Mono i := by
    intro a b h
    apply regularPower reg m
    rw [←l,←l,h]
  exact fromPower mono (m+n) (fun b => mixed i b m n ⟨u.app b,r b⟩ ⟨v.app b,s b⟩)

theorem extendIso {m n : Nat} {i : Hom A B} (d : Depth A x y) (reg : Regular B x)
    (fx : InverseOff i x m) (fy : InverseOff i y n) : Iso i :=
  let t := modification d.first fx fy
  ⟨monoTower t,noPointExtension t d reg⟩

/-- One chart comes for free if the second parameter belongs to the ideal. -/
theorem idealFrame {μ : Form A} (mono : Mono μ) (c : A.elt) :
    Factors A (μ.app c) 1 := by
  apply rankOne μ c
  intro a
  apply mono
  rw [μ.linear,μ.linear]
  change (μ.app a:R)*μ.app c = (μ.app c:R)^1*μ.app a
  grind

theorem idealReflexive {C : Hull.Mod R} {μ : Form A} {res : Hom (ring R) C}
    {m : Nat} (c : A.elt) (d : Depth (ring R) x (μ.app c))
    (mono : Mono μ) (reg : Regular C x)
    (cut : ∀ b, res.app b = C.zero ↔ ∃ a, μ.app a = b)
    (fx : Factors A x m) : Reflexive A := by
  have h : Regular A x := by
    intro a b eq
    apply mono
    apply d.first
    rw [← μ.linear,← μ.linear,eq]
  exact QuotientFlag.curveReflexive d mono reg
    (fun a => (cut _).mpr ⟨a,rfl⟩) (fun b => (cut b).mp)
    (finiteDefect h fx (idealFrame mono c))

open MSW.PointQuotient

/-- The powers in the frames give explicit annihilators of the point
quotient, including for nonreduced supports. -/
theorem annihilates {m : Nat} {i : Hom (dual (dual A)) B}
    (onto : Onto i) (fx : Factors A x m)
    (z : (quotient (comp i (ev A))).elt) :
    (quotient (comp i (ev A))).act (x^m) z = (quotient (comp i (ev A))).zero := by
  obtain ⟨q,rfl⟩ := surjective (comp i (ev A)) z
  obtain ⟨b,rfl⟩ := onto q
  rw [← (projection _).linear,kernelImage,←i.linear]
  obtain ⟨a,e⟩ := powerLift fx b
  exact ⟨a,congrArg i.app e⟩

/-- The local step of Theorem 8.4 from cleared frames. No defect
filtrations for either map and no quotient are required as input. -/
theorem charged {I : Hull.Mod R} {i : Hom (dual (dual A)) (dual I)}
    {m n p q : Nat} (d : Depth (ring R) x y) (reg : Regular A x)
    (fx : Factors A x m) (fy : Factors A y n)
    (ix : InverseOff i x p) (iy : InverseOff i y q) :
    let j := comp i (ev A)
    Iso i ∧ Mono j ∧ Tower x y j ∧
    Onto (projection j) ∧
    (∀ b, (projection j).app b = (quotient j).zero ↔ ∃ a, j.app a = b) ∧
    ∀ z, (quotient j).act (x^m) z = (quotient j).zero ∧
      (quotient j).act (y^n) z = (quotient j).zero := by
  have h := dualDepth (dual A) d
  have iso := extendIso h (dualRegular I d.first) ix iy
  have t := Tower.join _ _ (finiteDefect reg fx fy) (modification h.first ix iy)
  exact ⟨iso,monoTower t,t,surjective _,kernelImage _,
    fun z => ⟨annihilates iso.2 fx z,annihilates iso.2 fy z⟩⟩

/-- With trivial ambient module the same construction produces the
neutral ideal and the canonically determined isomorphism F** ≃ R. -/
theorem neutral {i : Hom (dual (dual A)) (ring R)}
    {m n p q : Nat} (d : Depth (ring R) x y) (reg : Regular A x)
    (fx : Factors A x m) (fy : Factors A y n)
    (ix : InverseOff i x p) (iy : InverseOff i y q) :
    let j := comp i (ev A)
    Iso i ∧ Mono j ∧ Tower x y j ∧
    (∀ g : Hom (dual (dual A)) (ring R), comp g (ev A) = j → g = i) ∧
    ∀ z, (quotient j).act (x^m) z = (quotient j).zero ∧
      (quotient j).act (y^n) z = (quotient j).zero := by
  have h := dualDepth (dual A) d
  have iso := extendIso h d.first ix iy
  have t := Tower.join _ _ (finiteDefect reg fx fy) (modification h.first ix iy)
  obtain ⟨_,_,_,unique⟩ := canonicalHull t d (unitReflexive _)
  exact ⟨iso,monoTower t,t,fun g e => (unique g e).trans (unique i rfl).symm,
    fun z => ⟨annihilates iso.2 fx z,annihilates iso.2 fy z⟩⟩

end MSW.LocalFrames
