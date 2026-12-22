import Evaluation

/-!
# Lifting isomorphisms of the neutral cokernel in Theorem 8.1

The objects can be sheaves. All morphisms in this argument are global.
We use only composition, zero and differences in a preadditive category.
The local and global Hom groups for an ideal can be very different.

For A = I_Z and L = O(-r) use a resolution P₂ → P₁ → P₀ → A.
The inputs at the first two terms of Hom(P•, L) are exactness statements.
In applying this to sheaves the twists must be chosen so this complex
computes the required Hom and Ext groups. The lifting test at P₀ is
formulated on individual generators. No projectivity assumption on
the category of coherent sheaves is needed.
-/
namespace MSW.Cokernel

structure Category where
  Obj : Type
  Hom : Obj → Obj → Type
  id : ∀ A, Hom A A
  zero : ∀ {A B}, Hom A B
  comp : ∀ {A B C}, Hom B C → Hom A B → Hom A C
  sub : ∀ {A B}, Hom A B → Hom A B → Hom A B
  assoc : ∀ {A B C D} (h : Hom C D) (g : Hom B C) (f : Hom A B),
    comp (comp h g) f = comp h (comp g f)
  left : ∀ {A B} (f : Hom A B), comp (id B) f = f
  right : ∀ {A B} (f : Hom A B), comp f (id A) = f
  zeroLeft : ∀ {A B C} (f : Hom A B), comp (zero (B:=C)) f = zero
  zeroRight : ∀ {A B C} (f : Hom B C), comp f (zero (A:=A)) = zero
  subLeft : ∀ {A B C} (g h : Hom B C) (f : Hom A B),
    comp (sub g h) f = sub (comp g f) (comp h f)
  subRight : ∀ {A B C} (g : Hom B C) (f h : Hom A B),
    comp g (sub f h) = sub (comp g f) (comp g h)
  subZero : ∀ {A B} (f : Hom A B), sub f zero = f
  eq : ∀ {A B} (f g : Hom A B), sub f g = zero ↔ f = g

variable {C : Category} {L A B X Y T : C.Obj}

structure Short (i : C.Hom L B) (q : C.Hom B Y) : Prop where
  vanish : C.comp q i = C.zero
  mono : ∀ {D} (a b : C.Hom D L), C.comp i a = C.comp i b → a = b
  kernel : ∀ {D} (u : C.Hom D B), C.comp q u = C.zero → ∃ v, C.comp i v = u

structure Resolution (C : Category) (A : C.Obj) where
  P₀ : C.Obj
  P₁ : C.Obj
  P₂ : C.Obj
  p : C.Hom P₀ A
  d : C.Hom P₁ P₀
  e : C.Hom P₂ P₁
  pd : C.comp p d = C.zero
  de : C.comp d e = C.zero
  epic : ∀ {D} (a b : C.Hom A D), C.comp a p = C.comp b p → a = b
  descend : ∀ {D} (w : C.Hom P₀ D), C.comp w d = C.zero → ∃ g, C.comp g p = w

/-- The vanishings in degrees zero and one on the Hom complex. -/
structure Acyclic (R : Resolution C A) (L : C.Obj) : Prop where
  hom : ∀ v : C.Hom R.P₀ L, C.comp v R.d = C.zero → v = C.zero
  ext : ∀ u : C.Hom R.P₁ L, C.comp u R.e = C.zero → ∃ v, C.comp v R.d = u

/-- The universal property of a sum of generating twists and surjectivity
on each individual twist, e.g. from the H¹ vanishing for L on that twist. -/
structure Generators (P : C.Obj) (q : C.Hom B Y) where
  index : Type
  line : index → C.Obj
  incl : ∀ k, C.Hom (line k) P
  assemble : ∀ u : ∀ k, C.Hom (line k) B, ∃ f : C.Hom P B, ∀ k, C.comp f (incl k) = u k
  detect : ∀ f g : C.Hom P Y, (∀ k, C.comp f (incl k) = C.comp g (incl k)) → f = g
  onto : ∀ k (u : C.Hom (line k) Y), ∃ v, C.comp q v = u

variable {i : C.Hom L B} {q : C.Hom B Y} {R : Resolution C A}

theorem generatorLift (G : Generators T q) (u : C.Hom T Y) :
    ∃ w, C.comp q w = u := by
  let f (k : G.index) := Classical.choose (G.onto k (C.comp u (G.incl k)))
  obtain ⟨w,h⟩ := G.assemble f
  refine ⟨w,G.detect _ _ (fun k => ?_)⟩
  rw [C.assoc,h]
  exact Classical.choose_spec (G.onto k (C.comp u (G.incl k)))

theorem noHom (h : Acyclic R L) (f : C.Hom A L) : f = C.zero := by
  apply R.epic
  rw [C.zeroLeft]
  apply h.hom
  rw [C.assoc,R.pd,C.zeroRight]

theorem cancel (s : Short i q) (h : Acyclic R L)
    (a b : C.Hom A B) (agree : C.comp q a = C.comp q b) : a = b := by
  have k : C.comp q (C.sub a b) = C.zero := by
    rw [C.subRight,C.eq]
    exact agree
  obtain ⟨w,hw⟩ := s.kernel _ k
  rw [noHom h w, C.zeroRight] at hw
  exact (C.eq _ _).mp hw.symm

/-- The initial lift on the generators has an obstruction on the relations.
A coboundary correction kills it and hence descends to the ideal. -/
theorem lift (s : Short i q) (h : Acyclic R L) (G : Generators R.P₀ q)
    (a : C.Hom A Y) : ∃ f, C.comp q f = a := by
  obtain ⟨w,hw⟩ := generatorLift G (C.comp a R.p)
  have k : C.comp q (C.comp w R.d) = C.zero := by
    rw [← C.assoc,hw,C.assoc,R.pd,C.zeroRight]
  obtain ⟨u,hu⟩ := s.kernel _ k
  have cycle : C.comp u R.e = C.zero := by
    apply s.mono
    rw [← C.assoc,hu,C.assoc,R.de,C.zeroRight,C.zeroRight]
  obtain ⟨v,hv⟩ := h.ext u cycle
  have corrected : C.comp (C.sub w (C.comp i v)) R.d = C.zero := by
    rw [C.subLeft,C.assoc,hv,hu,C.eq]
  obtain ⟨f,hf⟩ := R.descend _ corrected
  refine ⟨f,R.epic _ _ ?_⟩
  rw [C.assoc,hf,C.subRight,← C.assoc q i v,s.vanish,C.zeroLeft,C.subZero,hw]

theorem uniqueLift (s : Short i q) (h : Acyclic R L) (G : Generators R.P₀ q)
    (a : C.Hom A Y) :
    ∃ f, C.comp q f = a ∧ ∀ g, C.comp q g = a → g = f := by
  obtain ⟨f,hf⟩ := lift s h G a
  exact ⟨f,hf,fun g hg => cancel s h _ _ (hg.trans hf.symm)⟩

structure Iso (C : Category) (A B : C.Obj) where
  to : C.Hom A B
  back : C.Hom B A
  src : C.comp back to = C.id A
  tgt : C.comp to back = C.id B

variable {K : C.Obj} {k : C.Hom K A} {p : C.Hom A X} {S : Resolution C B}

/-- Inverse equations of two squares above inverse quotient maps, obtained
by cancellation at the middle terms. -/
theorem inverseMiddle (s : Short k p) (h : Acyclic R K)
    (f : C.Hom A B) (g : C.Hom B A) (a : C.Hom X Y) (b : C.Hom Y X)
    (u : C.comp q f = C.comp a p) (v : C.comp p g = C.comp b q)
    (inv : C.comp b a = C.id X) : C.comp g f = C.id A := by
  apply cancel s h
  rw [← C.assoc,v,C.assoc,u,← C.assoc,inv,C.left,C.right]

theorem inverseKernel (s : Short k p)
    (f : C.Hom A B) (g : C.Hom B A) (a : C.Hom K L) (b : C.Hom L K)
    (u : C.comp i a = C.comp f k) (v : C.comp k b = C.comp g i)
    (inv : C.comp g f = C.id A) : C.comp b a = C.id K := by
  apply s.mono
  rw [← C.assoc,v,C.assoc,u,← C.assoc,inv,C.left,C.right]

/-- The quotient isomorphism has a compatible isomorphism on the kernels
as soon as an invertible middle square has been constructed. -/
theorem recoverKernel (s : Short k p) (t : Short i q)
    (u : Iso C X Y) (v : Iso C A B)
    (h : C.comp q v.to = C.comp u.to p)
    (g : C.comp p v.back = C.comp u.back q) :
    ∃ w : Iso C K L, C.comp i w.to = C.comp v.to k ∧
      C.comp k w.back = C.comp v.back i := by
  have f₁ : C.comp q (C.comp v.to k) = C.zero := by
    rw [← C.assoc,h,C.assoc,s.vanish,C.zeroRight]
  have f₂ : C.comp p (C.comp v.back i) = C.zero := by
    rw [← C.assoc,g,C.assoc,t.vanish,C.zeroRight]
  obtain ⟨a,ha⟩ := t.kernel _ f₁
  obtain ⟨b,hb⟩ := s.kernel _ f₂
  exact ⟨⟨a,b,inverseKernel s _ _ _ _ ha hb v.src,
      inverseKernel t _ _ _ _ hb ha v.tgt⟩,ha,hb⟩

/-- Two presentations with the same left object, as in Theorem 8.1.
The middle isomorphism, its inverse and the induced line automorphism
are constructed from the cokernel isomorphism. -/
theorem liftIso {j : C.Hom L A}
    (s : Short j p) (t : Short i q) (h : Acyclic R L) (h' : Acyclic S L)
    (G : Generators R.P₀ q) (G' : Generators S.P₀ p) (u : Iso C X Y) :
    ∃ v : Iso C A B, ∃ w : Iso C L L,
      C.comp q v.to = C.comp u.to p ∧ C.comp p v.back = C.comp u.back q ∧
      C.comp i w.to = C.comp v.to j ∧ C.comp j w.back = C.comp v.back i ∧
      (∀ f : C.Hom A B, C.comp q f = C.comp u.to p → f = v.to) ∧
      (∀ a : C.Hom L L, C.comp i a = C.comp v.to j → a = w.to) := by
  obtain ⟨f,hf,uniq⟩ := uniqueLift t h G (C.comp u.to p)
  obtain ⟨g,hg⟩ := lift s h' G' (C.comp u.back q)
  let v : Iso C A B :=
    ⟨f,g,inverseMiddle s h _ _ _ _ hf hg u.src,inverseMiddle t h' _ _ _ _ hg hf u.tgt⟩
  obtain ⟨w,hw,hw'⟩ := recoverKernel s t u v hf hg
  exact ⟨v,w,hf,hg,hw,hw',uniq,fun a ha => t.mono _ _ (ha.trans hw.symm)⟩

/-!
## The vanishings used above

In the long exact sequence for I_Z(r), the obstruction in degree one
is killed by evaluation. For higher degrees it suffices that the lower
cohomology of the finite scheme and the corresponding ambient cohomology
vanish. We keep the Serre-duality degrees explicit. Ext²(I_Z,L) controls
the opposite extension in the shifted triangle. Ext¹(I_Z,L) controls
changes of lift, and Hom(I_Z,L) controls strict uniqueness in the
unshifted diagram above.
-/

/-- Exact fragment of the long sequence of the ideal. The codomain
of the ambient comparison may already have been identified with zero. -/
structure Fragment (V W H : Type) (f : V → W) (z : H) where
  boundary : W → H
  vanish : ∀ v, boundary (f v) = z
  exactAt : ∀ x : H, ∃ w, boundary w = x

theorem cohomology {V W H : Type} {f : V → W} {z : H}
    (D : Fragment V W H f z) (surj : ∀ w, ∃ v, f v = w) (x : H) : x = z := by
  obtain ⟨w,rfl⟩ := D.exactAt x
  obtain ⟨v,rfl⟩ := surj w
  exact D.vanish v

theorem higherCohomology {V W H : Type} {f : V → W} {z : H}
    (D : Fragment V W H f z) (v : V) (points : ∀ w w' : W, w = w') (x : H) :
    x = z := cohomology D (fun w => ⟨v,points _ w⟩) x

/-- Only the detecting direction of duality is needed. A class is zero
if all traces against the complementary cohomology group vanish. -/
structure Detects (U H : Type) (z : H) (zeroClass : U → Prop) where
  scalar : Type
  zero : scalar
  trace : U → H → scalar
  traceZero : ∀ u, trace u z = zero
  detects : ∀ u, (∀ v, trace u v = zero) → zeroClass u

theorem pairingVanishes {U H : Type} {z : H} {zeroClass : U → Prop}
    (T : Detects U H z zeroClass) (h : ∀ v, v = z) (u : U) : zeroClass u := by
  apply T.detects
  intro v
  rw [h v, T.traceZero]

abbrev Cycle₀ (R : Resolution C A) (L : C.Obj) :=
  {v : C.Hom R.P₀ L // C.comp v R.d = C.zero}

abbrev Cycle₁ (R : Resolution C A) (L : C.Obj) :=
  {v : C.Hom R.P₁ L // C.comp v R.e = C.zero}

structure Serre (R : Resolution C A) (L : C.Obj) (H₂ H₃ : Type) (z₂ : H₂) (z₃ : H₃) where
  hom : Detects (Cycle₀ R L) H₃ z₃ (fun v => v.val = C.zero)
  ext : Detects (Cycle₁ R L) H₂ z₂ (fun u => ∃ v, C.comp v R.d = u.val)

theorem acyclic {H₂ H₃ : Type} {z₂ : H₂} {z₃ : H₃}
    (D : Serre R L H₂ H₃ z₂ z₃)
    (v₂ : ∀ x, x = z₂) (v₃ : ∀ x, x = z₃) : Acyclic R L where
  hom v hv := pairingVanishes D.hom v₃ ⟨v,hv⟩
  ext u hu := pairingVanishes D.ext v₂ ⟨u,hu⟩

theorem opposite {V W H₁ E₂ : Type} {z : H₁} {f : V → W} {zeroClass : E₂ → Prop}
    (D : Fragment V W H₁ f z) (eval : ∀ w, ∃ v, f v = w)
    (pdual : Detects E₂ H₁ z zeroClass) (u : E₂) : zeroClass u :=
  pairingVanishes pdual (cohomology D eval) u

/-- At each generating twist, surjectivity follows from exactness at
the last Hom term and vanishing of the next cohomology group. -/
def generatorsFromVanishing {I : Type} (line : I → C.Obj)
    (incl : ∀ j, C.Hom (line j) T)
    (assemble : ∀ u : ∀ j, C.Hom (line j) B, ∃ f : C.Hom T B, ∀ j, C.comp f (incl j) = u j)
    (detect : ∀ f g : C.Hom T Y, (∀ j, C.comp f (incl j) = C.comp g (incl j)) → f = g)
    (H : I → Type) (z : ∀ j, H j)
    (δ : ∀ j, C.Hom (line j) Y → H j)
    (exactAt : ∀ j u, δ j u = z j → ∃ v, C.comp q v = u)
    (vanish : ∀ j x, x = z j) : Generators T q where
  index := I
  line := line
  incl := incl
  assemble := assemble
  detect := detect
  onto j u := exactAt j u (vanish j _)

/-- Scalar action on a common ambient space of sections, after
rigidifying the two rank-one ideals. The first coordinate map records
sections in A and the second in B. The left action is by transport of
ideal isomorphisms. The right action is by pullback on the line. -/
structure Frames (C : Category) (A B L : C.Obj) (K : Type)
    [Lean.Grind.CommRing K] (m : Nat) where
  src : C.Hom L A → Evaluation.Vec K m
  tgt : C.Hom L B → Evaluation.Vec K m
  transport : ∀ (v : Iso C A B) (s : C.Hom L A),
    ∃ a : K, Evaluation.invble a ∧ tgt (C.comp v.to s) = Evaluation.sc a (src s)
  pull : ∀ (w : Iso C L L) (s : C.Hom L B),
    ∃ b : K, Evaluation.invble b ∧ tgt (C.comp s w.to) = Evaluation.sc b (tgt s)

theorem supportLine {j : C.Hom L A} {K : Type} [Lean.Grind.CommRing K] {m : Nat}
    (s : Short j p) (t : Short i q) (h : Acyclic R L) (h' : Acyclic S L)
    (G : Generators R.P₀ q) (G' : Generators S.P₀ p) (u : Iso C X Y)
    (D : Frames C A B L K m) :
    ∃ a : K, Evaluation.invble a ∧ Evaluation.sc a (D.src j) = D.tgt i := by
  obtain ⟨v,w,_,_,comm,_⟩ := liftIso s t h h' G G' u
  obtain ⟨a,⟨a',ha⟩,eqA⟩ := D.transport v j
  obtain ⟨b,⟨b',hb⟩,eqB⟩ := D.pull w i
  rw [comm,eqA] at eqB
  refine ⟨b'*a,⟨a'*b,?_⟩,?_⟩
  · calc
      _ = (a'*a)*(b'*b) := by grind
      _ = 1 := by rw [ha,hb]; grind
  · funext k
    have e : a*D.src j k = b*D.tgt i k := congrFun eqB k
    unfold Evaluation.sc
    calc
      _ = b'*(a*D.src j k) := by grind
      _ = (b'*b)*D.tgt i k := by rw [e]; grind
      _ = D.tgt i k := by rw [hb]; grind


/-- Once the two supports are in the same normalized incidence chart,
an arbitrary isomorphism of cokernels identifies their coordinates. -/
theorem sameSupport {j : C.Hom L A} {K : Type} [Lean.Grind.CommRing K] {m n : Nat}
    (s : Short j p) (t : Short i q) (h : Acyclic R L) (h' : Acyclic S L)
    (G : Generators R.P₀ q) (G' : Generators S.P₀ p) (u : Iso C X Y)
    (D : Frames C A B L K m) (loc : Evaluation.Local K)
    {P : Evaluation.Vec K m → Prop} (chart : Evaluation.Chart n P)
    (hx : Evaluation.Rep chart (D.src j)) (hy : Evaluation.Rep chart (D.tgt i)) :
    D.src j = D.tgt i := by
  obtain ⟨_,_,eq⟩ := supportLine s t h h' G G' u D
  exact (Evaluation.representativeUnique loc chart hx hy eq).2

end MSW.Cokernel
