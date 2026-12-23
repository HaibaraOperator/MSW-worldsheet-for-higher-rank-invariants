# Two points on the first graph family of X5

[Calculation](CALCULATION.md) · [One point](GRAPH_POINT.md) · [Arithmetic and local tests](graph_two.py) · [Independent checks](verify.py)

Let $d=5a+1$ and take loss $i=a+1$ for $a=2,3,4$. We calculate twelve more terms. The main issue is the weight at two coincident points. The calculation uses a presentation of a sheaf on a rigid line, valid for cyclic and split quotients. It uses the given Hilbert polynomial throughout and no GV or PT data or change of stability. The geometric and local arguments are for independent review.

| $r$ | $d$ | $j$ | Power of $q$ | $\Omega=\overline\Omega$ |
|---:|---:|---:|---:|---:|
| 5 | 11 | 16 | $-11723/600$ | 1,276,236,798,842,000 |
| 6 | 11 | 22 | $-2129/60$ | −2,337,204,740,048,000 |
| 7 | 11 | 27 | $-49403/840$ | 3,859,463,090,474,000 |
| 8 | 11 | 32 | $-21797/240$ | 5,919,893,584,990,000 |
| 9 | 11 | 37 | $-47801/360$ | 8,595,377,958,466,000 |
| 10 | 11 | 43 | $-55787/300$ | −11,962,797,945,772,000 |
| 7 | 16 | 31 | $-45683/840$ | 20,660,688,505,177,875 |
| 8 | 16 | 39 | $-1262/15$ | −32,198,475,592,485,000 |
| 9 | 16 | 46 | $-44561/360$ | 47,313,871,078,957,125 |
| 10 | 16 | 54 | $-26191/150$ | 66,454,076,014,489,875 |
| 9 | 21 | 51 | $-4769/40$ | −121,017,632,361,747,282,000 |
| 10 | 21 | 61 | $-50327/300$ | 171,201,531,495,884,547,750 |

## Section and genus bounds

The [fixed-charge map tests](CALCULATION.md#fixed-charge-map-test) force the ordinary ideal presentation in all twelve cases. In rank nine at degree 21 the opposite degree 24 uses the [minimal-equation refinement](CALCULATION.md#genus-test-on-both-pieces), giving gap six. All complementary primitive tests pass. The subcurve test gives $2P(x)<rx$ for $1\le x\le d$. The ambient restriction in degree $r$ on the additional families is also onto by the presentations below. Hence the signed support factor is $(-1)^{V_d-i-1}(V_d-i)$ as in [the first point calculation](GRAPH_POINT.md#the-ordinary-incidence).

Here are the [minimal equation bounds](CALCULATION.md#genus-and-hyperplane-containment) for curves outside a hyperplane. The target is $P(5a)-2$. The two rightmost columns give the energy ceilings for semistability.

| $d$ | Target | No quadric | No cubic | Quadric | Cubic if needed |
|---|---:|---:|---:|---:|---:|
| 11 | 13 | 11 | −1 | $81/20$ | |
| 16 | 28 | 27 | 17 | $4/5$ | |
| 21 | 48 | 54 | 44 | $-99/20$ | $-9/5$ |

At degree eleven, the rank-two projection in residue one through energy $81/20$ has no surviving list without either section. The negative representative and any section on a proper support are excluded by slope. A full section of the positive CM representative forces a line on the quadric, hence the minimum energy with $p_a(C)-1=15$. This case is already in [the first graph family](CALCULATION.md#a-single-missed-evaluation-on-a-graph-flag-j). More explicitly, the degree-one ideal in the negative orientation maps into the quadric unit twisted by one. The map is multiplication by a linear form since $H^0(\omega_R(-1))=0$ on a line. The column for that curve is included below. Other ceilings in the table are below the corresponding minima or the Chern bound.

For nonconstant functions the only possible degrees are one and $5a$. In an unstable ideal on a least equation only a quadric with residual degree one works, including numerical ties. The separate minimality of the two pieces is used for cubic splits. The large CM subcurve has at most two losses, hence is a complete intersection of type $(1,a)$ by the hyperplane gap and the absence of new neutral primitive CM cases through this cost. The quotient of its ideal by the curve ideal is pure on a graph $R$ and equals $\mathcal O_R(j'-1)$ with $j'\in\{0,1,2\}$.

For [the primitive extension test](CALCULATION.md#evaluation-of-primitive-quotients), the remaining possibility of semistability at degree eleven has the same energy ceiling $81/20$. It cannot occur. The CM hull on a single hyperplane is annihilated by its linear equation, whereas a full rank-two section requires the unit on the double. For the other two degrees the ceiling is already below threshold. The only positive split has smaller degree one at cost $a-1$. The degree-one factor receives the unit, hence has the graph hull, and the larger factor has neutral residue with at most two losses. As in [the previous calculation](GRAPH_POINT.md#two-bounds), the positive primitive module with a missed evaluation must have hull $D_R(a)$. This CM module has zero first cohomology.

## Three presentations

Use the [hyperplane integral and cancellation](GRAPH_POINT.md#integrating-the-hyperplane-choices). Its regular term is unchanged. The remaining auxiliary maps at the primitive graph are maps $I_Z\to\mathcal O_R(1-a)$ for a finite $Z$, since the ordinary degree-$a$ forms span any algebra of length at most $a+1$. A nonzero map is given on $R$ by a rational section. Cancel any common divisor of its numerator and denominator. The reduced pair has coprime entries $\ell,p$ of degrees $j',a-1+j'$ respectively. The denominator cuts a divisor of length $a-1+j'$ on the line. The degree of the numerator is nonnegative and the total length is at most $a+1$, giving exactly $0\le j'\le2$.

Set
$$
 U=\mathcal O_X\oplus\mathcal O_X(1-a),\qquad
 A_{j'}=\ker[U\xrightarrow{(\ell,p)}\mathcal O_R(j')].
$$
Take the column $(-F,H):\mathcal O_X(-a)\to A_{j'}$ with $H$ linear and nonzero. For $F$ nonzero modulo $H$, the two values on the graph define the preceding pure quotient of the complete intersection ideal. Conversely the two images of the generators must be coprime and satisfy $F\ell=Hp$ on the graph. Thus these are exactly the nonplanar twisted ideals. A hyperplane containing the complete intersection is unique by degree. The values on the graph also show that $H,F$ both vanish on $R$ for $j'=2$.

If $F$ is a multiple of $H$, reduce it to zero by a shear, with the corresponding change of $p$. Here $H$ contains $R$. In the reduced presentation the cokernel is
$$
 \ker[\mathcal O_X\oplus\mathcal O_S(1-a)\xrightarrow{(\ell,p)}\mathcal O_R(j')].
$$
It is the auxiliary sheaf of the coprime pair. At $j'=0$ the constant $\ell$ is a unit. In this reduced form require $p\ne0$ so the pair still gives a nonzero map. Equivalently, in the frame $A_0=I_R\oplus\mathcal O_X(1-a)$ the upper entry is nonzero modulo $H I_R(a-1)$.

At each $j'$ take all quotients of length $2-j'$ of the column cokernel and keep their kernels. Indeed on an auxiliary object the finite quotient first records any further kernel in $I_Z$ after cancellation of the common factors, then any finite change of the primitive module on $S$. More precisely its projection to the unit is the ideal of the denominator divisor. A finite-colength subobject projects to a subideal and intersects $I_{R/S}(1-a)$ in a finite-colength subsheaf. These recover the reverse class with its original map. Conversely taking the image of the reverse extension in its pushout and using the inclusion of the finite subideal gives just this subobject. The coprime pair is unique up to the indicated frames, also at a repeated root.

## The weight of the kernel

Write $A'\subset A_{j'}$ for the inverse image of the kernel under the column quotient. Then
$$
 A'=\ker[U\longrightarrow\mathcal Q],\qquad
 0\longrightarrow K\longrightarrow\mathcal Q
  \longrightarrow\mathcal O_R(j')\longrightarrow0,\quad
 \operatorname{length}(K)=2-j'.
$$
The desired object has presentation $[\mathcal O_X(-a)\to A']$. We will compute its intrinsic weight at the whole germ, with deformations allowed to change $j'$.

The sections of $U(a)$ reach all of $\mathcal Q(a)$. For the graph part this is the coprime multiplication by forms of degrees $a$ and one, whose image is all of $H^0(\mathcal O_R(a+j'))$ by the single syzygy. For $j'=0$ the remaining two marks are reached because $I_R(a)$ is generated by linear equations with multipliers of degree $a-1\ge1$, and the second summand has linear degree. This covers every length-two quotient, including the split module. For $j'=1$ the kernel $A_1(a)$ is generated by the two graph ideals and a lift of the coprime relation on $R$. The one remaining mark is therefore reached as well. Consequently $A'(a)$ has no higher cohomology. The same is true at larger twists, giving the high restriction on the nonplanar ideals by the free kernel. Also $H^{>0}(U^\vee\otimes\mathcal Q)=0$.

The column lifts uniquely up to frame by the [presentation argument](QUINTIC_FLAGS.md#stability-and-dimension). The inclusion $A'\to U$ lifts and is unique up to the frame of $U$ since $\operatorname{Hom}(A',U)=\operatorname{End}(U)$ and $\operatorname{Ext}^1(A',U)=0$. This uses codimension two, the cohomology just computed, duality and rigidity of $U$. Thus we can compute the sign by taking a smooth chart of the stack of the $\mathcal Q$, adding the surjection and the column, and removing the frame orbits. Both actual and auxiliary kernels are simple by the ideal description or the [nonzero extensions with vanishing cross Hom](GRAPH_POINT.md#integrating-the-hyperplane-choices). The two added vector dimensions are $a+5$ and $m_a+s-a-3$, where $s=m_1$. The removed dimension is $2+m_{a-1}$, since the column scale and the common scalar cancel. These statements hold for infinitesimal deformations by the same cohomology vanishings. We give the local stack weight next.


### A critical chart for the line

Off $R$ a finite summand splits locally and has stack weight $+1$. For length at most two this follows from the three commuting matrices on a space of dimension $v$. Subtract the support point. The three matrices are then zero or proportional to one rank-one nilpotent at each point. By linear coordinates one matrix can be made zero, so scaling it has weight one on the trace of the commutator product. The Milnor argument below applies with dimension $3v^2-v^2$ after frame changes.

On the line use the [formal neighbourhood of the rigid curve](CALCULATION.md#local-weights-at-the-isolated-curves), the zero section of $\mathcal O(-1)^2$. Only sheaves on finite thickenings enter each Artin deformation. We can compare their completed deformation charts with the corresponding charts on that bundle. As in the cited argument, an isomorphism of completions preserves the local Behrend function by [étale comparison](https://stacks.math.columbia.edu/tag/0CAT). For the stack calculation one may add bases of sections on both sides. They give smooth framed charts with the same frame dimensions.

Let $F$ be the direct image to the line of the summand on $R$. It has rank one, degree $n=j'+\operatorname{length}(K|_{\text{on }R})\le2$ and $H^1(F(-1))=0$. It is the sum of $\mathcal O(j')$ and a finite module as a sheaf on the line. Let $V=H^0(F(-1))$, $W=H^0(F)$ of dimensions $n,n+1$. In bases the two multiplications by homogeneous coordinates $u,v$ are $A_0,A_1:V\to W$. The evaluation sequence is
$$
 0\longrightarrow V\otimes\mathcal O(-1)
  \xrightarrow{uA_1-vA_0} W\otimes\mathcal O\longrightarrow F\longrightarrow0 .
$$
This follows by the diagonal resolution on the projective line and the vanishing just given. It also holds over small extensions. Conversely a nearby pair of matrices gives a flat cokernel by the injective reduction, with the initial bases recovered from the sequence.

The two normal actions $F\to F(-1)$ are matrices $B_0,B_1:W\to V$. Descent through the displayed relation says $A_0 B_i A_1=A_1 B_i A_0$. The two actions commute if and only if $B_0 A_i B_1=B_1 A_i B_0$ for $i=0,1$, since multiplication by the two coordinates jointly detects the map into $F(-2)$. These are exactly the derivatives of
$$
 \mathcal W=\operatorname{tr}
      (A_0 B_0 A_1 B_1-A_0 B_1 A_1 B_0).
$$
This describes the full critical scheme locally since a sheaf finite over the line is a module given by these commuting actions. The dimension before taking the critical locus is $4n(n+1)$, and the frame dimension is $n^2+(n+1)^2$.

### A weight-one action with coincident points

We justify the use of separate normal coordinates at the finitely many torsion positions of $F$. Away from those positions the two actions vanish even over an Artin deformation. Indeed their traces are global sections of $\mathcal O(-1)$ and hence zero. For this trace take alternating traces in a locally free resolution on the relative line. A two-term resolution exists locally by lifting the one on the fibre and using flatness. Away from the marked positions the trace is the action itself on a line bundle. Thus polynomial changes of normal coordinates over each open neighbourhood fixing the zero section can be glued to the identity away from the marked positions on these deformations. The inverses give an equivalence of completed charts with the direct image and its frames unchanged.

At one position write $T$ for the torsion module, $Z$ for its local parameter action and $X,Y$ for its two normal actions. They are commuting nilpotents on a space of dimension at most two. The two images of a free generator have values $u_0,v_0\in T$, with $Xv_0=Yu_0$. A different lift changes this pair by $(Xw,Yw)$. We arrange that scaling the second normal coordinate fixes the sheaf up to a grading on $T$.

* If $X=Y=0$ and $T$ is cyclic over the base parameter, retain the value generating the larger submodule and subtract a polynomial multiple of it from the other by a triangular normal coordinate change. This makes the second value zero. If the parameter acts by zero and the two values are independent, grade the second direction by one and the first by zero. Dependent values require only a rotation.
* Otherwise normalize $X$ to be nonzero and $Y=0$ by a linear change. Indeed commuting nilpotents in dimension two are proportional when one is nonzero. Now $v_0$ belongs to $\ker X=\operatorname{im}X$. If $Xu_0\ne0$, subtract a multiple of the square of the first normal coordinate from the second. This removes $v_0$ and preserves the zero action on $T$ since $X^2=0$. If $Xu_0=0$, change the lift to set $u_0=0$, then grade all of $T$ by one.

In each case the grading commutes with $Z$ and the first normal, and combines with scaling the second normal to fix the chosen representation. All positions can be treated at once. The scalar action on the second matrix combined with the inverse frame action rescales $\mathcal W$ with weight one. For an invariant metric the circle trivializes the Milnor fibration along the circle with identity return map. At a critical point the Lefschetz number is zero by [A'Campo's theorem, Theorem 0.2 in this account](https://link.springer.com/article/10.1007/s13398-022-01353-y). Thus the Milnor Euler number is zero, also when the function is identically zero by the empty fibre. The [critical-locus formula](https://arxiv.org/abs/math/0507523) gives stack weight
$$
 (-1)^{4n(n+1)-n^2-(n+1)^2}=-1 .
$$
Combining it with the two smooth choices and the frames above gives the constant sign $(-1)^{s+b-3+2}$, where $b=m_a-m_{a-1}$. The same proof with total excess $t=0,1$ instead of two gives $(-1)^{s+b-3+t}$.

## Counting the points

The next three integrals are per graph before the dimension sign. Put $q=b-1$, $e=-200$ and $p_2=(e^2+5e)/2$. At $j'=0$ let $C$ be the image of $I_R$ in the length-two mark on $I_R\oplus\mathcal O_X(1-a)$ and set $m'=\operatorname{length}(C)$. The remaining quotient is cyclic of length $2-m'$ on a scheme $Z$, up to twist. Before the column condition the choice of lift is a map $f:I_Z(1-a)\to C$. For $H$ vanishing on $Z$, the value of the upper entry $Q_a$ in $C$ must equal $f(H)$, up to the column sign. The upper entry and $f$ are taken modulo the simultaneous shears by $I_R(a-1)$ and then modulo the relative scalar. The shear acts freely since $H\ne0$.

For clarity the space of pairs before the shear has dimension $h^0(I_R(a))-m'+\dim\operatorname{Hom}(I_Z(1-a),C)$. Remove the shear dimension $h^0(I_R(a-1))$. The forbidden vector classes with $Q_a$ a shear multiple are precisely the maps with $f(H)=0$, after subtracting the unique such shear. Taking the difference of the two projective Euler numbers gives
$$
 q-m'+\operatorname{rank}(f\mapsto f(H)).
$$

* For $m'=0$ the result is $q(s-2)p_2$.
* For $m'=1$, choose a quotient on the graph ideal at $x$, then the other point $y$ and $H$ through $y$. When $x\ne y$ a choice is lost if $H$ passes through $x$ as well. At $x=y$ a choice is lost only at the unique tangent hyperplane. This gives $(q(s-1)e-(s-2)(e-1)-1)(e+2)$.
* For $m'=2$ the length-two quotient of $I_R$ has total Euler number $P_2=p_2+2e+3$. In detail, the distinct positions contribute $((e+2)^2-(e+6))/2$ by the two possible generators along the line. The split module contributes two. Cyclic double points contribute $C_2=3(e-2)+2(2+2)$. Off the line all three tangent directions in Euler number contribute. On the line the tangent along it gives two projective choices and the other directions give one each by the single relation on the two normal generators. For distinct points or the split module the integrated dimension drop from $q$ is $2(s-1)$. At a cyclic double point it is $(s-1)+(s-2)$ since the second value is lost only when the derivative along the chosen tangent vanishes as well. The result is $(qs-2(s-1))P_2+C_2$.

For $j'=1$ first take the disjoint family where $H$ does not contain $R$. Its base has Euler number two, and the complete intersection contributes $2(e-2)$ extra generators in the point calculation. Indeed for each $H$ the choices of the other form at a point of $H$ have Euler number one except at its cut with $R$ where the form must be nonzero. This gives $2(e+2)+2(e-2)=4e$ in total.

When $H$ contains $R$ and $F$ is nonzero modulo $H$, fixing both entries modulo the column changes leaves the projective coprime pair $(\ell,p)$ of degrees one and $a$. It has Euler number zero by the relative scaling. Even at a point on $R$, the additional generator uses just the value relation between $\ell\,dF$ and $p\,dH$. If $\ell$ does not vanish there, fixing the value of $p$ leaves the independent nonzero value at the root of $\ell$, still of Euler number zero. At that root the remaining nonzero value also has Euler number zero.

For $F=0$ both scales are removed. There are two choices per $H$ in Euler number. Off the line the extra generator requires $H$ through the point. On the line it requires a zero conormal of $H$ or vanishing of $p$ there. The former hyperplane is unique and gives both choices. All the others give one each. This adds
$$
 2(s-2)(e+2)+2(s-3)(e-2)+2(s-1).
$$
Thus the total at $j'=1$ is $14e+12$. For $j'=2$ both entries vanish on the graph. When $F$ is nonzero modulo $H$ the relative scaling gives zero again. When $F=0$ only the quadratic with a double root contributes to the coprime integral, since avoiding two distinct roots removes two independent hyperplanes. The total is $2(s-2)=6$.

## Arithmetic and checks

The three columns provide these Euler integrals.

| $d$ | $j'=0$ | $j'=1$ | $j'=2$ | Correction to $B_{a+1}$ |
|---:|---:|---:|---:|---:|
| 11 | 2,539,117 | −2,788 | 6 | −1,140,900,625 |
| 16 | 5,663,267 | −2,788 | 6 | 2,777,206,875 |
| 21 | 10,349,492 | −2,788 | 6 | 5,231,666,250 |

The generator keeps the two earlier corrections in the [point convolution](CALCULATION.md#finite-modifications). Hence it removes their contributions with $p_2$ and $p_1$ before inserting the last term. Independently, the verifier divides out the signed support and inverts the point series on the exported rows. It checks
$$
 B_{a+1}-B_{a+1}^{\rm reg}
 =(-1)^{s+b+a}N\left((3q-8)p_2+e^2+(8q-3)e+15q\right).
$$
It also tests 192 entries of the four trace derivatives and 109,154 two-dimensional actions over the fields of orders two, three and five, including split and nonsplit torsion. The checks compare the coordinate reductions to separate counts of the commuting nilpotents. They test the implementations and do not replace the deformation or weight arguments.
