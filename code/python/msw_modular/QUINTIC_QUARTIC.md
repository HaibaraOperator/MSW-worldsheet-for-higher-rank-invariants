# The last degree-four pole of the rank-two quintic

The fixed-polynomial calculation gives $\bar\Omega=\Omega=-6\,018\,459\,251\,750$
at grade 5, exponent $-1/30$. We extend the [two-mark calculation](../fixed_msw/CALCULATION.md#rank-two-residual-lines-with-two-marks-flag-g)
at the same slope to loss three and $\chi=6$.

**Conditional geometry.** The computation assumes the regular local weights
at the new three-mark jumps of the surface ideal, the two marks on the
first target, one mark on the second target and the cubic pencil. It uses
the indicated dimension signs for the quartic and proper-section families
including their limits. The cubic pencil in particular changes the dimension
of the column chart. We use the point and residual-curve factorization at
length three on the family of plane quartics including singular fibres.
These are additional hypotheses for review. The arithmetic uses no
rank-two modular equation.

## Input geometry

Write $N=2875$, $C=609250$, $e=-200$ and
$p_i=[t^i]\prod_{a\ge1}(1-t^a)^{-ae}$. For a line $L$ and plane $\Pi$
through it write $U$ for the residual quartic. For each fixed $L$, the
Euler numbers $u_i$ of length-$i$ subschemes on the family of quartics
are $(3,-198,1575,-198)$ for $0\le i\le3$. The [ambient calculation](ambient.py)
uses the Hilbert schemes of the variable plane over $\mathbb P^2$.
The section is the defining quintic divided by the line equation in
the plane. At a coordinate plane $(a,b,v)$ containing the coordinate
line $(a,b)$ the new fibre weights over vertex $x$ are $v+4x$ plus
the monomial weights. Restriction to the finite scheme is onto as
the quintic varies through the line. The analogous adjunction integral
for a length-three divisor on a variable ambient line gives $J=22375$.

We compute $T=242467530000$ embedded rational normal quartics independently.
Apply [Kontsevich's torus localization](https://arxiv.org/abs/hep-th/9405035)
to the Euler class of the quintic equation on the genus-zero space of
degree-four maps to projective four-space. This space is smooth as a
stack of dimension 21, and the equation gives a bundle of rank 21.
Use [Johnsen and Kleiman](https://arxiv.org/abs/alg-geom/9510015)
and the low-degree incidence exclusions on the general quintic.
The embedded rational curves in question are isolated and of maximal
rank, and the distinct components that would be needed for a reducible
image do not meet. Apart from embedded quartics the only components
are covers of a conic or line. The normal directions have no sections
since the normal bundle in $X$ is $\mathcal O(-1)^2$. By the normal
sequence the excess is the Euler class of
$H^1(f^*\mathcal O(-1))^{\oplus2}$ on the corresponding space of maps
to that curve. The program integrates this class separately for degrees
two and four. It does the same at degree two and recovers the line
and conic counts from [Grassmannian integrals](../fixed_msw/geometry.py).
No curve-invariant tables or wall terms enter. Two weight sets are used.

Let $x,y$ be endpoint weights, $m$ the edge degree,
$u_b=(bx+(m-b)y)/m$, and $w$ the full set of coordinate weights.
The edge factor including deck transformations is
$$
\frac{(-1)^m m^{2m}}{m(m!)^2(x-y)^{2m}}
\prod_{z\in w\setminus\{x,y\}}\prod_{b=0}^m(u_b-z)^{-1}.
$$
Multiply it by $\prod_{b=0}^{5m}(u_b+4y)$ for the quintic, or by
$\prod_{b=1}^{m-1}u_b^2$ for the normal excess. For a vertex of valence
$v$ use flags $f=m/(x-y)$. The vertex contributes
$$
\left(\prod_{z\ne x}(x-z)\right)^{v-1}\left(\prod f\right)
(\sum f)^{v-3}
$$
times $(5x)^{1-v}$ or $x^{2v-2}$ respectively. Enumerate all colours
and degrees and divide by the automorphism order of the unlabelled tree.

## Ordinary ideals

Put $h=h_{1,1}[3]$ in the grade convention of the tables. The number of
elliptic quartics is
$$
 E=h-N(p_2+2e+3+u_2).
$$
This separates the rank-one line ideal with two points from its collinear
excess as in the [small-curve count](../fixed_msw/CALCULATION.md#small-curve-counts).
At loss three, in addition to marked quartics, allow the rational normal
quartics and disjoint unions of a line and a plane elliptic cubic. Each
cubic is residual to a rigid conic. The two new types are rigid with odd
support sign. A split at characteristic one needs degrees one and three at
their minimum characteristics, hence the disjoint line and cubic. A
multiple line has higher characteristic by the conormal bounds. Define
$$
 (B_0,B_1,B_2,B_3)=(3N,(e+2)N,E+Nu_2,Nu_3-T-NC).
$$
The expected contribution is $6\sum_{a=0}^3p_{3-a}B_a$.
The quadrics evaluate onto the unmarked alternatives and generate the
ideal of the elliptic complete intersection at its remaining mark.
Only the plane quartic needs an evaluation correction.

## The line targets

As at two marks, put $A_a=\ker(\mathcal O_X^2\to\mathcal O_L(a))$
using a generating pencil, now with $1\le a\le3$. Take planes of
columns in $H^0(A_a(1))$ with nonzero determinant and allow $3-a$
marks. The column space dimensions are $7,6,6$. The last two have
only the two rows of linear forms through $L$. The Euler number of
each coprime pencil space is one by scaling the line coordinates.
Only the pencil of the two end monomials is fixed and base-point-free.
A plane at zero determinant has a common constant direction and a
plane of equations through the line.

For the hull test a section in the ordinary orientation gives the curve
ideal above. With no such section the
[filtered plane test](../fixed_msw/projection.py) at $29/5$ gives
$$
 (-1)^4,(-2)^2,(-3)^3,-4,\qquad
 (-1/2)^2,(-1)^2,(-2)^2,(-3)^2,(-4)^2
$$
in slope notation with slack zero and two respectively. Write
$G=F^\vee_P(1)$ for the complementary hull. The section alternatives
used here are as follows. Two sections generate generically by the
primitive bound since a proper image can only be a unit. When there
are two independent linear relations the two-column construction
gives the line target. One can also start from a full section of $G$.
It gives $F=I_{Y/P}(1)$ with $Y$ of degree six and no hyperplane.
A pencil subcurve leaves a quotient on a line generated by the two
pencil equations in twist one. The second column expresses the quadric
in that pencil. Proper sections supported by canonical quotients on
the line give the same targets. The remaining single-section cases
are treated below. Exhaustion by these alternatives at slack two
is part of the geometric reduction used in this note.

### Including the zero determinants temporarily

The Euler number of two-point quotients of $A_1$ is
$$
 Q_2=(2e+2)(2e+3)/2+4e.
$$
The fibre has two generators off the line and three on it. At one
point the punctual length-two Euler numbers are 7 and 10 respectively,
four more than the symmetric squares of the one-point fibres. This
adds the Grassmannian of split quotients to the cyclic quotients.
For the latter, fix the top functional and count the projective
tangent directions allowed by the linearized relations. The other
lifts form an affine space.

A length-two quotient misses a column evaluation if all seven sections
have images in constant ratio. The single skew generator alone gives
divisors of length two on $L$, of Euler number three. Otherwise the six
linear entries have a nonzero decomposable image. It fixes a plane
through $L$ and a point on $L$. The value of the skew generator fixes
a line in that plane through the point. In coordinates $(x,y)$ on $L$
and $(h_1,h_2,h_3)$ through $L$, the six entries are $h_i$ times the
two quotient values and the seventh is their skew product with $(x,y)$.
Normalizing a nonzero entry fixes the other ratios and leaves one
linear equation in the plane. The ideal relations give the divided
quintic. The length-two count there is $u_2-6$. We omit the pairs on
$L$. The three normal quartics on $L$ give a general plane projection
of a rational normal quartic with three ordinary nodes. The generic
pair specifies one plane, and each node pair gives one additional
plane in Euler measure. Hence the exclusion is $3+3=6$.

The gross contributions per line are therefore
$$
 10Q_2+5(u_2-3),\qquad 10(2e+2)+10,\qquad 15 .
$$
For the middle expression the missed free value is one quotient direction
over each point of $L$.

### Canonical marks and deleted determinants

Write $h_1,h_2$ for the plane equations of the ordinary residual
quartic. Divide its length-three quotient by the submodule generated
by the two images. The remaining divisor on $L$ of length $b$ gives
defect $b$. Count this once for every subdivisor $ap$ supported at a
single point, summing $a$ up to the actual multiplicity at each point.
For fixed $ap$ the remaining choices are length $3-a$ quotients of
the kernel of that canonical quotient.

On the deleted determinant side a direction of a pencil selects a
divisor of degree $a$. For linear pencils every point occurs once.
For quadratics the pencils through the chosen binary form have Euler
number two minus the number of distinct roots, leaving just $2p$.
For cubics no marks remain and the pencil and direction have Euler
number two, agreeing with the count of $3p$.

Away from $p$, the ordinary kernel and the deleted column quotient
are locally $I_U$ and $\mathcal O\oplus\mathcal O_U$ up to line twists.
They have the same one- and two-point Euler numbers, with the same
extra one at a singularity of $U$. At $p$ off $U$ both give the divisor
ideal. At $p\in U$ either module has three generators. For $a=1$ the
punctual length-two Euler number is eight in both cases. Locally write
$L=(x,y)$ and $U=(x,f)$ and use $t$ on $L$. The ordinary kernel has
generators $x,yf,tf$. For a top functional $(u,v,w)$ the linear
relations on a tangent are $tv-yw=xv=xw=0$. Their rank is two unless
$v=w=0$, when it is zero. On the deleted side the relations are
$yu-xv=xw+tu=0$. Their rank is two for $u\ne0$ and one otherwise.
The cyclic numbers are $2+3=1+4=5$ in the two cases. Add the three
split quotients. This gives the cancellation in Euler measure at the
stipulated weight.

## The remaining collinear quotient

The other loss of quadratic evaluation is when the two plane images
generate the whole length-three quotient, are proportional by constants,
and the quotient is collinear. Choose the hyperplane $S$ given by the
zero combination. The remaining image generates, so the quotient is
that of the unit in the line dual on $S$, with a length-three collinear
scheme. There are two choices in Euler measure for the plane through
$L$ in $S$. Write $J'$ for the count before this factor.

For a support line $\ell$ skew to $L$ the hyperplane is unique.
The line $\ell=L$ contributes nothing. The two independent normal
quartics on a containing hyperplane cannot have three common zeros
with multiplicity since this would give a linear syzygy, excluded by
rigidity. For $\ell$ meeting $L$ at $p$ and distinct from it, write
the quintic divisor as $p+D$ with $D=U\cap\ell$. For a triple off
$p$ the hyperplane has Euler number two. If it includes $p$, a
unit-valued lift requires the tangent hyperplane at $p$ and the
triple must be in $D$. Indeed writing the equation on $S$ as
$xA+yB$ with $L=(x,y)$, $\ell=(y)$ and $x$ a parameter at $p$,
the pole relations require $A=0$ on the triple and $B$ divisible
by $x$ there. The lifts are affine.

Subtract the ordinary triple count on $\ell$. The difference is
the number of points on $D$ minus the number of its length-two
subdivisors. Their Euler numbers for varying $p,\ell$ are
$2e$ and $u_2-6$ respectively. The former counts a second point
off $L$ or a tangent direction at $p$ different from $L$.
Removing the four triples on $L$ gives
$$
 J'=J-4+2e-(u_2-6)=J+2+2e-u_2.
$$
Thus the ordinary excess beyond canonical marks is $2NJ'$.

For a proper complementary section the saturated image is a hyperplane
unit. Its primitive quotient has degree one. The same missed evaluation
on the primitive line dual gives another $3NJ'$, since the second
hyperplane contains $\ell$ and has Euler number three. The nonzero
missed functional is unique up to scale and its lifts are affine.
The unit image, if nonzero, must generate all three values. Otherwise
the missed functional kills a nonzero submodule, contradicting depth.
This gives exactly the collinear test above. The zero unit case gives
the canonical target.

The other primitive possibilities have a short test. The cost-two
elliptic quartic ideal has its needed quadrics generated. At cost three
a primitive CM module $D$ in degree one would need two sections in
twist one. The zero-slack plane profile allowing them has seven
sections in twist two. The resulting linear relation factors through
a line ideal on the primitive surface. A finite base would give a
unit by depth. Thus $I_{R/S}\subset D$ with quotient of degree two.
A conic cannot share $S$ with $R$. A component $R$ would give a
unit by depth, leaving only twice a different line on $S$. The
surface through the two skew lines is smooth, and the class
$2L-R$ has square $-15$, incompatible with $\chi(D)=0$.

## Full complementary section with no pencil

At the new cost, $Y$ has degree six and characteristic $-2$. Its
linear restriction gives a section of $\omega_Y(-1)$. A supporting
subcurve for that section must be a maximal quartic or a pencil by
the genus bounds, since twice its genus minus two must be at least
its degree. Only the quartic $U$ remains. The quotient
$(I_U/I_Y)(1)$ has degree two, characteristic two, two independent
linear images and no first cohomology. On a conic this requires a
single meeting with $U$, and on two distinct lines one meeting
on each. A component on the residual line would give a quotient of
degree $-3$ there after twisting, impossible by vanishing. A ribbon
elsewhere has conormal quotient of degree at least one, whereas the
two transverse layers lose at most two to the plane. This exceeds
the characteristic allowance.

For a conic the plane through the residual line is determined by
its intersection point with the conic, giving Euler number two.
Two further lines determine a unique such plane by their projected
intersection in $\mathbb P^2$. The plane varies in dimension one or
zero respectively. There are five quadratic support coordinates.
Thus the two terms are $-10NC$ and $5N\binom{N-1}2$. The proper-support
slope test uses that the curve lies on no hyperplane, so a generator
on a proper part must lose at least one degree.

The independent summands are recorded in **quintic_terms.csv**.
