# The four-mark middle square on the quintic

At $(r,d,j)=(2,5,5)$ the exponent is $-7/12$ and the Hilbert constant
is six. The calculation gives
$$
\bar\Omega=-439524971175,\qquad \Omega=\bar\Omega-58500/4=-439524985800.
$$
Here $e=-200$, $N=2875$, $M=N(N-1)$, $p_i$ is the ordinary point
Euler number and $h=h_{1,0}[4]$. The calculation uses one reduced
Hilbert polynomial, as at [two](../fixed_msw/CALCULATION.md#marked-square-flag-s2)
and [three](../fixed_msw/THREE.md) marks.

**Conditional input.** We extend the regular marked-square stack weight
$+1$ to four marks. In particular this assumes that the contribution
of the critical trace on the length-four indecomposable modules has
the regular sign, including its coupling to columns at the rank drops.
We also use the regular signed incidence on a cost-three primitive
curve with one mark and the primitive reduction at cost four.
The arithmetic below checks the stack cancellation and the new proper
section sign. It does not prove transversality for all these local models.

## The marked linear square

Let $S$ be the five linear forms, $V$ the two target generators.
First take a length-four quotient of $V\otimes\mathcal O_X$, with
underlying module $T$. Write $\delta=\dim(SV\to T)$ for the image rank.
A plane of columns lives in a kernel of dimension $10-\delta$.
For a direction $v\in\mathbb P V$ let $j$ be the length it generates
and $l=\dim Sv$. Semistability says the plane must avoid $v\otimes S$
for $j\le1$. There is at most one such bad direction since any two
directions together generate $T$. For $j\ge2$ just remove the planes
contained in that row. This removes the remaining zero determinants.

Use $t$ for the affine-line class, $G(n)=[\mathrm{Gr}(2,n)]$ and
$P(n)=[\mathbb P^{n-1}]$. At fixed $v$ the quotient chart consists
of a pair of finite schemes $D,D'$ of lengths $j,4-j$ and
$\phi\in\operatorname{Hom}(I_{D'},\mathcal O_D)$. Indeed intersect
the kernel with the first row and project to the second. On these
charts the numerator after taking the column planes is the integral of
$$
 G(10-\delta)-(t+1)
 \begin{cases}
 G(10-\delta)-t^{2(5-j)}G(5+j-\delta),&j<2,\\
 G(5-l),&j\ge2.
 \end{cases}
$$
For a bad direction use graphs over the quotient by its kernel.
The factor $t+1$ integrates the excluded directions. Divide by
$[\mathrm{GL}_2]=t(t+1)(t-1)^2$.

At $j=2$ the stack logarithm subtracts half the flags at the same
polynomial. Over this chart the first and second columns on the
diagonal have three choices in vector dimension. The second lifts
modulo the first by an affine plane. Hence subtract
$t^2(t+1)P(3)^2/2$ in the numerator. The negative simple residue is
minus one half the derivative of the resulting numerator at one.
The constant terms cancel over each pair of position spaces after
swapping $D,D'$, so no derivative of a position space is needed.

### Derivative computations

The routine **square_derivatives** in [quintic.py](quintic.py) uses
$G(n)(1)=\binom n2$, $G'(n)(1)=(n-2)\binom n2$ and $P'(n)(1)=\binom n2$.
For the affine space of $\phi$ terms take the value at zero times its
class, plus $(t-1)$ times the difference integrated over its projective
directions. The rank is invariant under a nonzero rescaling.

* For $j=0,4$ the two affine dimensions are zero and four.
  At linear rank four on the length-four scheme the derivative is
  45. In rank three let $B$ be the hyperplane of linear values in the
  algebra of the scheme. The space of multipliers preserving $B$ has
  dimension $1+b$ where $b$ is the dimension of the largest ideal
  in $B$. This follows from the bilinear form given by a functional
  annihilating $B$ evaluated on a product. Its radical is that ideal,
  and the orthogonal of the hyperplane is the radical plus constants.
  A quotient with a linear dependence needs length at least three,
  so $b=0,1$. The latter means there is a collinear triple. The two
  derivatives are $57,63$. In rank two choose an affine coordinate
  on the line. For a multiplier $w$ modulo constants the two extra
  columns are $w,xw$ modulo $1,x$. Rank one of that pair is the
  conic in the three coordinates of $w$ obtained by reducing $x^4$
  modulo the divisor. It is a nonsingular conic even at multiple roots
  (the determinant has a nonzero mixed term and a square).
  Thus for the projective multipliers the ranks $2,3,4$ have Euler
  numbers $1,2,1$. This gives derivative 93.
* For $j=1,3$ the reversed Hom dimension exceeds the first by two.
  At a distinct point the dimensions are one and three, at a
  curvilinear collision three and five, and on the planar square-zero
  triple four and six. These follow by sending the three local parameters
  into the triple algebra and imposing the Koszul relations. The
  ordinary derivative is 27. For a collinear triple $D$ and a point $p$
  it is $57-6a$. Here $a$ is the number of independent conditions on
  $\phi:I_p\to\mathcal O_D$ for all linear forms through $p$ to land
  among the linear values on $D$. Off the line $a=2$, on the line
  off the triple $a=1$, and on the triple $a=3$. For the last assertion
  use the coordinate on the line and the two transverse parameters.
  The latter may each map independently into the socle of the local
  component, detected by the missed functional.
* For $j=2$ both linear ranks are two, so $\delta=4$. After the
  flag subtraction the constant term vanishes, and the derivative
  is $21/2$ independently of the Hom dimension.

Let $J_3,J_4$ count collinear triples and quadruples, $L_3$ count
length-four schemes of linear rank three, and $B_{43}$ count those
containing a collinear triple. The triple inside the last type is
unique. For each such triple $D$ on a line $\ell$ the ways to add one
point outside the collinear locus have Euler number
$e+2\#\operatorname{Supp}D-\chi_{\rm top}(X\cap\ell)$, by the fibre
of the curvilinear ideal at each point. Thus the integral of $a$ is
$B_{43}+eJ_3$. To compute $B_{43}$ by a second flag incidence use
$eJ_3$ plus the number of triples with a support point marked, minus
the number of collinear quadruples with a simple point marked. The
simple-point count is the difference between the counts at multiplicity
at least one and at least two. These are the divisor flag integrals
in [ambient.py](ambient.py). The three derivatives integrated over
all positions are
$$
 \begin{aligned}
 D_{04}&=45p_4+12L_3+6B_{43}+48J_4,\\
 D_{13}&=27ep_3+30eJ_3-6(B_{43}+eJ_3),\\
 D_{22}&=21p_2^2/2 .
 \end{aligned}
$$
Their sum times $-1/2$ gives the connected square contribution
$-6848376675$. The flag count $B_{43}$ cancels. The hyperplane
incidence is $H_4=p_4+L_3+2J_4$. The variable plane incidence gives
$L_3+3J_4$, so $H_4$ can be computed independently by adjunction.
## Other hulls

The profile of a sectionless CM hull with the zero-slope first
plane factor cannot survive at cost four. That factor has rank two.
With no section it is stable of second Chern class at least two.
The first possible exit under multiplication by a coordinate must
reach the next factor with the same stable bundle after twisting,
spending at least two more. A further exit is then impossible since
the remaining factors have zero discriminant. This contradicts
semistability on the threefold. The other profile at four has no
slack. Its slopes are $-1/2,-1,-2,-3,-4$ with multiplicities
$2,2,2,3,1$. For a sectionless $F$ this gives exactly one section
of $G=F^\vee_P(1)$, which lifts by $H^1(G)=0$.

A proper section in the original hull is a hyperplane unit. At least
two marks must fall on it. The quotient has primitive cost at most
two, so is the unit or that unit with points removed. The latter cannot
give a CM extension since linear forms separate all length-two schemes
on the quintic. This leaves the linear square. A full section of the
hull gives a degree-five curve. The [primitive reduction](../fixed_msw/CALCULATION.md#neutral-primitive-reduction)
and [off-hyperplane test](../fixed_msw/CALCULATION.md#the-nonplanar-competitor-and-primitive-cost-four)
give the following contributions.

1. At cost four the primitive CM term is $h-H_4-55M$. The last
   subtraction is the one mark on each isolated cost-three CM sheaf
   on its smooth hyperplane surface, whose Euler number is 55.
   Each cost-four term has a unique choice of the curve and six
   quadratic support coordinates. Its contribution is $-6(h-H_4-55M)$.
2. At cost three the curve on the hyperplane spanned by the two skew
   lines consists of the first line and the quartic residual to the
   second line in a plane of its pencil. There are seven supporting
   quadrics in vector dimension. For the remaining mark the generic
   contribution is six per point. On the curve one gains six more,
   namely one extra support dimension and a second generator when
   the two normal conditions vanish. Along the residual line there
   is one further gain, either because all supports pass through it
   or because only one normal value is available at the contact.
   Indeed the quadrics are the hyperplane equation times all linears
   together with the moving plane equation times the two forms
   through the first line on the hyperplane. The pencil of quartics
   sweeps out the hyperplane surface, with no base point after
   removal of the fixed line. Thus the total curve Euler number over
   the pencil is $55+2\cdot2-2=57$. The dimension is nine, giving
   $-(12e+6\cdot57+4)M$.
3. The remaining full-section curve is a disjoint union of a line
   and a quartic in a complementary plane through the other line.
   The planes form an affine plane. The supports give a projective
   five-space. Both orientations occur, contributing $-12M$.
   There is no common hyperplane, and the CM dual has no unit.
   A destabilizing saturated primitive subobject at this slope
   in a CM sheaf would have to be a unit, since there are no
   sectionless primitive CM terms at costs one or two.

### Proper section in the dual

This is the sign-sensitive term. In the sectionless case the unique
section of $G$ may be proper. Write $S$ for the hyperplane spanned
by the ordered skew lines $R,L$, and $K=\mathcal O_S(L-R)$. A
primitive CM kernel of characteristic at most three must be at
cost at least three. Cost four without a point has
$h^0(K(1))=1$ for that cost-four module, while two are needed:
$h^0(G(1))=6$ and the hyperplane unit accounts for four.
Thus one point must be removed from the cost-three module. To keep
the two sections of $K(1)$ it must be a point $p$ on its fixed line
$L$. The resulting sheaf has a presentation
$$
 0\to K^\vee\to B\to I_{p/X}\to0,\qquad
 0\to\mathcal O_X(-1)\to B\to F\to0.
$$
The first extension is unique and nonsplit. In fact
$\operatorname{Ext}^1(I_p,K^\vee)$ is the dual of the missed value
of $H^0(K(1))$ at $p$, since $H^1(K^\vee)=0$.
A column of $B(1)$ has four linear entries through $p$ and two
torsion lifts. Remove the projective line of pure torsion from
$\mathbb P^5$. Over $p\in L$ the Euler number is $2(6-2)=8$.

The dimension of this locus alone is six. **The additional transverse
deformation changes the sign.** For the upper bound, the tangent
space of the filtered extension has dimension one, moving $p$ on
$L$. In the reverse extension group one has
$\dim\operatorname{Ext}^1(K^\vee,I_p)=3$. Apply Hom from $K^\vee$
to the point ideal sequence: the point contributes one, and the two
sections of $K(1)$ vanish there. The first obstruction to forgetting
the filtration pairs these reverse directions with motions of $p$
by the differential of that same evaluation. This differential has
rank two. In coordinates on $S$ the two sections have fixed divisor
$L$ and no other base point. In the normal direction to $S$ the
extension must also keep $p$ on $S$. Equivalently, in the two-object
cyclic deformation chart the derivative in the forward extension
block is the pair of equations of $L$ near $p$. By the trace
pairing the transpose acts on the reverse block. Thus at most one
more tangent survives.

Here is a geometric realization independent of the dimension of the
proper stratum. Move the plane of a quartic residual to $R$ from
a plane meeting $L$ at $p$ to planes skew to $L$. At zero the
quartic and $L$ meet transversely on $S$, since their intersection
has degree one there. Take the flat family of ideals of their union
and twist by one. At zero its restriction to $S$ maps onto
$\mathcal O_S(R-L)$, with kernel $I_p$. Take the kernel of this
quotient on the special fibre of the total family. The new special
fibre is precisely the nonsplit extension $B$ in the other order.

For the local calculation write the ideals as $(x,z)$ and
$(y,z-t)$ with $S=(z)$ and $t$ the parameter. The generators
$xy,x(z-t),yz,z(z-t)$ become
$txy,x(z-t),yz,z(z-t)$ after the kernel construction. The
identity $x(yz)-y(x(z-t))=txy$ gives the nonzero extension
at the point. Away from the point the first-order displacement
off the torsion locus is visible in the factor $t$ multiplying
a lift of the quotient. This realizes the transverse direction.
The resulting two-dimensional family and tangent bound give the
smooth dimension two for $B$. The column lifts by $H^1(B(1))=0$,
and the unique dual section lifts as noted above. The full dimension
for the sheaf is therefore seven and its contribution is **$-8M$**.
The tangent and lifting arguments are stated for independent review.

## Combining the counts

Adding all terms eliminates $L_3$ as well as $B_{43}$, leaving
$$
 \bar\Omega=-6h-\frac{33p_4+27ep_3}{2}
             -\frac{21p_2^2}{4}-12eJ_3-12J_4+(-12e-36)M .
$$
Here $J_3=22375$ and $J_4=7825$. The program evaluates both this
expression and the separate incidence terms. In development the
modular check exposed the sign issue in the proper dual stratum.
Thus the check is a consistency test of a revised geometric argument.
It should not be treated as independent evidence for every local
weight hypothesis.
