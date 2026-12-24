# A conditional count of the neutral quintic pole at grade five

This extends the [grade-four analysis](../fixed_msw/QUADRIC.md). We separate
the incidence calculation from the hypotheses on local weights. For $r=2$,
$d=0$, $j=5$, the exponent is $-5/6$, the Euler characteristic is 10 and
there is no integral divided charge. Put $e=-200$, $N=2875$ and
$p_j=[t^j]\prod_{a\ge1}(1-t^a)^{-ae}$.

Under the hypotheses below the result simplifies to
$$
\Omega=10p_5+30e^2+100+8(e+4)N^2=-33\,337\,210\,300 .
$$

| Stratum | Contribution | Value |
|---|---|---:|
| Ordinary ideals, expected evaluation | $10p_5$ | −20,377,910,400 |
| Excess evaluation | $6e^2+20+(3e+10)N$ | −1,456,230 |
| Mark on a point net | $e(24e+16)$ | 956,800 |
| Mark on a skew pair | $8(e+4)N(N-1)$ | −12,955,992,000 |
| Mark on a repeated line | $(5(e+4)+2)N$ | −2,811,750 |
| Net with centre off the quintic | $16(5-e)$ | 3,280 |
| Extra CM sheaves over the repeated line | $0$ | 0 |

## Local hypotheses to check

We use the common fixed-polynomial assumptions in [the direct calculation](../fixed_msw/CALCULATION.md).
The following additional sign and deformation assumptions are explicit.
The formulas here do not prove them, and the resulting specialization can
be removed when using the modular files.

1. On the length-five ordinary incidence, use the regular sign $+1$ over
   both evaluation jumps. This includes the degenerate quadrics, the
   change from an ambient line to a contained line, and nonreduced divisors.
   Away from the jumps use the ordinary point calculation.
2. Use the regular sign $+1$ on the marked grade-four charts, including
   their canonical marks. Use vanishing of the signed extra CM integral
   on the repeated-line chart. For instance, constancy of its local
   weight on the punctured affine fibre described below suffices.
3. For a net with centre outside $X$, use the transverse quadratic
   model of the [alternating-net calculation](../fixed_msw/CALCULATION.md#weights-of-the-alternating-nets)
   with the four additional smooth centre parameters. The weight at wedge
   radical dimension $a$ is then $(-1)^{13+a}$.

Here are two particular reasons to keep these qualifications. The smooth
unit jump at four points can be singular at five. Also
$H^0(I_R(2))\to H^0(N^*_{R/X}(2))$ has rank six and target dimension
eight. The conormal surjectivity used at the higher ranks of the
[neutral series](../fixed_msw/NEUTRAL.md) fails at rank two. The
repeated-line Euler counts still make sense, but that proof of the
weights cannot be carried over without an additional argument.

## Which hulls occur

A section on either side of a neutral CM hull gives the surface unit.
The plane projection without a section gives no profile before grade
four. At five it gives precisely two. In notation recording negative
slopes and their multiplicities, they are
$$
(1^3,2^2,3^2,4^3)\quad\text{with slack one},\qquad
((1/2)^2,(3/2)^2,(5/2)^2,(7/2)^2,(9/2)^2)\quad\text{with slack zero}.
$$
A non-CM sheaf in these profiles is a one-point modification of a
grade-four hull. For a CM sheaf $F$ at five put $G=F^\vee_P(1)$.
The two section counts of $F(1),G$ add to at least five by Riemann–Roch.
Both are at most three by the profiles. For the half slopes the extremal
plane bundle is $\Omega^1(1)$ with the corresponding twist. For integral
slopes the bound follows by semistability of the top term. We may first
choose the dual orientation with $h^0(G)=3$. Moreover $h^1(F)\le1$.
In the fractional case the Euler sequence gives this bound. In the
integral case at most one plane factor spends a unit of discriminant,
and after twisting to slope zero it is an extension of factors of
rank one with at most one point missing. This follows by the section
test on the factor and its successive slope-zero quotients.

Use the three-column extension by $\mathcal O_X(-1)^3$ as at grade four.
The middle sheaf $A$ has $\chi(A)=-5$ and admits at least
$15-h^2(F)\ge4$ maps to the unit. The same wedge argument gives
$A^{**}=\ker(\mathcal O^4\to I_B(1))$, with $B$ cut by three or
four independent linear forms. Now $W=A^{**}/A$ has degree that of
the curve part of $B$ and $\chi(W)=\chi(\mathcal O_B(1))$.

* Four forms give a point outside $X$, since $W$ is pure or zero.
  These are nets in the six-dimensional space of alternating forms.
  The grade-four stability and determinant test is unchanged.
* Three forms give a line $R\subset X$. Put
  $A_R=\ker(\mathcal O^3\to I_R(1))$. Then
  $A=\ker(A_R\oplus\mathcal O\to\mathcal O_L(1))$ for a line $L$.
  The last entry $s$ is nonzero since $H^0(A)=0$. Let $p$ be its zero.
  All three Koszul sections of $A_R(1)$ must be projections of
  columns, by the same primitive quotient test as at grade four.
  If $L\ne R$ these generate the fibre at $p$. The map on this fibre
  must be nonzero to give a surjection and so prohibits full projection.
  Thus $L=R$. Here the Koszul sections take values in the first summand
  of $A_R|_R=\mathcal O(3)\oplus\mathcal O(-4)$.
  They are killed by the quotient to $\mathcal O_R(1)$. The fourth
  entries of the columns are arbitrary forms through $R$, subject to
  their symmetric product being nonzero.

Both cases give $h^0(A(1))=6$ and hence $h^0(F(1))=3$. The orientation
choice therefore loses no case and introduces no factor of two.
In the second case the map from $A_R$ has six parameters before the
three row changes. Its value at $p$ is nonzero, fixing the relative
scalar. There are two remaining affine parameters. For the columns
the symmetric products form a punctured affine six-space and the kernel
has dimension three. This explains the zero Euler number used in the
second hypothesis. The quotient of the columns is an extension of
$\mathcal O_R(-5)$ by $I_{R/P}$, from the Koszul relation and the one
extra condition at $p$. A proper subsupport gets at most one degree
of pole, so it cannot destabilize.

## The excess for length five

Quadrics miss a value precisely when a line contains length at least
four. One proof first considers the image of linear forms on the
scheme. Rank two gives a line. At rank at least four, growth up to
saturation gives all five quadratic values. In rank three the scheme
lies in a plane. If the quadratic image has rank at most four, two
independent conics contain the scheme. Bézout forces a common line,
leaving length at most one off the line, with the residual defined
by the ideal quotient. For a noncollinear scheme the length-four
subscheme is unique, since two distinct lines intersect in length at
most one. The length-five divisors have defect two. All jump schemes
are planar, hence smooth points of the length-five Hilbert scheme
by the planar tangent count.

First let the line be outside $X$ in the sense of being noncontained.
Four collinear points are its quintic intersection minus a residual
point. The incidence of these choices has Euler number $4e-2N$.
For each such scheme $G$ add a point, allowing collisions. The choices
are the projective fibres of $I_G$ and have total Euler number
$e+2\,\#\operatorname{Supp}G$, since $G$ is curvilinear.
Exactly one choice gives five collinear points. The total Euler number
with a distinguished support point of $G$ is $e(e+2)-4N$. Indeed
distinct points give $e(e-1)$ and a coincident point requires a
tangent direction with fibre $\mathbb P^2$. Remove both kinds of
ordered points on each contained line. Hence the defect-one contribution
is $(4e-2N)(e-1)+2(e(e+2)-4N)$. The defect-two contribution is
$2(10-N)$.

For a contained line, the degree-four divisor space is $\mathbb P^4$,
and with one support point selected its Euler number is $2\cdot4$.
Remove all collinear additions, of Euler number $5\cdot2$.
This gives $(5e+6)N$ at defect one. The degree-five divisor space
gives $12N$ at defect two. Adding yields the excess in the table.

## Marked nets and pairs

For a grade-four net centred at $p\in X$, take a marked point
$z\ne p$. The fibre of $A_p(1)$ is three-dimensional, generated by
the six Koszul sections. A quotient direction cuts out a hyperplane
of sections. The number of three-planes in that hyperplane is ten in
Euler measure. Remove the bad nets $\wedge^2 W$ for three-spaces $W$
isotropic for the given decomposable functional. Such $W$ form a
projective line. The contribution per $z$ is $3(10-2)=24$.
At $z=p$ the fibre has dimension four. Indeed three local parameters
and a redundant generator give three Koszul generators and one free
generator. The Koszul sections reach only the former three. Apart
from one quotient direction they give the same decomposable test,
so the answer is $24+16$. This accounts for $e(24e+16)$.

For skew lines the product space has dimension nine. Off both lines
evaluation removes one. On either line the usual value is nine and
the extra generator is present after two independent normal conditions,
giving $9+7$. Thus each pair gives $8(e+4)$. For a repeated line the
tensor space has dimension eleven, kernel dimension five and image
dimension six. The calculation at a single point needs only the
quadratic normal **fibre**, generated by products of linear forms.
Away from the line evaluation leaves Euler number five. On it the
three-generator quotient gives $11+2(11-2)$ before removal of the
zero determinants, whose contribution is $5+2(5-1)$. The difference
is sixteen. Thus each line gives $5(e-2)+32$.

Finally for an off-quintic centre the whole net Grassmannian has twenty
coordinate three-planes. The four coordinate triangles give bad nets.
Each of the other sixteen has radical dimension one or three, by pairing
complementary edges. The signed integral over the Grassmannian in
hypothesis 3 is sixteen by torus invariance of the weight. The centre
has Euler number $5-e$.

The cancellation of all terms linear in $N$ and all terms linear in $e$
is an arithmetic check. It does not establish any local sign.
