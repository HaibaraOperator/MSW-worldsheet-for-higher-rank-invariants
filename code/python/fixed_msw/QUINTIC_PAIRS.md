# More quintic coefficients at degrees one, two and three

[Data](../../../data/X5/X5.csv) · [Coverage](COVERAGE.md) · [Calculation](quintic_pairs.py) · [Charts](line_ideals.py) · [Checks](verify.py)

This extends 17 series by 32 nonzero terms. We use the [fixed-polynomial incidence calculation](PAIR_PROJECTION.md#local-weights-at-fixed-charge) with its geometric and local deformation assumptions. These arguments require independent mathematical review. The inputs are the generic hypersurface geometry and the rank-one worldsheet trace. The calculation uses no GV or PT indices and no change of stability.

The loss $i$ in the table is relative to the first allowed grade. In the CSV take $j=\lfloor rd/2+d^2/(10r)-P(d)\rfloor+i$.

| Degree | Ranks | New losses, inclusive | Added |
|---:|---:|---:|---:|
| 1 | 5–10 | $2r,2r+1$ | 12 |
| 2 | 5 | 8 | 1 |
| 2 | 6 | 10, 11 | 2 |
| 2 | 7–10 | $2r-2$ through $2r$ | 12 |
| 3 | 6–10 | $r+1$ | 5 |

| Model | $r$ | $d$ | $j$ | Power of $q$ | $\Omega=\overline\Omega$ |
|---|---:|---:|---:|---:|---:|
| X5 | 10 | 1 | 27 | $-60647/300$ | −9,355,807,493,313,163,764,747,219,563,500 |
| X5 | 10 | 2 | 31 | $-29719/150$ | 1,904,165,442,830,070,344,352,364,797,723,000 |
| X5 | 10 | 3 | 26 | $-60923/300$ | −2,322,141,476,756,735,481,474,874,250 |

## Combined formula

Write $V=m_r-rd+P(d)$, $q_0=V-i$ for the Euler characteristic and $N$ for the number of lines. Let $p_a$ be the point Euler numbers, $B_y$ the [signed curve factors](CALCULATION.md#small-curve-counts) with free points removed and
$$
 A_y(a)=\sum_{j=0}^a p_{a-j} B_y(j).
$$
The higher terms for $y=1,2,3$ are given by [the fixed ideal calculation](CALCULATION.md#local-weights-at-the-isolated-curves). Only the first three $B_4$ are needed. Set $b=i-r-2+d$, $c=i-2r-2+2d$ and use an empty sum for an absent signature. We obtain
$$
\begin{aligned}
 (-1)^{V-1}\overline\Omega_{r,-d}[j]
 &=q_0 A_d(i)\\
 &\quad+(-1)^d(q_0-r)N\sum_{t=0}^b(t+1)A_{d+1}(b-t)\\
 &\quad+(q_0-2r)\sum_{t=0}^c B_2(t)A_{d+2}(c-t).
\end{aligned}
$$
The final term occurs only for $d=1,2$. To see the widths and the signs, use the [conjugate ideal convention](CHARGED_PAIRS.md#the-two-presentations-in-the-conjugate-class). At fixed charge the [map test](CALCULATION.md#fixed-charge-map-test) leaves precisely $(x,d+x)$ with $0\le x\le2$ in degrees one and two, or $0\le x\le1$ in degree three. For $x>0$ take the arrow $B_D\to I_{\widetilde W}$ with pole curve $U$ of degree $x$ and intersection of degree $d+x$. The available loss is
$$
 i-\big(rx+P(d)-P(x)-P(d+x)\big).
$$
It equals $b$ for $x=1$ and $c$ for $x=2$. The projective sign with width $q_0-rx$ combines with the sign of the available loss to give exactly the displayed formula. The ordinary term uses the unit arrow. The program checks the proper-support inequality in both orientations,
$$
 2\max((d+x)r-ad,xr+ad)<5ar(r-a)\qquad(0<a<r),
$$
at the largest $x$. It also checks $2P(y)<ry$ for every possible positive subdegree through $d+x$.

For the line pole the signed factor without free points is $N(t+1)$. For the conic pole the factors through loss two are
$$
 C,\qquad 2C-\binom N2,\qquad 3C-4\binom N2-2N ,
$$
where $C$ counts smooth conics. Indeed use divisors of length at most two on a smooth conic, at most one point on two skew lines, and at loss two the [minimal ribbon family](CALCULATION.md#small-curve-counts) with no point. For a disconnected union the section is nonzero on both components, so the two independent scalars of the target normalize it on each component. On the smooth curves the divisor spaces give the actual smooth local germs as in [the graph case](PAIR_PROJECTION.md#local-weights-at-fixed-charge). The unmarked ribbon uses the twisted dual of its ideal. Its family has dimension one, giving the minus sign. This is why no extra point series multiplies $B_2$ on the pole side.

## A point bound at the two extra lengths

We need a refinement of the [ordinary conic argument](TWO_PAIRS.md#the-ordinary-bound-on-x5) down to $a=4$. A functional on an ordinary finite scheme killing degree $a\ge4$, after quotient by its annihilator to make its multiplication pairing perfect, is supported on a line or a plane conic through length $2a+3$. Here is a proof including length eleven at degree four.

Let $Y$ be this perfect quotient. Up to length $2a+2$ use the previous argument. If its span has dimension at least three, cut through three units of length inside the span. In degree $a-1$ the residual lies on a line or on a conic by the previous bound. In the latter noncollinear case its length is at least $2a$ and a hyperplane through its plane leaves at most three, impossible. Thus there is a line $L$ meeting $Y$ in length at least $a+1$. For every linear form $h$ vanishing on $L$ with $h\lambda\ne0$, the residual has length between $a+1$ and $a+2$ and is collinear.

Let $J=I_L\mathcal O_Y$. If $J^2=0$, then $J$ is isotropic and $\dim J\le a+1$. Every nonzero such $h$ generates all of $J$ by the lower length bound. Two independent images are impossible, since some nonzero linear combination would have zero image in a chosen nonzero simple quotient. The span of $Y$ would be at most a plane. If $J^2\ne0$, two generic such forms have nonzero product on $Y$. Their common residual has length at least $a$, so their two residual lines are the same line $M$. By linearity $I_L I_M$ kills $Y$. Equality $L=M$ was already treated. For two intersecting lines every linear form through both is killed on $Y$ by the ideal of the intersection point. Its residual has length at most one and hence it vanishes on $Y$. This again gives a plane. For two skew lines the restrictions are independent and the two parts require $2(a+2)$ values, impossible.

In the plane a line through length three has residual on a line or a conic. A noncollinear residual would give a conic leaving at most three points, too few at degree $a-2$. A line residual gives the required reducible conic. If no line goes through three, use a conic through five. A nonempty residual has length at most $2a-2$ in degree $a-2$ and hence lies on a line or conic. When $a=4$ this follows in the plane simply because the six quadratic values have rank at most five. A line is excluded, and a noncollinear residual has length at least $2a-2$. Its conic leaves at most five, which if nonempty must be collinear by the degree $a-2$ line bound. This proves the assertion.

On X5 a line with at least $a+2$ values lies on the threefold. A noncollinear quotient on a conic has length at least $2a+2$. Beyond ten this forces a smooth conic in X5. Indeed if a component line belongs to X5, the residual on the other line, possibly the same one, is cut by the plane quartic left after removing that line from the quintic. It needs at least $a+1>4$ values. This would force a second line in the same plane or a doubled line, both [excluded by genericity](CALCULATION.md#the-nonplanar-competitor-and-primitive-cost-four). At $a=4$ the extra possibility is the entire length-ten intersection with an ambient conic having no component on X5.

## The ordinary degree-one ideal

Let $K=I_R/I_W$ be the length-$i$ marking on a line $R$. For a functional $\lambda$ on $K$ killing the ambient values of degree $r$, apply the preceding bound in degree $a=r-1$ to the functional on the cyclic module of each linear generator $g$. Equivalently work with $\lambda_g(f)=\lambda(fg)$ on the coordinate algebra. All their perfect supports lie in the common finite scheme defined by the annihilator of $\lambda$ as a module vector. Its length is at most $i$ since its algebra is the cyclic module generated by $\lambda$ in the dual of $K$.

The possible support on a fixed line or conic is a linear condition on $g$. There are finitely many such curves on the generic quintic. A length-ten ambient conic intersection at $r=5$ needs a separate check. At most one such conic can occur, since two would share at least nine values in the common scheme of length at most eleven. Distinct conics with no common component meet in length at most four. If they share a line, the intersection in X5 has length at most six. For different planes their scheme intersection is already on the line. For the same plane use the equation of the common line, with residual supported at the intersection of the two remaining linear equations. This argument includes a double line. Thus the space of $g$ is contained in a finite union of linear subspaces, and one common line or conic works for all $g$.

In the ambient conic case the degree-four functions on the length-ten intersection span nine values by plane restriction. All generator functionals are therefore constants $a_j$ times the same perfect functional. The Koszul relations force $a_i g_j-a_j g_i$ to vanish on that scheme, so its plane contains $R$. Write the quintic as $\sum g_j F_j$ with $F_j$ quartic. The relation forces $\sum a_j F_j$ to vanish there, hence on the whole conic by the same restriction statement. On the plane the $g_j$ are one linear form times the $a_j$, so the conic lies on X5, a contradiction.

If the common curve is a smooth conic on X5, its plane is disjoint from $R$. Indeed the intersecting line-conic case is excluded by genericity. For disjoint curves a line meeting the plane imposes one additional condition, and the quintic restrictions to the curves are independent. For the latter assertion use the linear plane equations and the conic equation, which together have no base point on the line and span its restrictions in degree five. The line and conic families have dimensions six and eleven before these conditions, while containment imposes six and eleven equations. The linear generators of $I_R$ thus span all linear forms on the conic plane. Their degree-$r$ multiples reach the full conic twist and separate any quotient of length at most $2r+1$. No such missed functional is possible.

It follows that a nonzero functional is killed by the ideal of a single line $U$. The [line quotient argument](CHARGED_PAIRS.md#recovering-a-single-quotient-even-for-ru) works through $i=2r+1$. In particular two disjoint lines would use at least $2r+2$ values, and the restricted module on the repeated line has degree at least $2-i>-2r-4$ after the marking. This gives the unique generic-image correspondence for the line pole.

## The ordinary degree-two ideal

We extend the [ribbon proof](RIBBON_PAIRS.md#the-ordinary-ideal) as follows. For the CM part of characteristic $s$, let the number of points be $n=i+1-s$. We only need $i\le2r$ and equality requires $r\ge7$.

* A smooth conic has $n=i$. If the functional is zero on the two linear generators and their submodules, the elliptic residual separates all $n<3(r-2)$ values. Otherwise a nonzero generator functional lies on a line, except possibly on a smooth conic of length $2r$ at equality. This last cyclic module then exhausts $K$. For a different conic the restrictions of the ideal reach the whole twist, and for the same conic the conormal is $\mathcal O_{\mathbb P^1}(1)^2$. The generator and relation degrees through five, restricted to the conic, give all sections in twist $r$. Either case separates the quotient. In the line case, after multiplying by a linear equation of the supporting line the functional vanishes on the linear submodule. The remaining quotient has length at most $i-r-1<3(r-3)$ on the elliptic residual, reached by the quadratic generator with coefficients of degree $r-3$. Thus the equation kills the whole functional.
* For two skew lines $n=i-1\le2r-1$. The common linear generator and the quadratic products give the [same graph test](RIBBON_PAIRS.md#reduced-curves), including the [five-value exception](RIBBON_PAIRS.md#five-points-on-an-ambient-line). When $n>2r-3$, $r\ge6$ and the new bound is needed for quadratic generators at $a=r-2$. At $r=6$ there can be a length-ten ambient conic only if all ten values are used. All quadratic generator functionals would be proportional and the linear one would vanish, by the rank-nine restriction in degree four and full restriction in degree five on that conic. In coordinates $x_0,x_1,y_0,y_1$ of the three-space the quadrics are $x_j y_l$. The relations with the common linear generator force the scheme into this three-space. A nonzero constant image of one product forces a linear relation on the $x$ coordinates and independently on the $y$ coordinates by the row and column relations. This would give a line. For a smooth conic on X5 the two line ideals each span all linear forms on its plane. If one generator functional uses this conic, every nonzero generator functional uses the same conic, as the remaining length is at most one and other conics meet it in at most four points. This is impossible by surjectivity onto the conic twist. The remaining graph cases are unique since $n<2r$.
* For a ribbon on $R$ keep the [square filtration](RIBBON_PAIRS.md#double-lines) and write $l$ for the length on the quotient line and $q=n-l$ for the length on $I_R^2$. Now $s+n\le2r+1$. If $r+4-s-l\le-2$, then $q\le r-5$, enough for generation of the kernel of the $q$ values in degree $r$. Otherwise a miss requires $q\ge r$ and $s+l\le r+1$. We have $q\le2r-2$. At the new equality $s=3,l=0,r\ge7$. The only extra possibility on a quadratic generator is a length-$2r-2$ conic on X5, which exhausts the marking. The products of the line equations span the entire conic twist as its plane is disjoint from $R$. This again excludes a miss. For the remaining graph the [quotient proof](RIBBON_PAIRS.md#a-missed-line-quotient-on-x5) still applies, since $r+3-s\ge l-1$, $r+2\ge s-4$ and $s-n>-2r-4$.

In all cases we recover the unique line quotient for a generic-image arrow and its duality section. There is no unidentified conic functional in this range.

## Degree three with one further point

Let $r\ge6$, $i\le r+1$, $s$ the characteristic of the CM cubic and $n=i-s$ the marking length. We show that the ambient restrictions are onto. This argument is also used at twist $r-1$ for the degree-two calculation when its marked degree-three ideal has characteristic $r$.

For a plane cubic the linear generators separate all but possibly the last value at $n=r+1$. A miss there requires the whole quotient on a line in X5. The line is disjoint from the cubic by the [incidence count](CALCULATION.md#cm-curves-and-their-deformations), and its ideal restrictions are spanned by the plane equations and cubic in degree $r$. Indeed on the line a nonzero linear equation suffices away from one point, where the other generators separate. A functional killing the linear submodules is zero on the remaining conic quotient since $n\le 2(r-3)+1$. For a twisted cubic the quadrics have the same test with $n=r$ and a generator multiplier of degree $r-2$. The line is again disjoint. A twisted cubic and a line are parametrized by 16 and six dimensions. For a meeting in length $u=1,2$ the loss of parameters is at least $2u$, by choosing the meeting point and line direction or the length-two scheme on the cubic. The independent containment conditions in degree five are $16+6-u$, since the quadratic generators restrict on the line to a system with common divisor of degree $u$ and otherwise no base point. No larger intersection is possible. In the disjoint case the restricted quadrics span all values after multiplication to degree $r$.

The remaining reduced cases are a disjoint conic and line or three disjoint lines. The conic and line are cut out by the quadratic products of the two complementary coordinate groups and the conic equation. For three lines the products through degree three generate the ideal. The restrictions to the components are independent in the required twists. For a ribbon and a disjoint line the ribbon characteristic is $s-1\ge3$. The ribbon ideal is generated through degree $s-1$ by the [restriction bound](CALCULATION.md#restriction-on-the-ordinary-ideal-chart). Its product with the other ideal is generated through $s$. Restrict first to the ribbon in degree $r\ge s-1$ and then correct on the line by squares of the ribbon's line equations. Thus for a positive marking length in these cases $r-s\ge n-1$ suffices.

For a triple structure on a single line $R$, we prove regularity in degree $s$. The structure contains the cube of the line ideal in its defining ideal since this holds generically and the structure is pure. If the square has zero image, the structure is the first thickening $I_R^2$ by the same purity test, with $s=5$. The conormal map on sections is onto in degree $s-1=4$. Otherwise the square layer is a line bundle, and the first layer has a free quotient $\mathcal O_R(a)$ with $a\ge1$ and torsion of length $v$. Multiplication identifies the square layer with $\mathcal O_R(2a)$ since it kills torsion and is surjective. Therefore $s=3+3a+v$. For $j=s-1$ the following lifts are onto on sections.

1. From the conormal $\mathcal O_R(1)^2$ to the first layer the kernel has degree $2-a-v$. The ambient conormal relation has degree $-5$.
2. For the square layer the ambient symmetric square has kernel $\mathcal O_R(-6)^3$. The products of the two coprime forms defining the quotient to $\mathcal O_R(a)$ have two syzygies of degree $a-1$, giving kernel $\mathcal O_R(3-a)^2$ from $\mathcal O_R(2)^3$.

In the second case $j\ge5$. All these kernels in twist $j$ have zero first cohomology. Lifting successively gives full restriction in degree $s-1$ and above. Also the structure sheaf in twist $s-2$ has zero first cohomology by its three layers. This proves regularity and the desired marking estimate even when the first layer has torsion.

## The other presentations and cancellation

For the line pole we need vanishing of the higher cohomology of $I_{\widetilde W}\otimes I_U(r)$. Use the [relations of the line](CHARGED_PAIRS.md#tensor-restriction-on-x5-and-x6). It suffices that the intersection ideal have full restriction at $r-1$ and that $H^1(\mathcal O_{\widetilde W}(r-5))=0$. For degree two the largest loss is $r$ and the [longer degree-two restriction](CALCULATION.md#ordinary-degree-two-at-the-longer-length) at $r-1$ applies. For degree three use the [earlier bound](CALCULATION.md#restriction-for-the-cubic-with-points) for characteristic through $r-1$ and the preceding proof for characteristic $r$ at $r\ge7$. On a cubic the twist $r-5$ is positive for $r\ge6$. In rank five at $b=3$ the only obstruction in twist zero is the elliptic plane cubic. Present its unmarked tensor by the cubic ideal, restricting relations through degree five to the line. The ideal of the cubic in twist four separates three marks. Its linear entries suffice on their submodule and the remaining conic receives the twist $4-3=1$, of degree two on the rational curve. This gives exactly three values, including a nonreduced divisor. For degree four use the quartic ideal to present the unmarked tensor, restricting the relations through degree five to the line. For the plane quartic with at most two marks, the generators through degree four have multipliers of degree at least $r-5\ge1$ in the product with the line ideal. This separates the marks. The elliptic quartic has no marks here.

For a pole of degree two the intersection curve is one of the following.

* In degree one it is an elliptic plane cubic with at most one mark or a twisted cubic. For the unmarked tensor use these cubic ideals with relations through degree five restricted to the conic or to two skew lines. The mark is separated by products of generating degrees at most $3+2$.
* In degree two it is a residual plane quartic with at most two marks or the [elliptic quartic](CALCULATION.md#cm-curves-and-their-deformations). Use their generators through degree four and relations through five, restricted to the degree-two pole curve. For the minimal ribbon restriction in generator twist $r-4\ge3$ is onto. Indeed the map of the three ordinary line equations to its conormal quotient is given by quadratics without common zero. Two generic combinations are coprime and their products with quadratic coefficient forms already span the quotient in twist three. For a marked plane quartic the pole is a smooth conic or two skew lines. Products of the generators of the two ideals have degree at most six, and $r\ge5+c$ separates the allowed marks.

These arguments give the [tensor vanishing](TWO_PAIRS.md#the-degree-two-tensor-and-weights), including when a finite quotient meets the pole. To recover the presentations from the hull one needs only $H^2(I_{R'}\otimes I_U(r))=0$ for a competing CM intersection curve $R'$. The pole ideal is generated through degree two except possibly for the minimal ribbon, where degree three suffices by its conormal sequence. At the corresponding twists $H^1(\mathcal O_{R'}(r-g))=0$ for all the competing curves just listed or of smaller degree. The relation bundle has zero third cohomology as in the preceding tensor test. Thus the same scalar and degree argument recovers the intersection uniquely and distinguishes all three presentations.

For the degree-two pole there is no shared component with the intersection curve at these losses. In particular a plane quartic residual to a line has no line component. A splitting into two conics is excluded since they would meet, and a planar double conic would give a nonpositive conormal quotient on an isolated conic. The elliptic quartic is smooth on a generic quintic. Thus the [finite-image cancellation](PAIR_PROJECTION.md#finite-image) removes the auxiliary zero equations of this presentation. It applies to the smooth and disjoint curves with marks. At the ribbon there is no available loss for a mark on either side. For the line pole the generic images correspond exactly to the functionals classified above. In degree three there is no graph inside a relevant quartic and the ordinary calculation has no miss. This completes the cancellation at the given Hilbert polynomial.

## Finite checks

The [chart verifier](line_ideals.py) enumerates the local monomial ideals by nested ordinary partitions. The transverse staircase is present in every slice, and only the other boxes count towards the finite length. To keep memory bounded it retains the smaller side of a gluing and streams the larger side. When the sides have different lengths the swapped pair has the same tangent dimension and fixed part by interchanging the two affine charts. For weights $(x,y,z)$ of the first chart the second axial shift is $y+z-x$. It must be at least the negative remaining length to contribute to gluing. A tangent vector restricting to zero has all its nonzero generator images among the finite boxes, so those weights are included regardless of this bound.

For the double line this tests 17,645,949 ordered pairs through length 18. Its last three normalized factors are 285, 330, 385. The straight and fork triple-line profiles use 659 and 3,334 pairs through lengths five and six respectively. For a smooth line the [separate local potential](CHARGED_PAIRS.md#signed-calculation-at-a-smooth-graph-through-nineteen-points) applies unchanged through length 21, with 317,627 one-chart choices at that length. All normalized factors are checked against geometric products.

The [arithmetic verifier](verify.py) reconstructs $A_{d+1}$ and $A_{d+2}$ by dividing the adjacent CSV coefficients by their signed widths. When those rows already include a line pair it first subtracts that term using the next higher degree. It then removes the free point series from the first three entries of $A_2$ to recover the pole factor. This checks all 32 new terms and the ten previously computed degree-three terms at $i=r-1,r$. Every new row has vanishing multicover contribution. These checks do not prove the geometric input.

At the following loss the signature list grows for degree one at rank five, degree two in ranks five through seven and degree three in rank six. Otherwise the next cases would require conic quotients at degree one, the third unit of loss on a conic and quartic pair at degree two, or the next quartic coefficient and further cubic evaluations at degree three.
