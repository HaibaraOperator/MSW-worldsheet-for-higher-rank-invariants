# Degree two with a graph and a degree-three ideal

[Calculation](CALCULATION.md) · [Two presentations](PAIR_PROJECTION.md) · [Degree one](CHARGED_PAIRS.md) · [Implementation](charged_pairs.py) · [Tests](verify.py)

The following 28 new coefficients use the fixed-polynomial argument of the preceding two notes. The main additional case is a nonreduced degree-two curve. In that case there can be missed values even with no added points. These calculations use no GV or PT data or wall-crossing formula. The geometric and local arguments need independent review.

| Model | Ranks | Added losses $i$ | Count |
|---|---:|---:|---:|
| [X5](../../../data/X5/X5.csv) | 5–10 | $r+2$ through $2r-3$ | 21 |
| [X6](../../../data/X6/X6.csv) | 7 | 7 | 1 |
| [X6](../../../data/X6/X6.csv) | 8–10 | $r$ and $r+1$ | 6 |

| Model | $r$ | $d$ | $j$ | Power of $q$ | $\Omega=\overline\Omega$ |
|---|---:|---:|---:|---:|---:|
| X5 | 10 | 2 | 28 | $-30169/150$ | 3,447,309,074,071,207,910,768,120,019,875 |
| X6 | 10 | 2 | 21 | $-3643/30$ | −31,818,024,020,626,544,156,838,048 |

Use $j=i+r-P(2)$, $V=m_r-2r+P(2)$, $i_0=r+P(2)+1-P(3)$, $b=i-i_0$ and $M=V-i_0-r$. With $A_d(a)$ as in the [degree-one formula](CHARGED_PAIRS.md), the result from $b=0$ up is
$$
 \boxed{\displaystyle
 \overline\Omega_{r,-2}[j]
 =(-1)^{V-1}(V-i)A_2(i)
  +(-1)^{M-1}(M-b)N\sum_{t=0}^b(t+1)A_3(b-t).}
$$

## Fixed charge and the higher ideal

The only signatures at each grade are $(0,2)$ and $(1,3)$, with costs $0$ and $i_0$. In the [conjugate convention](CHARGED_PAIRS.md#the-two-presentations-in-the-conjugate-class), the two arrows with nonzero determinant are
$$
 \mathcal O_X(-r)\to I_W,\qquad B_D\to I_{\widetilde W}.
$$
Here $W$ has degree two and characteristic $i-P(2)$, $\widetilde W$ has degree three and characteristic $b-t-P(3)$ and $D$ is a degree-$t$ divisor on the graph $U$. The same intersection and sum with the unit recover the two presentations. For proper support of rank $a$ the sufficient inequalities on both sides are $2\max(3r-2a,r+2a)<kar(r-a)$. For uniqueness of the ordinary embedding use $2P(x)<rx$ for $1\le x\le2$.

The needed higher vanishing is
$$
 H^{>0}(I_{\widetilde W}\otimes I_U(r))=0 .
$$
We use the [relation bundle](CHARGED_PAIRS.md#tensor-restriction-on-x5-and-x6) of $I_U$. On X5, write $c$ for the characteristic of the CM part of $\widetilde W$, leaving at most $b-c$ marks. The generating degrees are at most three for the plane cubic and two for the twisted cubic, and at most $c+2$ for $c\ge2$ by the [degree-three bound](CALCULATION.md#restriction-on-the-ordinary-ideal-chart). The twist $r-1$ gives every value on this curve and its marks since $b\le r-3$. For rank at least six, $H^1(\mathcal O_{\widetilde W}(r-5))=0$ by the same finite projection bound. At rank five use the same argument for the twisted cubic and the disjoint line and conic. For the plane cubic use the unmarked tensor calculation, with relations of degree at most five restricted to $U$, then the evaluation of its ideal in degree four on at most two marks.

On X6 we use just the [pencil and its isolated residuals](CALCULATION.md#three-marks-on-a-linear-pencil-flag-q) through $b=3$. For a pencil, apply the unmarked tensor calculation with its two linear equations and then evaluate its ideal in degree $r-2$ on at most $b$ marks. The multipliers have degree $r-3\ge4$, enough even for the full triple fibre. The isolated graph cubic is a quadratic lift of a plane cubic with no marks remaining. Its restriction is onto in degrees $r-2$ and above and $r-6\ge1$ suffices on the elliptic curve. These tests prove the assertion, including on shared components.

The same vanishing with the degree-three CM ideal implies the uniqueness argument for a competing CM presentation. For the exclusion of the first type in the second, only $\operatorname{Ext}^1(I_C,B_D)=0$ for a degree-two CM ideal is needed. It follows from $H^2(I_C\otimes I_U(r))=0$. In the relation bundle proof this needs only $H^1(\mathcal O_C(r-g))=0$ for $g\le w$ and $H^3(E(r))=0$. The latter follows from $H^2(I_U(r))=0$ and the positive twists of the generators. These weaker tests allow arbitrary ribbon characteristic.

Thus we can apply the [projective weight identity](PAIR_PROJECTION.md#local-weights-at-fixed-charge) and [finite image cancellation](PAIR_PROJECTION.md#finite-image). It remains to match the generic images with the nonzero functionals on $H^1(I_W(r))$.

## The ordinary ideal

Let $C$ be the CM part of $W$, $c=\chi(\mathcal O_C)$, $K=I_C/I_W$ and $n=i-P(2)-c$. Except in the ribbon case handled below, $H^1(I_C(r))=0$. Thus we have a functional on $K$ killing degree-$r$ ideal sections, with twists trivialized in an affine chart. We seek a unique line $U$ through which it factors in the sense $\lambda(I_U K)=0$.

For such a graph set $H=I_C|_U$ and $J=\operatorname{im}(I_W|_U\to H)$. In the following reduced cases restriction to $H(r)$ is onto, with no higher cohomology. For the conics and elliptic residuals use the complete intersection equations in the ambient space, with relations through the hypersurface degree restricted to $U$. For two skew lines on X5 their common linear equation and the four transverse quadratic products give the ideal. In their three-space the products have linear syzygies from the two pairs of coordinates, by the tensor product of the two resolutions in separate variables. Restoring the common equation adds the Koszul relations with it. The threefold adds the relation of degree five. Thus the same test applies. In the X6 case of two skew projections there is no missed value, as checked below.

As in the [line calculation](CHARGED_PAIRS.md#recovering-a-single-quotient-even-for-ru), the functionals through $U$ are $H^1(J(r))^*$. If $U$ is not a component, the torsion-free part has rank one. On one of two skew lines, $H=\mathcal O_U(1)^2$ and $\deg J\ge2-n$, so both summands cannot have degree at most $-r-2$. We get a unique surjection $I_W\to Q=\omega_U(-r-D)$ up to scalar and a unique projective section specifying $D$. Conversely any such surjection with $D$ effective supplies a nonzero functional by the same diagram. In general its kernel is the degree-three ideal of loss $b-t$, by the characteristic and genus bound. This also shows directly that the map on first cohomology is surjective, since $H^2(I_{\widetilde W}(r))=0$. The latter follows from the same curve bounds at twist $r$. Thus a case with no missed functional permits no such quotient.

### Reduced curves

* On X5 a smooth conic has $n=i\le2r-3$. If the two linear generators have zero functional on their cyclic modules, only the elliptic residual in twist $r-2$ remains, and $n<3(r-2)$. Otherwise the [ordinary point bound](PAIR_PROJECTION.md#ordinary-coordinates) in degree $r-1$ forces a line on the quintic, since at least $r+1>5$ points are used. All nonzero linear functionals give the same line by length. After the corresponding submodule there are at most $r-4$ remaining values. Multiplying the functional by a linear equation of the line kills that submodule and leaves the quadratic generator with multipliers through degree $r-3$. Thus the equation kills the entire functional.
* For two skew lines on X5, $n\le2r-4$. Apply the same point bound to each generator, now down to degree $r-2$ on the multipliers. The resulting lines coincide by length, since each requires at least $r$ values and the union of two different length-$r$ line schemes has length at least $2r-1$. At rank five use the test below.
* On X6 a residual elliptic curve has $n=i\le r+1$. A nonzero functional on a linear generator uses all $r+1$ values on a graph by the [cover bound](PAIR_PROJECTION.md#a-bound-on-missed-point-evaluations) at $r-1$. Its cyclic module then exhausts $K$. Otherwise the quotient by the linear entries is on the residual graph in twist $-4$, which gives the required line and requires at least $r-2$ values.
* For a sextic conic graph $n\le r$. At rank seven there are at most six marks and degree five separates all their values, even for the quadratic generator. At ranks eight through ten apply the cover bound at $r-2$, again using the whole quotient for a nonzero functional.
* For two X6 lines with skew projections $n\le r-1$. Multiples of the products of their projected linear generators supply their entire submodule by the monomial bound. Modulo them the two remaining ideals are the residual elliptic sheaves in twist $-2$ on the disjoint pencils. The products cut the union of the two pencils and restriction to that union is onto in degree $r$. Indeed write a function as a quadratic polynomial in the sheet coordinate with ordinary coefficients in degrees $r,r-2,r-4$ and restrict to the two skew base lines. The elliptic twists $r-2$ separate all the marks.

### Five points on an ambient line

At $r=5$ a functional on a quadratic generator may use just five values. Apply this test also to the quadratic generators of a squared line ideal. The point argument gives an ordinary line in the ambient space. If it is not contained in X5, the common scheme is exactly the length-five intersection. The degree-three values have codimension one there. Hence the functionals on all quadratic generators are multiples of a single functional with perfect pairing on that scheme. A linear generator, if present, has zero functional, since otherwise six values would be needed on the same line. All generators with nonzero functional give the same line by the length bound.

Write their constants as $a_j$, not all zero, and their quadrics as $q_j$. The Koszul relations give $q_j=a_j q$ on the whole line for a single quadratic $q$, because the equalities hold on the five-point scheme. The common linear generator, if present, vanishes identically on the line for the same reason. For two skew lines write the threefold equation, modulo the linear equation, as $\sum q_j f_j$. For a squared ideal write the threefold equation as a sum of linear generators times quartics and multiply it by each linear generator. In both cases the resulting relation has coefficients $f_j$ of degree at most four. The relation on the functional forces $\sum a_j f_j=0$ on the line, since the functional has perfect pairing there on the intersection scheme. In the first case the quintic thus vanishes on the line, and in the second case every linear generator times the quintic vanishes. This again forces containment, a contradiction.

## Double lines

The ribbon $C$ on a line $R$ has a conormal quotient $\mathcal O_R(1)^2\to\mathcal O_R(c-2)$, $c\ge3$. Hence
$$
 I_R^2\subset I_C,\qquad I_C/I_R^2=\mathcal O_R(4-c).
$$
Let $I_V=I_W\cap I_R^2$, and let $l$ be the length removed from the last line bundle. Then
$$
 0\to I_V\to I_W\to\mathcal O_R(4-c-l)\to0,
 \qquad |I_R^2/I_V|=q=n-l .
$$
In the twists used for the square, $H^1(I_R^2(r))=H^2(I_V(r))=0$ by the normal sequence on the graph and the finite quotient. The conormal projection at twist $r$ is onto since $r\ge kw-1$.

On X6 we have $q\le r-2$. In the square ideal consider first the products of each ordinary linear generator with all three graph generators. Their multipliers in degree at least $r-3$ separate $q$ values by the weighted point bound. The residual is the elliptic sheaf in twist $-4$, generated by the square of the graph equation. Indeed the residual equation annihilates this square modulo the preceding products, by the threefold equation, and its image on the integral elliptic component is generically nonzero. Ambient restriction to that component is onto. Since $q<2(r-4)$ this leaves no missed value. The remaining line in twist $r+4-c-l$ has no first cohomology. Thus there is no jump on a sextic ribbon in these ranges.

### A missed line quotient on X5

If $r+4-c-l\le-2$, the inequality $c+n\le2r-2$ gives $q\le r-8$. The square therefore evaluates onto the $q$ marks and $I_V(r)$ is generated. For generation, the evaluation from $I_R^2$ to the finite quotient is onto already in degree $r-1$. The usual regularity sequence, or the three linear generators of $I_R$ and their products with polynomials through degree $q$, gives generation of the kernel sheaf in degree $r$. Indeed for a quotient of length $q$ of a trivial bundle the kernel is $q$-regular, and we apply this to the bundle of quadratic generators. Every map to a line of degree at most $-r-2$ must consequently vanish on $I_V$. All functionals come from $H^1(\mathcal O_R(r+4-c-l))^*$ and the displayed quotient is the unique possible surjection. This includes a miss that is present before marking.

If $r+4-c-l\ge-1$, every nonzero functional restricts nontrivially to the square calculation. When $q<r$, the quadratic generators already separate all $q$ values. Otherwise $c+l\le r-2$. Apply the ordinary point bound at $r-2$ to the quadratic generators with $q\le2r-5$, including the preceding five-point test. They give a unique graph $U$. The functional on the full marking exists on $K$ since $H^1(I_C(r))=0$ for this small $c$. After multiplying by a linear equation of $U$ it vanishes on the contribution of the square. The remaining $l$ values are all supplied in degree $r-1$ by restriction to $\mathcal O_R(r+3-c)$. Here $H^1(I_R^2(r-1))=0$ since $r-1\ge4$. Thus again it factors through $K\otimes\mathcal O_U$.

When $U\ne R$ the disjoint line case uses products of linear forms of $R$, already onto on $U$. When $U=R$ the module $H=I_C|_R$ fits into
$$
 0\to\mathcal O_R(2c-4)\to H\to\mathcal O_R(4-c)\to0 .
$$
Indeed the first term is the square of the conormal quotient of the ribbon, as seen using a local ideal $(x,y^2)$ along the line. The sequence splits by degree. The two entries of the conormal quotient are coprime forms of degree $c-3$. The squares and product generate the left term in twist $r$ on sections. First lift the three quadratic normal coefficients by the symmetric square of the normal sequence, whose kernel has twist $r-6\ge-1$. Then the two syzygies of the squares and product require just $r+2\ge c-4$. The right term lifts since the square ideal has no first cohomology. Finally $\deg J\ge c-n>-2r-4$ excludes two negative summands of degree at most $-r-2$. This proves the unique quotient test on the repeated line.

## Weights, checks and endpoints

The [common-complex identification](CHARGED_PAIRS.md#recovering-a-single-quotient-even-for-ru) and cancellation now apply. The marked degree-two contribution is the ordinary point product with the [finite curve factors](CALCULATION.md#small-curve-ideals-flag-i). For the longer lengths, use [nested partitions for a smooth component](CHARGED_PAIRS.md#signed-calculation-at-a-smooth-graph-through-nineteen-points) and the [two-chart tangent calculation](line_ideals.py) at the doubled edge through fifteen extra boxes. This checks 2,277,404 pairs on that edge. After removing the ordinary point series the normalized doubled contribution is
$$
 1,2,5,8,14,20,30,40,55,70,91,112,140,168,204,240 ,
$$
agreeing with $(1-z)^{-2}(1-z^2)^{-2}$ to this order.

The second term uses independent curve factors for degree three, multiplied by the smooth divisor sign on $U$ and the projective width $M-b$. On X6 through loss three use the [two evaluations of the pencil integral](CALCULATION.md#independent-pencil-integrals). The [verifier](verify.py) reconstructs the degree-two contribution from the primitive terms and finite geometric products. It also divides the degree-three export at the same rank by its signed support multiplicity to recover each $A_3$. The 28 new results and the 20 earlier values at $b=0,1$ pass these comparisons.

At loss $2r-2$ on X5 a pair of degrees two and four survives the signature test. On X6 in rank seven, primitive kernels and the complementary orientation remain possible at eight. At higher ranks on X6 the calculation given here would next need the marked degree-three integral at loss four.
