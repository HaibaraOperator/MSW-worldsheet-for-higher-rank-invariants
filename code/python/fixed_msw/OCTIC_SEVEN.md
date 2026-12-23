# X8 at rank seven, degree zero and grade ten

[Guide](../../../README.md) · [Direct data](../../../data/X8/X8.csv) · [Coverage](COVERAGE.md) · [Calculation](octic_seven.py) · [Checks](verify.py)

This is the point where [two pencils](OCTIC_PENCILS.md) first occur at the same grade as [two graph lines with one mark](NEUTRAL.md). The earlier marked argument used generation by all quadratic normal terms. Here the square of a weight-four equation costs eight and the support has weight seven. We give a separate calculation of the four branch contacts. The sign arguments are research results for independent review under the [same geometric and deformation assumptions](CALCULATION.md).

Set $r=7$, $n=10$, $V=140$, $e=-296$, $N=29504$, $M=V-2(r+1)=124$ and $T=V-4(r-1)=116$. The point Euler number is $p_{10}=601354247692705028$. The charge has $\chi=130$, $q_1=49$ and power $-377/12$, with no multicover. We obtain
$$
 \boxed{\displaystyle
 \overline\Omega=\Omega=-(V-n)p_{10}-(M-1)(e+4)N^2-36T
 =-78176020935675907160 .}
$$
The Python routine sums the individual types below. The verifier uses this shorter expression, recovering $N$ from the primitive series and $p_{10}$ by inversion. It checks the coefficient of the deformation parameter in the skew determinant symbolically. It also tests the two interpolation ranks in 36 examples, including the drop by one when the residual point is a branch contact. These checks do not prove the local sign assertions.

## Which sheaves occur

The [fixed-polynomial map test](CALCULATION.md#fixed-charge-map-test) and the two lifting arguments in the [low-rank reduction](CALCULATION.md#low-rank-reduction-for-the-first-pair) apply with the following details. Work on the Cohen–Macaulay (CM) hull $F$. We seek a map from the unit or an ideal of degree at most two. Any nonzero such map has full surface rank because $a(7-a)>2$ at every proper positive rank $a$. Then the CM intersection with the surface unit has degree $x\le2$ and the pole curve has the same degree. The minimum losses are $7x-2P(x)=0,9,10$ for $x=0,1,2$.

Here is how the non-full signatures from `costs` reduce to this test.

* Proper images are excluded by the same slope estimate. A twisted signature has degrees $(14,0)$ and gives a complementary curve of genus minus one at least $46$. With no equation through degree four the bound is 36. For a minimal equation of degree two to four the semistable bounds are at most 42. The only residual options attaining 46 or more are a minimal quadric with residual degree one or two. Their bounds are 47 and 46. In each case a linear equation times the residual ideal vanishes on the curve. Composing with the map gives the desired ideal arrow. These comparisons use the [minimal equation bound](CALCULATION.md#genus-and-hyperplane-containment) and are checked in `signatures`.
* The primitive kernels have degrees $-12+x$ on a hyperplane $S$, with the other degrees $(x,0)$ and minimum losses as above. At $x=0$ the [surface extension test](CALCULATION.md#lifting-through-the-primitive-kernel) has energy at most $-15/2$. The positive split costs at degrees one through five are $9,10,17,16,21$. Hence either the unit lifts or a degree-one or degree-two ideal lifts, extending across finite sets by depth. At $x=2$ the dual kernel twisted by one is $\mathcal O_S(6)$. The ideal is a pencil with no mark, and the two linear generators give the required first cohomology vanishing.
* At $x=1$ write the graph as $L$. The dual kernel twisted by one is $I_{R/S}(7)$ for a graph $R$ by the primitive classification, with no new CM class at cost one. The source is $I_L$ or the kernel $I'$ of a one-point quotient of it. In twist seven $I_R\otimes I_L$ has no higher cohomology by the [tensor calculation](CALCULATION.md#the-family-with-two-curve-ideals). For a mark it suffices that global tensors give the full fibre of $I_R(7)$ after applying the prescribed quotient to $I_L$. Indeed tensor the quotient sequence, discard a finite kernel, then pass to $I_{R/S}(7)$ using $H^2(I'(6))=0$.

For different projected lines the ordinary forms of one ideal generate the unit near the other and all necessary products have weight at most seven. When the two graphs are conjugate over one projected line, their tensor is their product. This follows by the local transverse equations, including at each of the four contacts. On either graph away from contacts the two ordinary generators span the conormal. Multiply by coefficients vanishing at the four contacts and nonzero at the desired point. At a contact choose coordinates $L=(x,y)$ and $\bar L=(t,y)$ with ordinary local equations $xt,y$ of the pencil, as described below. The product has four generators $xt,xy,ty,y^2$. Products of weight at most seven supply the last three classes. For the first, take an ordinary linear combination of the two global pencil generators with coefficient forms of degree six. Choose its conormal along the projected line to agree at this contact with the differential of the branch polynomial minus the square of the graph polynomial, and to vanish at the other three. This interpolates, belongs to the product and supplies the missing class. Thus the whole tensor fibre is generated.

When $R=L$ the same lift works if the point quotient is nonzero on some ordinary pencil generator. Otherwise it kills $I_U$ for the pencil $U$ of the projected line. In this case lift $I_U\subset I'$ directly. Indeed $H^1(I_R\otimes I_U(7))=0$ by the two linear generators and $H^2(I_R(5))=0$. Pass to $S$ as before. This completes the map reduction without a global generation assumption on the repeated tensor at the contacts.

The three resulting types are ordinary length-ten ideals, graph pairs with one remaining unit, and pencil pairs at their minimum. A line has no genus loss. The graph types are exactly the marked pairs and the extra CM pairs in [the graph calculation](NEUTRAL.md#cases-at-this-polynomial). The pencils are the complete intersections of two linear equations. They are stable and smooth with the same recovery of the arrows as in [ranks five and six](OCTIC_PENCILS.md#pencil-and-graph-counts). Recovery on a CM pair uses the two sections in twist one and their unique linear relation. In the extra CM case the condition on the unit still forces its linear sections to vanish on the graph, and the pole term still has no sections after twisting. The degree of the intersection with the unit distinguishes these cases even when a pencil contains a graph. Non-CM cases also recover their hulls.

## Two local observations

All contributions below are given in units of $\epsilon=(-1)^{V-1}=-1$. We use the analytic cyclic charts, the circle calculation of Milnor Euler number, and proper direct image under blowup as in [the neutral calculation](NEUTRAL.md#two-missed-values). Whenever a factor is split into transverse pairs by the Morse lemma with parameters, a circle with opposite weights on the members of each pair reduces the Milnor Euler calculation to the residual variables. The transverse pairs have even total dimension.

### The base of the double supports

On the projected line write the two graphs as $z=\pm F_4$ and the branch equation as $z^2=B_8$. Use the ordinary equations $u,v$ of the line and put $f=z-F_4$. The support space
$$
 W=H^0(I_L^2(7)),\qquad \dim W=h=M-n=114
$$
is generated by products from $u,v,f$ omitting $f^2$. The ambient conormal relation is twisted by $-1$, so there are no additional double supports. The full conormal in twist seven is reached because the relation also has zero first cohomology. On the blowup along $L$ the double supports, divided by the square of the exceptional equation, have base precisely the strict transform of $\bar L$, with its reduced structure.

Indeed away from $L$ the base ideal near $\bar L$ is generated by $u,v$ since $f$ is a unit. At a contact the zero of $F_4$ on the line is simple. In a local chart put $x=z-F_4$, $t=z+F_4$ and take $y$ to be an independent ordinary normal coordinate. The other ordinary normal can be taken to be $B_8-F_4^2=xt$ since the branch is smooth. Thus $L=(x,y)$, $\bar L=(t,y)$. Write
$$
 P=x^2 t A+xy B+y^2 C,\qquad
 Q=P(x,t,x b)/x^2=tA+bB+b^2 C .
$$
The coefficients on the right are evaluated at the displaced point. At the contact the three values $A,B,C$ vary independently by the two products with $f$ and the ordinary square. The strict transform is $t=b=0$, including exactly the vertical direction over the contact. At every other direction the divided evaluation has no base point. On the strict transform the two first normal derivatives of the divided system vary freely. We use $Q$ also for this divided evaluation on a chart off $L$.

### Splitting a product

We describe a local argument used twice below. Suppose the remaining function at zero values of some exceptional parameters equals $aQ$ with $a$ a coordinate and $Q$ a sum of two independent pairs. Suppose there is a persisting family of zeros with vanishing differential, projecting as the codimension-two intersection $(a',Q')=0$ and reducing to $(a,Q)=0$. The family may be singular where the gradient of $Q$ vanishes. Then the full function belongs to $(a',Q')^2$. In fact the coefficients of the linear part vanish along the smooth dense part of the reduced complete intersection, so vanish on the whole intersection. The quadratic expression in the two generators has nonzero discriminant by reduction. Factoring it analytically gives two generators with product the function, the first still a coordinate. On the zero parameter slice the factors agree with $a,Q$ up to units, by unique factorization.

For the second factor split the two pairs, retaining the first factor and the exceptional parameters as coordinates. In the applications this leaves 123 variables. The pencil family has dimension 123. If its critical points approach the specified germ off the exceptional divisors and off the first factor, the residual function and its derivatives vanish there. The paired variables have been set to zero by the critical equations. Equality of dimensions forces the residual function to vanish identically. This argument uses the actual closure of the pencil family, checked in the next sections.

## Graph pairs with one mark

Different projected lines use the [disjoint calculation](NEUTRAL.md#two-different-graphs). For conjugate graphs the four local products are available by interpolation as proved above. The [contact and extra CM argument](CALCULATION.md#weights-on-the-contact-and-its-extra-family) applies unchanged. In particular the restriction has its four simple torsion values and a free part of degree $7-4$, with no higher cohomology. Both types give $(e+4)(M-1)$ per ordered pair.

### A mark on the repeated graph

Use the [three local generators and relations](NEUTRAL.md#one-mark-on-the-repeated-graph). The point off $L$ has the usual count $h-1$ except on $\bar L\setminus L$, where it gains one. For a noncanonical row over $L$ at a direction $[1:b]$, the divided equation is $Q=0$ and the other relation tests the splitting value independently. The usual two conditions drop to one only at the vertical direction over each contact. On the deleted determinant-zero tensors only the splitting value is ever tested in these directions. The canonical row still occurs over every support.

The regular sign for the noncanonical marks needs a check on the strict transform. In the chart of a nonzero first component the first relation gives $y=xb$. The second solves for the splitting value using the value of the third generator in the row. Substitution into the last relation gives exactly $Q=0$. Along the strict transform its singularities require both first normal derivatives of the divided support to vanish. The equation is then a sum of two transverse pairs. This description also applies off $L$ by the ordinary incidence. In the cyclic potential the reverse variable multiplies this equation up to higher terms. After splitting the two pairs, $M+3-4=123$ variables remain.

Here is the smoothing to pencils. It suffices first to take a point $q\in\bar L\setminus L$ and a support double along $L$ with both ordinary normal derivatives zero at $q$. Put $\ell=0$ at its projection and replace the third equation by $g=\ell f$ of weight five. Every such support is a quadratic product of $u,v,g$ in weight seven. Indeed the two coefficients of $uf,vf$ in weight three on the projected line vanish at the projection of $q$, hence are multiples of $\ell$. Terms lost upon lifting these coefficients are ordinary double products with ambient coefficients. Every splitting on $L$ is reached too. The skew product of $u,v$ supplies multiples of $F_4$ in degree nine. Modulo these multiples there are four values at the contacts. The other skew products supply the ordinary normal derivatives of the branch restriction times $\ell$ and quadratic coefficients. The moving-graph derivative is onto in degree eight by rigidity. Its ordinary normal part with linear coefficients already gives the four values modulo $F_4$. Multiplication by $\ell$ and a linear form nonzero on the four contacts preserves surjectivity there.

Use the [weighted skew deformation](OCTIC_PENCILS.md#repetition-of-a-graph) with entries $(u,v,g)$ and $C_{33}=0$. Its zero scheme of entries is the disjoint union of $L$ and $q$. Near $L$ take the lattice generated by the scaled target and the kernel of the row. It gives the repeated tensor with its splitting. Near $q$ the three entries are regular, so the entire row kernel already comes from the Koszul columns and lies in the scaled target modulo the deformed relations. There the limit is the ordinary point ideal by the extra-column calculation. These descriptions glue by the lattice construction. Nonzero parameters give pencil pairs. This puts the indicated marked kernel in the closure of the smooth 123-dimensional pencil family. The singular locus over the strict transform is irreducible locally over the base since the two derivative conditions are independent. Thus the same closure includes the vertical directions. A pencil pair is CM, so these deformations are off the marked incidence. The residual function vanishes by dimension, giving the regular sign.

### The canonical row

Use the extra family of [inverse images on the graph](NEUTRAL.md#the-repeated-graph). It has entries $(\lambda,-s)$ of degrees ten and one. At $s\ne0$ write $p$ for its root. The parameter $\lambda(p)$ is transverse to the canonical marked incidence by the argument using maps to $D_L$ in [the canonical calculation](NEUTRAL.md#one-mark-on-the-repeated-graph). That argument needs the conormal map but does not require a full quadratic normal fibre. Thus after translating the critical graph the potential is $s_0 g$ with $g$ in the square of the two remaining row coordinates. Here $s_0$ is the reverse variable and vanishes on the incidence.

Blow up the two row coordinates, writing them as $\sigma(1,b)$ in the chart of the vertical direction. The potential is $s_0\sigma^2 G$. At $s_0=0$ the residual $G$ is the divided equation $Q$ at the displaced point. This can be seen by setting the third row entry to one, eliminating $x,y$ by the two relations for that entry and using the first relation. At $\sigma=0$ the quadratic form is the normal form of $P$ at $p$. The exceptional case on $s_0=\sigma=0$ has
$$
 t=b=A=B=0.
$$
Elsewhere $G$ is a unit or a coordinate there. At the exceptional case split the two pairs $t A+b(B+bC)$, leaving 123 parameters. Noncanonical singular marked rows approach every such point upstairs. For small $\sigma\ne0$ set $b=t=0$, solve the row equation for the displacement $x$, and impose the two normal derivative conditions by varying $A,B$. The splitting value can first be taken nonzero so that the marked point is off $L$. The preceding pencil deformation then approaches with both exceptional coordinates nonzero. It follows that the residual term is zero. The nonzero Milnor fibre of $s_0\sigma^2$ times the split pairs has Euler number zero by the opposite circle weights on each pair. In the unit and coordinate cases use the two exceptional factors. Proper direct image gives the regular sign for the canonical row too.

The marked repeated integral, excluding the extra CM pairs considered below, is consequently
$$
 (e-2)(h-1)+(2-4)
 +2\big[(M+2(M-2))-(n+2(n-1))\big]+4
 =(e+4)(h-1)+4 .
$$
The correction to the answer with a generated quadratic normal fibre is $(2-4)+4=2$.

### Extra CM pairs and the singular normal directions

The signed integral of the extra CM pairs is zero. We give the verification because the missing square affects exactly four fibres of the rank calculation. Use the [second cyclic chart of the repeated graph](NEUTRAL.md#weight-of-the-extra-cm-pairs-on-the-repeated-graph), with forward vector $(P,\lambda)$ and two reverse variables $Y$. Its quadratic part in $Y$ is
$$
 \lambda(p)\,Y^t K_p(P)Y .
$$
In fact the conormal is still onto in twist seven. The same tangent argument at $\lambda(p)=0$ gives divisibility by this value, and the determinant-zero complex at $P=0$ still has the $M+3$ tangent directions counted there. Thus the remaining linear matrix is independent of $\lambda$. At the canonical row, comparison of the cubic initial terms by the number of independent quadratic equations in the critical ideal gives
$$
 \operatorname{rank} K_p(P)=\operatorname{rank}P_2(p)
$$
for every $P$, where $P_2$ is the normal binary form. This comparison does not require all binary forms to be present.

In a holomorphic frame along $L$ near the contact the three coefficients of $P_2$ are $(t A,B,C)$, with $t$ a coordinate on $L$. The entries of $K$ are obtained by an invertible analytic linear change on these three coefficients, preserving the determinant up to a unit. Indeed off the contact the kernels agree and the determinant conics agree. At the contact the coefficient of $A$ in $K$ vanishes by the kernel equality and is divisible by $t$. Directions annihilated by all three independent linear functions $A,B,C$ disappear identically. The resulting three-by-three matrix is analytic, and the proportionality of the determinant quadratics extends with nonzero scalar since the form with $B=1,A=C=0$ remains invertible. Thus the matrix stays invertible by nondegeneracy of the determinant quadratic. Equivalently the two families of binary forms agree locally up to congruence and a unit. For this last statement the linear change acts on the smooth conic of rank-one forms, hence lifts locally to a linear change of the two variables by the degree-two parametrization of the conic.

For $\lambda(p)\ne0$ blow up the reverse vector $Y$. The potential is $\sigma^2 G$, with the indicated binary form on the exceptional divisor in the chosen direction. At a singular zero of this restriction we again have $t=b=A=B=0$ in the above frames. Its two pairs leave 123 variables. To justify removal of the residual function we record the closure property needed here and in the two-miss calculation.

**Closure property.** At a fixed contact and $A=B=0$, every extra CM pair with $P\ne0$ is in the closure of the pencil pairs. At $C\ne0$ the limiting reverse direction after blowup is the unique radical direction. At $C=0$ the direction obtained by continuation of that radical is also reached.

To prove it, start in the canonical-row calculation just made, with $C\ne0$. After splitting the two pairs, the smooth 123-dimensional critical family off $s_0\sigma=0$ is in the closure of the pencils. Indeed pencil deformations reach this germ and have that full dimension, so their closure contains the smooth germ where the four split coordinates vanish. This assertion follows equally by pulling back the closed algebraic pencil closure to the analytic chart and using equality of dimensions on the irreducible family. Now take $\sigma=0$ and small $s_0\ne0$ on that family. The two row coordinates vanish after translation, so this is on the extra CM family. Its Hessian in the two transverse directions has rank one and the derivative of the quadratic form on its radical is zero along the family of CM pairs. These conditions are intrinsic. The first follows by retaining $C\ne0$ and the critical direction of the exceptional form. The second follows by differentiating that form in the base coordinates. In the $K$ chart these conditions require a contact and $A=B=0$, since at all other rank-one points the value on the radical varies.

At this boundary there are $123-1=122$ free parameters. The projection loses no dimension because the radical direction is unique. The extra CM space has dimension $M+1=125$ with $p$ free, the two independent linear equations $A=B=0$ and the fixed contact giving codimension three. For each contact this locus with $C\ne0$ is irreducible by the linear description in $P,\lambda$. The full dimension just obtained proves the closure assertion everywhere by algebraic closure. For precision on invariance, the tangent excess over 125 on the extra CM family is the corank of its two-by-two normal Hessian. The restriction of the Fitting ideal of index 125 of the cotangent sheaf of the critical locus is generated by that determinant, since all Hessian columns along the family vanish and split nondegenerate pairs give unit blocks. At rank one, zero derivative of this determinant is exactly zero first variation on the radical. At a fixed such pair, points of the pencil family must be off the extra CM family. Their limiting normal direction satisfies the linearized critical equations and is the radical. Taking $C$ to zero gives the last assertion. In particular the same argument works for either chart without any choice of a global potential.

This supplies the critical family for the two-pair splitting of $\sigma^2G$ at every exceptional direction. Its residual term vanishes by dimension. At a zero of the exceptional form the pulled-back Milnor Euler number is zero by the circle on the pairs or by the additional coordinate factor at a smooth zero. At a nonzero value it is two from $\sigma^2$. Thus the weight depends only on the rank of the binary form. Normalize $\lambda(p)=1$. For fixed $p,\lambda$ each rank stratum of the punctured support vector space has Euler number zero by scalar multiplication on $P$. This proves the claimed vanishing.

## The point incidence

Consider a functional on the length-ten algebra annihilating weight-seven values. Divide by its multiplication annihilator. The resulting perfect quotient has length nine or ten, since shorter lengths separate by the monomial bound. We describe the possibilities, including the schemes for which the original functional is perfect.

Write $a$ for the dimension of the ordinary subalgebra, $m$ for the length of the perfect quotient, $h_i$ for the dimension of values through weight $i$, and $h=h_1$ in this paragraph only. Ordinary growth and the cyclic module generated by $z$ modulo the ordinary algebra give
$$
 h_i\ge\min(a,h+i-1)+\min(m-a,\max(i-3,0)),\qquad i\ge1 .
$$
Using $h_i+h_{7-i}\le m$, `missed` gives exactly the following numerical possibilities before imposing the sheet polynomial,
$$
 (m,a,h)=(9,9,2),\ (10,5,2),\ (10,9,2),\ (10,10,2).
$$
Thus the scheme lies on a pencil. In length nine the bound $h_4\le5$ gives a weight-four graph. The graph lies on $X$ since nine exceeds the degree eight of the restriction. In length ten $h_5\le7$, giving a weight-five equation $g$ on the pencil. Such an equation has the form $\ell z+c_5$ with $\ell$ linear and $c_5$ of degree five.

If $g$ contains no component of the pencil, the resulting scheme is the complete intersection of weights $1,1,5$. Its evaluation has one miss and a perfect pairing by the Koszul resolution. The ranks are $h_1=2,h_6=8,h_2=3,h_5=7$. These ranks force the two linear equations and $g$ on the rank-drop scheme over Artin rings by the [paired-ranks argument](QUARTIC.md#the-jump-scheme). Conversely, if $g$ contains a component, this component is a graph $L$ and $g=\ell f$. Indeed the pencil is the double cover of a line, reducible precisely at a projected graph line, with the two conjugate graphs distinct. In this case the scheme cut on the pencil consists of $L$ with one residual point on $\bar L$. At a contact the residual quotient is the length-one ideal of $L$ on this scheme, as is seen from $(y,xt,\ell x)$ using the ordinary coordinate on the line for $\ell$. A length-ten subscheme therefore contains at least nine points on $L$.

The strata and their excess over independent evaluation, before signing, are as follows.

| Locus | Number of misses | Euler number |
|---|---:|---:|
| Regular intersection of two linear equations with $g$ | 1 | $6\cdot8-2N$ |
| $J_1$, a length-nine divisor on one $L$ and a further quotient off the length-ten divisor locus | 1 | $N[10(e-2)+4\cdot9]$ |
| $J_2$, a length-ten divisor on one $L$ | 2 | $11N$ |

For the first row remove a projective line of equations $\ell f$ per graph. In the second and third rows the graph is unique, since different ones have common length at most four. The rank in the second row is nine. The eight values on the length-nine divisor come from ordinary forms, and a generator of the ideal of $L$ detects the extra quotient if the scheme is not on $L$. On the line there are exactly eight values. The Euler counts and smoothness of the point scheme on $J_1,J_2$ are as in [the graph calculation](NEUTRAL.md#where-point-evaluation-jumps). The first row is locally a complete intersection of points.

### The regular intersection

The parameter space in the first row is smooth of dimension eleven. There are $30-11=19$ transverse pairs. At a general flag the singular supports form the kernel of dimension
$$
 140-10+1-19=112 .
$$
They are exactly the quadratic products of the three entries in twist seven. Ordinary septics double along the projected line supply $120-8-14=98$, and the sheet times ordinary cubics double along the line supplies $20-4-6=10$. Products with $g$ add the four coefficients of two linear forms on the line. These are independent modulo the previous ones for a general $g$. Such products have zero first derivative on the scheme. The [extra-column deformation](OCTIC_PENCILS.md#sign-of-the-point-excess) now goes to the pencil family of dimension $T+7=123$, one more than the singular base dimension. The residual function vanishes by dimension throughout this irreducible locus, giving sign $\epsilon$.

### A single missed value on a graph

The previous [one-miss calculation](NEUTRAL.md#one-missed-value) works except when the extra point, viewed on the blowup along $L$, lies on the strict transform of $\bar L$. We give the change there.

Write $D_9$ for the length-nine divisor polynomial. On the chart of a nonzero first normal direction, the extra quotient of $(x,y,D_9)$ has row $(1,b,w)$ at the point $q$. In the coordinates above it satisfies $y=xb$ and $D_9(t)=xw$, using the coordinate $t$ on $L$ and an extension to the chart. The equation solves for one coefficient of the divisor. This describes a smooth twelve-dimensional locus. Intrinsically $D_9$ is the intersection with $L$, with the extra quotient recovered from its ideal. On this open locus the intersection has constant length nine. The equations also show the immersion on tangent spaces, since a constant subscheme fixes its intersection and the quotient.

After eliminating the nine independent evaluations the normal linear coefficients of the last equation have rank 18 except on the strict transform, where they have rank 17. To verify this off $L$, the two conormal entries on the nine points supply eighteen independent values before imposing passage through $q$. The system double along $L$ absorbs that condition except at its base. At a collision the [local syzygy calculation](NEUTRAL.md#one-missed-value) supplies seventeen values and tests the last one by the specified quadratic normal coefficient. Its only base direction is vertical over a contact. In both descriptions, where the rank is seventeen the supports annihilating these directions are exactly $W$.

Split those seventeen pairs. At zero reverse parameter one remaining normal parameter $a$ cuts out $J_1$ after those eliminations. The remaining equation is divisible by $a$, since the whole support space solves it on $J_1$. Its quotient at $a=0$ is the divided evaluation $Q$, up to a unit and a choice of frame for the surviving supports. Here are details of this identification. Before projectivizing, the support kernel after the seventeen pivots has dimension 114. On the exceptional locus it is $W$, so projection to $W$ along a fixed complement is an isomorphism nearby. Off the base the kernel of the last normal coefficient consists precisely of double supports passing through the further point, with the divided value at a collision. Hence in this frame the two linear functionals on $W$ are proportional. Both vanish as rows just on the strict transform, of codimension two. The proportionality and its inverse extend as units on the smooth parameter space.

In the quotient by $a$ the two normal coefficients at the strict transform give the two independent pairs $t A+b(B+b C)$. There is no residual term in this quotient after splitting them with $a$ as parameter. Indeed the regular length-ten intersections approach the whole exceptional locus of the point schemes. For a general such configuration with the further point away from contacts, set $g=\ell(z-F_4)+c_5$ and start at $c_5=0$. The norm along the projected line is
$$
 (\ell F_4-c_5)^2-\ell^2 B_8.
$$
Its first variation after removing the factor $\ell$ spans all degree-nine forms. The moving-graph derivative gives $\ell$ times all forms of degree eight by allowing $c_5$ divisible by $\ell$, and the value of $c_5$ at the root of $\ell$ gives the remaining value because $F_4$ is nonzero there. Simple general roots give exactly the nine desired points on $L$ and the one point on $\bar L$. The collisions follow by closure in the smooth quotient chart. The locus of regular intersections has dimension eleven. After the seventeen eliminations the point space has dimension thirteen, so the two independent base equations of the divided row cut its full closure locally. Every other row entry vanishes on that smooth locus and belongs to the same ideal. This proves the form $a Q$ in the remaining variables, after changing support coordinates. Equivalently the full row of coefficients of the original evaluation generates the ideal of seventeen coordinates together with $a$ times the two base equations. The elimination is linear in the support variables.

We must preserve this product in the cyclic chart, where a reverse variable $\rho$ multiplies the last equation. For a support double along $L$ and a chosen splitting use the two-ideal generators $x,y,w_0$ as in [the repeated graph presentation](NEUTRAL.md#one-mark-on-the-repeated-graph). Replace $w_0$ by
$$
 w'=D_9-s w_0.
$$
This is the inverse-image family with degree-nine entry and scalar $s$. It is the length-nine ideal on the surface at $s=0$ and an ordinary CM graph pair at $s\ne0$. Mark it with the row $(1,b,w)$. In local notation $xw_0=c x+d y$, $yw_0=a_0 x+b_0 y$ the equations are
$$
 y=xb,\qquad D_9(t)=xw+s(c+db),\qquad Q=0 .
$$
Indeed the third original relation after substitution is $sQ=0$ up to a unit and sign, and the family extending the nonzero $s$ slice uses $Q=0$. The equation for $D_9$ still solves for one coefficient. Off $L$ this is simply a mark on the support. These are flat families by taking the inverse image in $D_L$ and then the kernel of a surjective point quotient.

At $s=0$ this family parametrizes the entire $(a,Q)=0$ locus, including the singular points of $Q$. The inverse coordinates recover $D_9$, the extra quotient and the double support. The $s$ direction projects nontrivially to the reverse coordinate. At fixed support its derivative in $D_L/\mathcal O_P$ is nonzero generically along $L$ by the term $-s w_0$. Any competing infinitesimal lift to the surface unit would give a difference map from the length-ten ideal to $D_L$ with nonzero projection there. Such maps extend by depth to the surface unit and have image in the unit since $H^0(\mathcal O_L(1-n))=0$. This proves transversality.

Consequently the family after splitting the seventeen pairs is a persisting complete intersection as in [the product argument](#splitting-a-product). More explicitly its parameters other than $s$ at $s=0$ give the hypersurface $Q=0$ in the remaining base. Extend the coordinate functions of that map off the hypersurface. The tangent map on the base at a singular point is invertible since $dQ=0$ there, and $s$ supplies the independent reverse coordinate. The inverse function theorem thus writes the image as a graph in $a$ over a deformation of $Q=0$. On the family the divided function and its derivatives vanish by criticality first for nonzero reverse parameter and then by continuity. This gives the product factorization. At a smooth zero of $Q$ it is enough to split the single pair $a,Q$ and use the dimension 125 of the marked family.

At the singular zeros, points with $s\ne0$ and the two first normal derivatives vanishing on the strict transform are exactly the singular noncanonical marks treated earlier. They approach every direction in question by the two independent support parameters. Their pencil smoothings leave the marked family. In the product description a critical point off $\rho=0$ on the first factor must be on both factors, hence belongs to the marked family. Thus the pencil smoothings also leave the first factor. After the seventeen pairs the dimension is $161-34=127$, and after the two further pairs it is 123. The product argument applies. This gives Milnor Euler number zero by the circle on the two pairs. When $Q$ is a unit the product with the reverse coordinate is already an ordinary pair. Hence $J_1$ has sign $\epsilon$ throughout.

### Two missed values on a graph

We supply the changes to the [two-direction computation](NEUTRAL.md#two-missed-values). Write $D$ for the length-ten divisor polynomial. The conormal is onto in twist seven, so the only singular supports are double along $L$. Blow up the two reverse directions and denote the scale by $\rho$ and the projective direction by $p$. In the factor multiplying $\rho$ there are eighteen pairs and two remaining displacements $\delta$. Their directions are represented in the normal bundle by
$$
 u_p(t)=\frac{D(t)-D(p)}{t-p}.
$$
The pairing with the nine conormal values and the identity for the quadratic term are checked by `neutral_normal_checks` in [verify.py](verify.py), including all multiplicities. As before the critical graph of the inverse-image family with entries $(\lambda,-s)$ removes constant and linear terms in the displacements. The reverse coordinates identify projectively with the entries of $s$ in this parametrization. To check the point label, first take a simple divisor. When $s$ vanishes at a root of $\lambda$, the family has a canonical mark there. Its reverse derivative is the functional killing that extra point, from the one-miss family with that point retained. Equivalently one can move the point off the line first, where the missing functional is unique, and specialize the derivative using the marked equations above in the chart with third row entry one. Here the derivative is nonzero by the difference-map test. This determines the projective identification on the ten roots, hence on the line. The identity extends by continuity to multiple roots.

Blow up $\delta=0$ and write $\delta=\sigma v$ in a projective direction. The residual potential is $\rho\sigma^2 G$, with
$$
 G|_{\rho=\sigma=0}=-D(p)P_2(p)(v,v).
$$
There are 127 remaining variables. Only the case where $p$ is a contact, $v$ is the vertical direction and $A=B=0$ needs a new argument. At all other points the normal evaluation is either nonzero or has a free first derivative. The [ordinary second blowup](NEUTRAL.md#the-second-blowup) applies there. In the double zero with free derivative the smooth intersection is reached by moving the mark and the support as in that argument. When the free derivative is in $t$ or $b$ one may vary the location or direction of the mark as well, retaining $D(p)=0$ by varying the constant of $D$. Equivalently, on the point-direction space the base has codimension two and the incidence hyperplane over its complement is dense in the single divided equation.

First suppose $D(p)\ne0$. The second factor has two transverse pairs at the exceptional case. For $C\ne0$ the unique radical direction persists along the extra CM family with $s$ vanishing at $p$, $s\ne0$, $\lambda(p)\ne0$ and the chosen double support. In the chart of the first blowup the unsplit displacements are normal coordinates to that family for nonzero $\rho$. Their limiting quadratic form is $-D(p)P_2(p)$. Thus this unique line tends to the indicated vertical direction. By the [closure property](#extra-cm-pairs-and-the-singular-normal-directions) the pencil family reaches each such direction off the displacement centre. Taking $\rho$ to zero proves the required closure upstairs. Varying $C$ proves it also when the normal form is zero. The 123-dimensional pencil family after the two pairs forces the residual term to vanish. This gives zero Milnor Euler number.

Finally suppose $D(p)=0$. We give the critical family for the product with the first factor $D(p)$. Use the same $w'=D_9-s w_0$ as in the single-miss calculation, this time with the marked row $(\sigma',\sigma' b,1)$. The strict equations of the marked family are
$$
 y=xb,\qquad x=\sigma'\big(D_9(t)-s(c+db)\big),\qquad Q=0.
$$
The second equation solves for $x$ near the origin. At $\sigma'=0$ the family is on the inverse-image graph with entries $(s_p D_9,-s_p s)$, where $s_p$ is linear with root at the projected mark. This follows by taking the kernel of the canonical value of $w'$ at $p$.

These parameters lift to the two blowups. At $s=0$ the family consists of point ideals, hence the two reverse coordinates vanish. At $\sigma'=0$ varying $s$ has nonzero reverse derivative in the $s_p$ direction by the inverse-image test. Thus $s$ is a local equation of the first exceptional divisor on this family up to a unit. After the first splitting, both displacements vanish for $\sigma'=0$ and their derivative in $\sigma'$ at $s=0$ is $D_9(1,b)$ modulo $D$. Indeed the moving quotient has normal values $\sigma' D_9$ and $\sigma' bD_9$ to first order on the divisor. This works also at a multiple root since $D=(t-p)D_9$ and $D_9$ has degree nine. In the unsplit directions this is exactly $u_p(1,b)$. Therefore $\sigma'$ cuts out the second exceptional divisor up to a unit, with projective variable $b$.

At the two exceptional divisors the parameters $(D_9,p)$ describe $D(p)=0$ with inverse given by monic division. Together with $b$ and the support these give the whole intersection of $D(p)=0$ and $P_2(p)(v,v)=0$. As above the two transverse parameter derivatives and the inverse function theorem show that the lifted critical family persists as a complete intersection, including at the singular zeros of the normal evaluation. This gives the two factors for $G$ by the product argument. Off the two exceptional divisors the singular noncanonical marks with both normal derivatives zero still approach the specified point. One may first take $D_9(p)\ne0$ and then use density. Their pencil smoothings leave the first factor by the marked-family description. The two pairs in the second factor again leave exactly 123 variables. This completes the splitting and gives zero Milnor Euler number by the circle calculation. Proper direct image for both blowups and the even number of split variables give sign $\epsilon$ throughout $J_2$.

## Sum

The pencil pairs give $36T-6\cdot8$ before the common sign. The regular point jump gives $6\cdot8-2N$. Per graph the other two jumps give $n(e+4)-2$ together, counting both missed values in $J_2$. The repeated graph with one mark gives $(e+4)(h-1)+4$ and the extra CM integral is zero. Hence
$$
 -2+\big[n(e+4)-2\big]+\big[(e+4)(h-1)+4\big]=(e+4)(M-1).
$$
This is the same restored count as for each of the $N(N-1)$ ordered different graph pairs. Multiplying by the common sign and restoring the ordinary point term gives the boxed formula. The next grade needs further modifications on both types of pairs.
