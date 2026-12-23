# Complementary graph matrices with three and four points

[Main calculation](CALCULATION.md) · [Coverage](COVERAGE.md) · [Checks](graph_matrices.py) · [Matrix counts](complement.py)

The following eight rows extend [the first complementary graph calculation](CALCULATION.md#first-complementary-graph-matrices-flag-g) at the same stability condition. Put $r=a+b$, $d=kb-1$, $D=kr-d=ka+1$. The loss is $i=a-1$. The table gives the dimension of the additional matrix family and its net correction to the ordinary incidence, including the missing evaluation. All eight multicover terms are zero. The geometric arguments are subject to the same independent review as the earlier rows.

| Model | $r$ | $d$ | $j$ | $a,b$ | Dimension | Correction | $\Omega=\overline\Omega$ |
|---|---:|---:|---:|---|---:|---:|---:|
| X5 | 7 | 14 | 29 | 4,3 | 254 | 66,700,000 | 6,992,070,420,198,375 |
| X5 | 8 | 19 | 39 | 4,4 | 378 | 167,152,500 | 21,518,393,195,220,375 |
| X5 | 9 | 19 | 49 | 5,4 | 542 | 254,078,125 | 197,390,277,933,025,125 |
| X5 | 10 | 24 | 61 | 5,5 | 746 | 535,612,500 | 703,172,485,842,483,750 |
| X6 | 8 | 11 | 25 | 4,4 | 232 | 139,073,760 | 1,066,471,305,331,824 |
| X6 | 10 | 14 | 39 | 5,5 | 454 | 437,088,960 | 235,859,641,534,679,184 |
| X8 | 5 | 1 | 6 | 4,1 | 49 | −8,143,104 | 6,047,523,628,032 |
| X8 | 9 | 9 | 22 | 4,5 | 231 | −380,601,600 | −7,476,026,069,800,960 |

## Existence of a section

On X8 at rank five the [plane projection test](CALCULATION.md#filtered-projection-for-small-ranks) gives one profile at this ceiling with neither untwisted section, with zero slack. The dual begins with $(2,-2)$ and has at least two sections after one twist. Thus a section in one of the required orientations is forced. In the other seven rows `both_orientations` applies the fixed-charge tests. The strict equal-slope test is included at $(k,r,d)=(2,9,9)$.

For $a=4$ the complementary curves and the only evaluation failure on the primitive support were [classified at loss three](CALCULATION.md#a-divisor-of-two-or-three-points-on-the-graph-flag-j). For $a=5$ the same primitive extension test has $A=4k+1$ in the notation of [that classification](CALCULATION.md#locating-the-only-missed-evaluation). The semistable ceiling is too low and the positive split forces smaller quotient degree one at equality. Thus the only failure is the canonical length-four divisor on a graph. A CM primitive module alone cannot have this failure.

At $a=5$ the necessary value of $p_a(C)-1$ for an off-hyperplane curve is $P(5k)$. Here are bounds from [the genus test](CALCULATION.md#genus-and-hyperplane-containment), using only the one-point bound for a semistable ideal. A dash denotes an equation already excluded by the full Hilbert function through the previous degree.

| $k$ | Target | Semistable quadric | Semistable cubic | Semistable quartic | No equation through degree four |
|---:|---:|---:|---:|---:|---:|
| 5 | 75 | 59 | 61 | 68 | 56 |
| 3 | 45 | 38 | 40 | — | 28 |
| 2 | 30 | 27 | 28 | — | 14 |

The only split is a residual graph $R$ and a complete intersection of type $(1,5)$. As before the quotient onto $\mathcal O_R(-1)$ must use the linear generator. Hence the ideal is $H I_R+(Q_a)$, with $Q_a\in I_R(a)$, $H\nmid Q_a$. This proves the required threshold even at degrees 26, 16 and 11, where no coefficient in that degree is needed as input.

## The two presentations

The [two-column matrix](CALCULATION.md#complementary-graph-matrices-flag-g) presenting the additional family is
$$
 \mathcal O(-a)\oplus\mathcal O(1-r)
 \xrightarrow{\,\left(\begin{smallmatrix}Q_a&g\\ H&F_b\end{smallmatrix}\right)\,}
 I_R\oplus\mathcal O(1-a).
$$
The [proper-section argument](CALCULATION.md#sheaves-without-an-ordinary-section) still works. The test `check_matrix` verifies each possible saturation gain. For positive gain only one can survive, at equality and exactly for $b<a$. For zero gain the obstruction to lifting the primitive unit is the same single missed evaluation, now on a divisor of length three or four. The middle term of the pullback over its ideal uses $(Hp,H)$ with $p$ cutting the divisor on $R$, just as at length two. Its depth argument uses that the divisor is cyclic and works at multiple roots.

The [stability proof](CALCULATION.md#stability-and-the-matrix-germ) uses $0\le\delta=D/r-k/2<k/2$, $(r-1)\delta<k(a-1)$ and $(r-1)\delta>1$ exactly for $b<a$. The code checks these and the pivot slopes, including the comparison of reduced characteristics on the octic middle sector. All twists used in lifting the matrix germ are positive on the graph after duality. Its dimension agrees with the dimension of the singular family plus one in every row.

On the ordinary side, when $2d<kr$ use the [conjugate ideal chart](CALCULATION.md#the-ordinary-incidence-and-its-one-missed-evaluation). To obtain its independent-evaluation count, one can compare the incidence on the same Hilbert scheme with the linear system one twist higher. That system has all the necessary evaluations. Its projective fibre gives the intrinsic weight on the Hilbert scheme after division by the signed fibre. This comparison uses the geometry of the incidence only. No higher-rank invariant is needed. At $d>1$ in the X5 and X6 rows the low hyperplane gap is greater than $i$. The regular factor is therefore
$$
 B_c=(-1)^{L-1}(L-c)h_{1,1}[1+c],\quad L=m_1+P(d)-d,\qquad 0\le c\le i .
$$
Both sets of evaluation inequalities and the one-mark comparison at the larger twist are checked separately. For loss three the [charged charts](CALCULATION.md#charged-hyperplane-terms-with-three-modifications) apply. For loss four on X5 use the [line and elliptic quartic charts](CALCULATION.md#four-marks-at-degree-nineteen) in degrees 19 and 24. For loss four on X6 see below. In octic degree one the ordinary factor is directly $(c+1)N$ for $N$ rigid graphs.

## The sextic at loss four

Here $d=14$. We supply the additional primitive checks needed at this length.

At cost zero use the [four-point annihilator argument](CALCULATION.md#four-marks-at-degree-nineteen) for the primitive graph. On a hyperplane of the ambient weighted space the graph equations have weights one and two. The two coefficients of the sextic through the graph have weights five and four. Both evaluate on every length-four annihilator algebra by the standard-monomial test. The normal motions and descent in the [three-point argument](CALCULATION.md#three-marks-on-the-ground-primitive-chart) therefore still apply. In embedding dimension three the annihilator is the square of the maximal ideal, and dilation is absorbed by the frame on the socle as in the four-point proof. At cost one the only new CM primitive case is an isolated conic. Its ordinary span determines the hyperplane. The two equations there are the projected conic and a quadratic graph equation. Their quartic coefficients can be varied freely, so the surface section is smooth along the conic for a general sextic and smooth off it by the free linear system. The linear restriction is an isomorphism to the three sections on the conic. Thus the primitive chart is isolated and reduced, and the smooth-surface test covers the remaining three marks.

At cost two let $K_1$ be normalized to degree one and $K_2=K_1^\vee(1)$. Both are acyclic by the [low primitive classification](CALCULATION.md#the-low-primitive-calculation). For clarity, a section would require a line with smaller genus than a graph, or a degree-two curve of characteristic two. The latter requires two distinct graphs, whose projections are skew on a general sextic and cannot fit the plane of the supporting hyperplane. Both Euler characteristics are zero.

On an integral pencil cut, the dual restrictions in the first positive twist have degrees two and one respectively. Each bounds the corresponding first cohomology by one. In all twists at least two the restriction has zero first cohomology. If the first cohomology in twist two were nonzero, the one-dimensional group in twist one would map onto it for every integral cut. A nonzero linear functional on the three linear forms has a pencil in its kernel, containing an integral cut because only finitely many lines support graphs. This is a contradiction. In twist one a nonzero first cohomology would now give two sections of $K_1(1)$ or three of $K_2(1)$. The second twists have respectively five and seven sections. For $K_1$ the two sections therefore have a linear relation giving a section of $K_1$ by depth. For $K_2$ there would be two independent linear relations between three sections. Their generic rank must be two. Otherwise the primitive common column has degree zero or one, giving constant dependence of the sections or of the columns. After dividing the three maximal minors by their common factor the resulting tuple of degree at most two has no common divisor on the plane. Its pullback has only finite base locus. The ratio to the three sections gives a nonzero section of $K_2$ or a negative twist by depth, again impossible. This proves the vanishings and by duality gives zero first cohomology in every twist.

Let $\pi:S\to\mathbb P^2$ be the triple projection. The bundle $\pi_* K_1$ splits as $E=\mathcal O(-1)\oplus\mathcal O(-2)^2$. Indeed on a line the three summands have total degree $-5$, no sections and exactly one section after twisting by one. This gives the indicated splitting there. Lift its three generators to the plane by the first-cohomology vanishings. The determinant has degree zero and is nonzero on that line, proving the assertion.

The action of the weight-two variable is a map $E\to E(2)$ with 56 parameters. The frame group has dimension 11, and the module has only scalar automorphisms. Thus the dimension after changing frame is 46. The monic sextic equation on the plane has $6+15+28=49$ coefficients. Varying the supporting hyperplane adds three parameters. The spectral surface of a general matrix is smooth. Indeed evaluation onto all matrices at a point is surjective, rank at most one has codimension four, and the universal rank-two determinant equation is transverse. The monic surface avoids the weighted vertex. Thus singular spectral surfaces have insufficient dimension to occur on a general threefold in this incidence. Restriction of the ambient coefficients to any indicated plane is surjective. Generic smoothness then gives isolated reduced points after removing the frame orbits, or empty incidence. This parameter count captures the whole tangent space. The determinant lifts the supporting hyperplane, the projected bundle lifts uniquely up to frame by rigidity of $E$, and multiplication by the weight-two variable recovers the family. Consequently all these cost-two modules are isolated line bundles on smooth surfaces, and the two remaining marks use the smooth-surface argument. At cost three use the single-mark comparison, and at cost four take the primitive weight itself.

## The divisor and the middle sector

In the ideal chart a miss requires precisely a divisor of length $i$ on the residual graph. In the ground family the ideal has local entries $H,F_b,g$ with $g$ the two-normal determinant. The canonical quotient sends $g$ to one. The [two normal equations](CALCULATION.md#the-ordinary-incidence-and-its-one-missed-evaluation) eliminate the two normal motions, now as polynomials in a cyclic coordinate modulo the monic divisor polynomial. This works at any multiplicities. The graph restriction of the canonical coefficient has degree $a-3$ and hence $i-1$ independent values. The remaining quadratic pairing is the top-coefficient pairing on the divisor algebra, of rank $4i$ on the two independent pairs of vectors. Indeed the powers of the coordinate pair anti-triangularly with antidiagonal entries one. The other entries of degrees $r-1$ and $a$ evaluate onto that algebra. The singular family thus has the same description and dimension formula as in the earlier calculation. The [flat family of column presentations](CALCULATION.md#a-limit-of-nonzero-determinants) uses the polynomial $p$ of degree $a-1$ without any square-free requirement on the limiting algebra. At a general divisor the limit has colength one at each of its $i$ distinct points, and closure supplies the remaining cases. The dimension and single reverse coordinate argument gives the regular sign.

At $r=d=9$ on X8 use the [positive middle-sector presentation](CALCULATION.md#the-two-x8-middle-sectors). The primitive low correction for $D_{R'}(4)$ with $R'$ the conjugate graph is already present in the ordinary degree-nine factor, computed in [the three-point graph argument](CALCULATION.md#a-divisor-of-two-or-three-points-on-the-graph-flag-j). It requires zero image of the ambient unit. With a proper nonzero unit image only shorter evaluations occur and all pass. The high miss requires the entire target generated by the unit.

There is a small additional issue at length three. A cyclic length-three algebra need not be Gorenstein. For a length-three scheme $Z$, a nonzero functional on $I_C\otimes\mathcal O_Z(r)$ killing the high forms gives a map to the vector-space dual of $\mathcal O_Z$. The image has length at most three. Any shorter image is excluded by evaluation, since the functional is nonzero on the image. The unit multiples of $H$ also evaluate there, so the image must be the canonical length-three quotient of the primitive module by the extension test. It is cyclic on a divisor of the graph. Thus it is the whole dual and its annihilator cuts out that divisor. This excludes the length-three algebra with two-dimensional socle before using the perfect pairing. The transposed presentation and the same limit of columns now apply. The low and high exceptional loci are distinguished by the unit image even at branch contacts.

The extra signed support choice per missed divisor restores the omitted zero determinants since $\chi(\mathrm{Sym}^{a-1}R)=a$. With $s=m_1$, $A=m_a-m_{a-1}$, $B=m_b-m_{b-1}$ and $M=m_{r-1}-r$, the net addition is the sign of the dimension in the table times $N$ times one of
$$
 \binom s2(M+A-1)\quad(b=1),\qquad
 sB(M+A-1)\quad(1<b<a),\qquad
 s(A-1)(M+B)\quad(b\ge a).
$$

## Cross-checks

The [generator](coefficients.py) checks the same last expression at three previously computed first-pair grades. These are checks of the additional term after removing the ordinary incidence. The original pair calculations and flags in the tables are retained.

| Model | Rank | Degree | Loss | Correction by either count | Original coefficient |
|---|---:|---:|---:|---:|---:|
| X6 | 5 | 2 | 3 | −2,932,848 | 9,144,121,243,860 |
| X6 | 6 | 2 | 4 | 5,061,528 | 989,748,160,781,508 |
| X8 | 6 | 1 | 4 | 13,630,848 | 685,483,294,450,624 |

[verify.py](verify.py) reconstructs the new terms by matrix dimension and base dimension. It obtains the ordinary factor from a different rank where available. For the two new rank-ten entries it uses the primitive trace with a separately generated point series. No coefficient is compared to itself. These checks concern numerical consistency. They do not certify the geometric classification or local analytic arguments.

## First sextic residuals at degree 11

We can now combine the [length-four primitive calculation](#the-sextic-at-loss-four) and the [local projection calculation](QUINTIC_FLAGS.md#local-weight-at-the-missed-value). In the latter, only the Euler number of the full projective bundle is needed after the missing evaluation has been restored. All incidences here are at the same fixed polynomial.

| Model | $r$ | $d$ | $j$ | Power of $q$ | Complementary correction | $\Omega=\overline\Omega$ |
|---|---:|---:|---:|---:|---:|---:|
| X6 | 10 | 11 | 37 | $-6329/60$ | 0 | −125,172,613,836,859,500 |
| X6 | 9 | 11 | 31 | $-16229/216$ | −213,687,936 | −89,167,907,149,158,636 |
| X5 | 8 | 14 | 37 | $-5153/60$ | −103,787,500 | 27,411,866,992,512,500 |

### The two residual degrees on X6

Start at rank ten. The minimal-equation argument on both pieces gives a hyperplane gap of five in degree 19. This suffices for the complementary signature, and the high evaluations hold. At degree 11 the target at loss four is $P(11)-4=20$. With no equation through degree three the bound is 13. The energy ceiling on a quadric is $13/12$ below the minimum $25/12$. On a cubic it equals the minimum $29/9$. In both cases the plane projection without either section has no surviving list. A proper section after normalization to degree one or two is excluded by slope. In the cubic case the resulting minimal residual is the [elliptic curve $E$](CALCULATION.md#the-elliptic-residual-on-x6) of degree two. The map to the unit after twisting the ideal is a linear multiplication since $H^0(\omega_E(-1))=0$.

The residual splits on a quadric, including the tie, have bounds $20,20,19,17$ at $x=1,2,3,4$. A minimal cubic split falls short by the separate hyperplane tests on its two factors. Thus the possibilities are a graph and a maximal degree-ten flag, or an elliptic curve and a complete intersection of type $(1,3)$. The latter gives the same ideal $H I_E+(Q_3)$ as the cubic calculation since the linear generator of the complete intersection has nonzero image in $\mathcal O_E(-1)$ and the quadratic restriction to $E$ is onto. The two families are distinct. Their two ordinary quadratic equations have common linear factor $H$, and multiplication by that recovered $H$ gives residual degree one and two respectively.

On the primitive surface the semistable extension test fails at $A=8$. The costs in the four splits are $4,4,5,7$. The only misses therefore occur at cost four with $x=1,2$ respectively. For $x=1$ the primitive kernel after restoring the twist is $D_M(3)$ on a hyperplane through a graph $M$, and for $x=2$ it is $\mathcal O_S(3)$. Exactly as in [the identification of the exceptional parameters](QUINTIC_FLAGS.md#why-the-same-parameters-occur-at-a-missed-evaluation), the quotient is the dualizing sheaf of the residual curve, so the first cohomology has dimension one.

### The two projective bundles

For $x=1$ take the [ordered-line construction](QUINTIC_FLAGS.md#a-projective-bundle-of-extensions) with $a=3$, now on X6. Let $N=7884$. The hyperplanes through $M$ form a pencil. With $m_3=24$ and $m_2=11$ the width is $1+(24-4)-(11-3)=13$ on distinct lines or $4+(24-4)-11=13$ on equal lines. This uses only rigidity, the splitting $N_{M/X}=\mathcal O(-1)^2$, and surjectivity of ordinary polynomial restriction to the graph. The smooth dimension is 13.

Different graphs have skew projections and no common hyperplane. For the same graph the two conormal quadratics of a hyperplane have a common zero at exactly four choices counted with their points. Indeed the determinant for the two ordinary linear normals is the derivative of the cover equation along its weight-two variable on the graph, of degree four. Its simple roots give the four contacts with the residual elliptic curve. They give distinct hyperplanes for general coefficients. One way to check genericity is to use a general conormal matrix with two columns of quadratics and one of cubics. Its three minors of degrees five, five and four prescribe the normal coefficients of the sextic along the graph. A general pencil of pairs of quadratics misses the codimension-two locus of proportional pairs. The general matrix realizes the conormal sequence by its minors and is pointwise surjective. All three normal coefficients can be varied independently in a sextic containing the graph. These open conditions therefore hold on the general graph incidence. Each common zero gives a unique projective linear syzygy with no remaining zero, as in [the repeated-line calculation](QUINTIC_FLAGS.md#the-exceptional-parameters). Thus the omitted primitive case is CM with no remaining mark.

For $x=2$ the bundle has target $I_E\oplus\mathcal O(-2)$ and column $(Q_3,H)$. The width is
$$
 h^0(I_E(3))-h^0(I_E(2))=(24-6)-(11-4)=11 .
$$
Here $H$ is any linear form. Both orders of the first Ext between the summands vanish by restriction and duality on the elliptic curve. The column lifts as in the plane argument since $H^{1,2,3}(I_E(3))=0$, and the elliptic curve is rigid. The smooth dimension is again 13. The omitted classes have $H$ through $E$ and $Q_3=Hv$ with nonzero restriction of $v$ to $E$, giving $2\cdot4$ choices in Euler number. On the primitive side the marks are precisely the degree-four divisors cut by the complete linear system of $\mathcal O_E(2)$. The primitive hull is $D_E(3)=I_{R/S}(4)$ for the graph $R$ residual to $E$.

In both bundles the low dimension after four losses is $l=4+24-11-4=13$. The [auxiliary calculation](QUINTIC_FLAGS.md#restoring-the-plane-divisors) applies with $m'=13$. For the elliptic divisors the algebra is curvilinear, the ambient forms reach every length-four quotient in weight four, and the primitive normal motions are the ones for the smooth residual graph in the length-four calculation above. For the CM missed class the auxiliary unit space has dimension zero. The dimension sign of the full bundle is negative in both cases, so the final low factor is
$$
 B_4=13h_{1,1}[5]-2\cdot13N^2-4\cdot11N
    =1\,750\,097\,083\,776\,804 .
$$
The other factors are the ordinary primitive ones. The two residual contributions together are $-1\,616\,440\,752$.

### Simultaneous end grades

In the second and third rows of the table, the first exceptional low and high grades coincide. Use the conjugate ideal presentation for the ordinary side, with the low coefficient from the preceding sextic calculation or [the quintic plane calculation](QUINTIC_FLAGS.md#a-residual-plane-cubic-or-quartic-in-degrees-13-and-14). Both ranks have $2d<kr$. To obtain the intrinsic signed Hilbert weight, the independently evaluating incidence one twist higher already includes the changes on the low side.

For precision, every off-hyperplane curve under consideration occurs only at the full loss, with no remaining point quotient. Its high restriction at the smaller rank is still onto by the two displayed bundle presentations, or by the residual sequence in the conic case. For hyperplane curves the only high miss on the ideal of a curve with a point quotient occurs at the ground curve with the canonical quotient on a graph. Indeed its projection modulo the linear generator must have length four by the primitive extension test, and that generator has independent multiples on any shorter image. The ground curve is the residual to the graph in $(H,F_b)$ as before. At the high miss the [ordinary ideal chart](CALCULATION.md#the-ordinary-incidence-and-its-one-missed-evaluation) is smooth before the support equation. The generator with unit value on the cyclic divisor gives both normal motions. Thus the high correction compares to the very same intrinsic weight, even for special low sections. The [smoothing](CALCULATION.md#a-limit-of-nonzero-determinants) and matrix argument apply with $a=5$, $b=4$ on X6 or $b=3$ on X5. The matrix dimensions are 331 and 383. The two calculations need no product of exceptional corrections. In [verify.py](verify.py) the independent check uses the rank-ten low factor and those dimensions.
