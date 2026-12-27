# Short residuals in quadric and cubic pencils

[Polar tables](COMBINED.md) · [Calculation](residual_pencils.py) · [Checks](pencil_check.py) · [Earlier cubic links](LINKED_CUBIC.md)

This calculation holds the curve polynomial fixed. A curve coefficient $B_n(i)$ uses degree $n$, loss $i$ and arithmetic genus $P_n+1-i$, where $P_n=P(k,n)$ and $k=H^3$. All numerical results here are conditional on the [signed flag assumptions](QUADRIC_CUTS.md), the [filtered projection and saturation assumptions](../fixed_msw/CALCULATION.md#filtered-projection-for-small-ranks) and the compact pencil counts below. No wall-crossing identity is used.

| Variety | Curve equations without GV | Totals beyond the short quadrics | Checks against earlier series | Changed polar positions |
|---|---|---|---|---|
| X5 | [Five numbers and two linear equations](../../../data/X5/modular/residual_pencils.csv) | [Degrees 38 and 39](../../../data/X5/modular/residual_pencils_totals.csv) | [5](../../../data/X5/modular/residual_pencils_checks.csv) | [19 additional numerical entries in geometry and 3 with GV](../../../data/X5/modular/residual_pencils_changes.csv) |
| X6 | [Two numbers and one linear equation](../../../data/X6/modular/residual_pencils.csv) | [Degree 23](../../../data/X6/modular/residual_pencils_totals.csv) | [3](../../../data/X6/modular/residual_pencils_checks.csv) | [7 additional numerical entries in geometry](../../../data/X6/modular/residual_pencils_changes.csv) |
| X8 | [One linear equation](../../../data/X8/modular/residual_pencils.csv) | [Degree 15](../../../data/X8/modular/residual_pencils_totals.csv) | [1](../../../data/X8/modular/residual_pencils_checks.csv) | [16 polynomials in geometry](../../../data/X8/modular/residual_pencils_changes.csv) |

## The signed count

Use two sections of degree $a$ with residual $U$ of degree $u$, giving $n=a^2k-u$ and $v=P_n-i=a(n-u)+P_u$. As in the [cubic construction](LINKED_CUBIC.md), the first saturated section links the curve to $U$. For the quadric $a=2$, use $0\le u<k$. For the cubic $a=3$ use $k<u\le 3k/2$. When $2u<ak$ a proper section would contradict the slope inequality. The only equality is treated below. The test $2P_j<aj$ through $u$ gives uniqueness of the residual unit. For X5 the [prefix test](PREFIX_CUTS.md) excludes every no-section profile for the cubic at $u=6,7$, including all seven and fourteen filtered lists respectively. All other charges here pass the earlier projection test.

Take $B_0(0)=1$. With $m_a=h^0(X,aH)$, assume $U$ imposes $au-P_u$ independent conditions. The pencil space has Euler number $\binom{m_a-au+P_u}{2}$. Use the [signed coefficient](../../../data/X5/modular/residual_pencils_pencils.csv)
$$
J_a(n)=(-1)^i B_u(0)\binom{m_a-au+P_u}{2}.
$$
This assumes compact restoration with the same weight through common components, singular supports and nontransverse intersections after the preceding flags have been counted. The open link and support bounds alone do not prove the virtual multiplicity on the boundary.

For $a=2$ add $J_2(n)$ to the hyperplane contribution at the first quadric loss $f=n-2k$. Earlier losses need only the plane flags. For the new degree-17 index at loss six on X5 this last observation is essential.

| Variety | $n$ | $i$ | Correction to plane terms | $B_n(i)$ |
|---|---:|---:|---:|---:|
| X5 | 16 | 6 | 310500 | 44862322860528281750 |
| X5 | 17 | 6 | 0 | 1002958867663213078125 |
| X5 | 17 | 7 | −21933000 | 30677900116597733935750 |
| X5 | 18 | 8 | 27416250 | −896537164862410734260500 |
| X5 | 19 | 9 | −189750 | −1959073439294040609109750 |
| X6 | 10 | 4 | 165564 | −1346226689363724 |
| X6 | 11 | 5 | −220752 | 73704601689548544 |

The genus bounds exclude all first equations above degree two except for [three cases](../../../data/X5/modular/residual_pencils_short.csv) on X5. There a semistable first cubic would have a full section of the dual ideal in twist $-1$ or a filtered list without that section. A proper section fails by slope. A full section leaves gain $g=n-15$ in $1,2,3$. Since $2P_j<2j$ for $1\le j\le g$, the original unit is a plane multiple. The resulting plane residual is at most $g$, already covered. Excluding that section leaves no admissible list. The same argument applies in degree 18 with cutoffs four and seven, which occur on the quartic in degree 38.

## Cubic contributions and the X8 equality

Keep all earlier short quadrics and ordered plane flags. Outside them the first allowed quadric residual is $q=n-6k$. For an unstable cubic the two remaining kernels are on quadrics, of degrees $x=n-4k,4k$. Both genus bounds are equalities. Any further unstable split of the kernel has a plane residual below $q$. Add
$$
 J_3(n)+\sum_{x\in\{n-4k,4k\}} W(n,x,0)\,J_2(x).
$$

| Model | Degree and loss | $J_3$ | Two extra terms | Total |
|---|---|---:|---:|---:|
| X5 | [38 (62)](../../../data/X5/modular/residual_pencils_planes.csv) | 926060000 | 2330381250, 767655000 | 4024096250 |
| X5 | [39 (66)](../../../data/X5/modular/residual_pencils_planes.csv) | −7969500 | −15180000, −9056250 | −32205750 |
| X6 | [23 (38)](../../../data/X6/modular/residual_pencils_planes.csv) | −4966920 | −9713088, −4336200 | −19016208 |
| X8 | [15 (24)](../../../data/X8/modular/residual_pencils_planes.csv) | −13807872 | −22305024, −7966080 | −44078976 |

The X8 degree-15 discrepancy in the earlier trial suggested checking equality of slopes. In this case use the reduced Hilbert polynomial, including its constant term. For the ideal on the cubic the characteristic is $m_3+38=58$. A kernel of degree $x$ on a surface of class $bH$, twisted by $-c$ with $b+c=3$, has characteristic $m_b+kbc(b+c)/2+v_x+cx$. At equal slope, the differences $3\chi_{\rm ker}-b\chi_{\rm total}$ are $-4$ at $(b,x)=(1,3)$ and $+4$ at $(2,8)$. Only the second destabilizes. The latter contributes $-177024\cdot45=-7966080$. On the semistable side the only potential proper section of the twist by three has quadric unit image. Its characteristic per unit of divisor class is $10/2>13/3$, which excludes that image. Counting the restored equal-slope contribution with the same signed width is an extra assumption. Agreement with the X8 series helped identify it and is a consistency check.
## The last quartic profiles

Apply the [section and saturation tests](QUADRIC_CUTS.md#extra-section-bounds-on-the-quintic) to $D=I_{C/S}^{\vee}$ on the first quartic $S$. The full-image cases fail, including the residual cubic of degree 18 discussed above. The only possible section of $D(-1)$ is on a cubic $T$. Its saturation $A$ has gain $x$, with $h^0(A)=1$. The whole space of sections has dimension at most one. The [X5 profiles](../../../data/X5/modular/residual_pencils_profiles.csv) and [prefix exclusions](../../../data/X5/modular/residual_pencils_prefix.csv) also exclude no sections at all.

For X5 at $n=38,39$ there are two tests for the [remaining lists](../../../data/X5/modular/residual_pencils_proper.csv).

1. If $x\le3$, the unit test at twist two makes the product of the original section by the complementary plane a quadric multiple on $T$. Thus $C$ contains that quadric cut of degree 30 and genus minus one 75. The quadric image has degree at least $q=n-30$ and at most that same number. Its residual $R$ has genus minus one at least $v-75-2q=P_q$. The positive [hyperplane gap](lift.py) at degree eight or nine puts $R$ on a plane. Multiplication by this plane after the quadric kills the whole curve, contradicting a first quartic.
2. The remaining gains are four and five. Put $Q=D(-1)/A$ on the complementary plane. Then $Q(1)$ has degree parameter $n-30-x$. Bound $h^0(D)$ by $h^0(A(1))+h^0(Q(1))$ using the [primitive section bound](section_axes.py). The first summand is at most five for gain four and six for gain five. Indeed an extra section of the unit quotient in twist one requires $2P_j\ge2j$ for some $j\le x$. Only $j=5$ works, with equality. Its cyclic image must fill the quotient, since any remaining length would violate the characteristic bound. Every nonzero section is then a generator. Two such sections would have a nonzero linear combination failing to generate at a closed point.

At degree 39 the lower bound on sections is nine. Only $x=4$ with $h^0(Q(1))=4$ could reach it. The primitive restriction to a general plane curve gives at most three sections at degree five, so $Q$ has a section. Its degree is zero and depth forces $Q$ to be the unit. An extra section of the unit quotient of $A$ in twist two would require $\chi(A)\ge m_3-P_4-8=25$. This is impossible since $\chi(Q)=5$ and $\chi(D(-1))=29$. Thus the quadric argument still applies.

At degree 38 the upper bound in the second test is seven. All but one remaining list either exceed this or have the following point obstruction, also used in degree 39 and [on X6](../../../data/X6/modular/residual_pencils_proper.csv). For a leading block of rank two and degree two, let $E$ denote that plane bundle twisted by $-1$. When the remaining Euler allowance is one, semistability forces a section and the upper bound of one forces $c_2(E)=1$. Its section vanishes at a point, by the determinant-zero exact sequence with quotient the ideal of that point. The next block has slope zero and zero second Chern class, so is trivial by the plane Euler inequalities and semistability. The linear coordinate maps $E$ to this block kill the section, since a constant section vanishing at a point is zero. On X5 the unit on $T$ and both linear multiples would lie generically in rank two, although the binary complete intersection has no linear relation. On X6 the unit and the single other linear multiple span the rank-two space. Its generated module has rank nine, whereas the layer test forces rank twelve.

For the last X5 list, $E$ again has a unique section $s$. The possible first growth vectors all have second entry three after [commutation](PREFIX_CUTS.md). The two coordinate maps $E\oplus E$ to the next slope-zero block therefore have combined rank three. The saturated kernel is a line of degree zero by semistability on both sides. Hence it is generated by $(\alpha s,\beta s)$ for constants not both zero. Writing the two coordinates as $u,w$, we obtain $(\alpha u+\beta w)s\in H^0(E(1))$. Its determinant with $s$ is a section of $\mathcal O_{\mathbb P^2}(1)$.

This determinant must vanish along a line. At the generic point of that line the inclusion $A\subset D(-1)$ remains injective on the fibre by saturation. The length-15 cubic fibre loses at most $x\le5$ dimensions under its unit map to $A$, by the degree of the curve quotient. A nonzero affine linear form in the fibre coordinates cannot annihilate the image. Indeed its zero subscheme on the fibre has length at most five by restriction of the cubic and quintic to that line, since the projection is finite. The determinant would therefore be nonzero there. This contradiction finishes the list.

## Verification and reproduction

The [independent verifier](pencil_check.py) checks all 855 X5 prefix records and all 1,968 growth vectors, then expands the substitutions in both factors of every former polynomial. It includes the earlier rank-seven corrections. The new X5 number at $(4,3,12)$ also fixes the cover contribution at $(8,6,104)$, whose primitive index stays open.

The additional numerical indices with GV are $(9,7,88),(10,11,106),(10,12,105)$ on X5. The [extended curve series](../../../data/X5/modular/gv_pencils_terms.csv) retains [223 unknown coefficients](../../../data/X5/modular/gv_pencils_seeds.csv) through degree 44. Only 63 of these directions occur independently in the polar equations. The [connected series](../../../data/X5/modular/gv_pencils_connected.csv) agrees after substitution with all earlier expressions. The two recursion checks agree at 9,720 terms for each of three assignments. Some lower orders share inputs with the comparison data.

Run these commands in `code/python/msw_modular`. Use the first command alone for the geometric equations. Keep the same switches for any later steps on both sides of a comparison.

```sh
python -B residual_pencils.py
python -B residual_pencils.py --gv
python -B gv_upper.py --k 5 --residual-pencils
python -B combined.py --gv --verify --without-residual-pencils --dest before
python -B combined.py --gv --verify --dest after
python -B pencil_check.py --before before --after after
```
