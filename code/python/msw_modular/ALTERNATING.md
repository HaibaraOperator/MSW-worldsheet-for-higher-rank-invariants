# Four alternating forms on the quintic

[Program](alternating.py) · [Two orientations](CUBIC_LIFTS.md) · [Polar tables](COMBINED.md) · [Check the earlier answer](#reproduction)

For the quintic at $(r,d,j)=(3,5,8)$ the exponent is $-85/24$ and there is no cover. This **conditional calculation** separates the open matrix contribution of $125$ from a proposed restoration of $85$. The latter requires an additional geometric hypothesis. The zero-determinant strata can be enumerated, but their full signed comparison has not been proved.

| Inputs | Equation with restoration | Rank-three family |
|---|---|---|
| Geometry | [$-2\,652\,160\,755\,515\,440-15 B_{10}(5)$](../../../data/X5/modular/alternating.csv) | [27 index and four curve directions](../../../data/X5/modular/modular_form_r3_alternating.csv) |
| Optional GV | [−545,151,135,645,190](../../../data/X5/modular/alternating_gv.csv) | [27 index directions](../../../data/X5/modular/modular_form_r3_alternating_gv.csv) |

Without assigning the residual signed correction $R$, the second expression is $-545\,151\,135\,645\,275+R$. The CSV records both the intermediate constant and the separate correction. The earlier system in which the entire row remains free is also available.

## A linear relation among five columns

Use the projection, purity and Chern hypotheses of [the rank-three calculation](CUBIC_LIFTS.md#geometric-scope). Assume the ordinary signed presentations include full line-ideal maps and the proper images in the two orientations, with the stated overlaps. Write $F$ for the CM hull, $J=F(1)$ and $G=\mathcal{E}xt_X^1(J,\mathcal O_X(-1))$. Consider what is left if $F$ and $G$ have no section.

Among [50 plane profiles](../../../data/X5/modular/alternating_profiles.csv), the dual section test removes 35. The [commuting coordinate test](COMMUTING.md#commutativity-in-degree-34) removes ten more in the first orientation and four in reverse. The remaining case uses the full allowance, so there is no finite defect. Its ranks and degrees are
$$
 (4,-4),(3,-6),(3,-9),(3,-12),(2,-9).
$$
The first four graded pieces for $J$ are sums of line bundles of degrees $0,-1,-2,-3$ with the displayed multiplicities. Their zero discriminants follow from equality in the projection estimate. Extensions among these blocks split on the plane.

The layer test on the first term gives precisely
$$
 (4,2,3,3,2,1,0),\quad (4,2,3,3,3,0,0),\quad
 (4,3,3,2,2,1,0),\quad (4,3,3,3,2,0,0).
$$
The first two violate commutativity. In the others the next two layers have full rank three. The maps induced on these blocks by products of one and two omitted linear coordinates are constant after aligning twists, hence surjective. Together with plane linear forms they supply all sections in degrees one and two. Later blocks have negative slope at these twists. The dimensions in degrees zero, one and two are therefore $4,15,36$.

Take $K$ to be the kernel of $\mathcal O_X^4\to J$. The [Chern bounds](../fixed_msw/two_end.py) for the four sections exclude image degrees one and two. Thus $K$ is reflexive, has determinant $\mathcal O_X(-3)$ and satisfies $H\mathrm{ch}_2(K)=5/2+z$, where $z$ is the curve degree of the cokernel. The five independent linear relations have 25 linear multiples in a space of dimension $60-36=24$. After a change of bases a linear relation among the columns is given by $t$ independent forms, $2\le t\le5$. This gives a nonzero map
$$
 A_t=\operatorname{coker}\big(\mathcal O_X(-2)\longrightarrow
                 \mathcal O_X(-1)^t\big)\longrightarrow K .
$$

## Reduction to the tangent bundle

For $t\ge3$ the bundle away from the base locus is slope stable in the following sense. The dual twisted by $-1$ is the kernel of the row of $t$ forms, of rank $t-1$ and first Chern class $-H$. A destabilizer has nonnegative degree and its determinant in the exterior power of the trivial bundle gives a constant nonzero wedge killed by the independent forms. This is impossible. The argument uses reflexive hulls, with the same slopes off the base locus of codimension at least two. At $t=2$ the source has rank one and degree zero, which would force a constant relation.

Saturate the image in $K$. A degree-zero subobject of $K$ gives a constant relation. For a proper image the only other possible degrees are $-1$ in ranks two and three or $-2$ in rank three. We measure first Chern classes in units of $H$.

* At degree $-1$ the linear Plücker entries define a family of subspaces of the four generators. A constant generic span would give two or three independent generators on surface degree one, excluded by the kernel bounds. Otherwise the entries have no common divisor. A fixed vector in these subspaces gives a constant relation by reflexivity. A moving rank-three family must therefore use four independent forms. For rank two every pair of planes in the family meets since all their linear combinations are decomposable. Either they have a common vector or they all lie in a fixed three-space. This follows by taking two distinct planes and considering whether the next plane contains their intersection. The quadratic Plücker equations hold on the entire ambient space since $X$ has no quadratic equation. Consequently the remaining rank-two case uses a row of three independent forms in a three-space. The sections factor through the corresponding ideal twisted by one. A finite base gives a section of $F$ by depth, and a line on $X$ is included in the ordinary presentation. Its image has full surface degree by the strict slope test.
* At rank three and degree $-2$, a map from $A_5$ would have a rank-one kernel of degree at least $-1$. Every section of $A_5(1)$ comes from a constant vector, contradicting independence of the columns. For $A_4$ the equal determinants give an isomorphism with the saturated image by reflexivity, since the four independent linear forms have at most a finite base. Its $H\mathrm{ch}_2$ is zero. The remaining rank-one quotient of $K$ has degree $-1$, hence $H\mathrm{ch}_2\le5/2$. Thus $z=0$. The quotient gives a nonzero map $K\to\mathcal O_X(-1)$ and hence a section of $G$ by duality, since a finite cokernel has zero second Ext into a line bundle.

The remaining map has full rank and equal determinant, so $K=A_5=T_{\mathbf P^4}(-2)|_X$. Here $z=0$ and $\chi(F)=5\cdot15-4\cdot5-35=20$, exactly the Euler characteristic of the presented sheaf. There is no further quotient.

## The open contribution

With $V$ the five-dimensional coordinate vector space, $H^0(K^*)=\bigwedge^2 V^*$. The four rows define a point of $\operatorname{Gr}(4,10)$ when the determinant is nonzero. Conversely every such point gives a stable cokernel. Indeed a pure quotient of $J$ of smaller surface degree $s$ is generated by $a$ independent images of the four sections. Its kernel in $\mathcal O^a$ receives a generically surjective map from $K$. The slope of its last factor is at least $-3/4$ and $4s<3a$ by stability. A quotient violating strict stability would require $H\mathrm{ch}_2$ of this kernel at least $5s/6$. The only possible Chern list for $s=1,2$ then has a last factor of slope $-1$, a contradiction. The program checks these inequalities.

There are four sections of $J$ and no first cohomology by the resolution and surjectivity of multiplication of linear forms onto quadrics. The kernel is simple and rigid. Applying Hom into $K$ to its presentation gives dimensions $25\to24$ with kernel the scalars and $H^1(K(1))=0$. Thus the sections lift and the kernel stays fixed under deformations. The nonzero-determinant chart is smooth of dimension 24, with positive sign. It has no unit, complementary section or line-ideal presentation. A full line-ideal map would give a relation on three columns, whereas the five linear relations here have just the one syzygy of rank five.

Choose a diagonal torus on $V$. The four basis wedges at a fixed point give a graph with four edges on five vertices. A spanning tree gives a nonzero determinant. After scaling coordinates this is the incidence matrix criterion for a tree. The [fixed-point check](../../../data/X5/modular/alternating_fixed.csv) expands all five maximal minors for all 210 choices. There are 125 trees. The torus acts on the space of matrices used for this Euler calculation. A nonzero cubic cannot vanish identically on $X$.

## Deleted matrices and the extra assumption

Write $W$ for the four-space of alternating forms. A triangle records $\bigwedge^2 U\subset W$ for a three-space $U\subset V^*$. An isolated vertex gives a common radical. On the coordinate fixed points the counts are

| Triangle | Common radical | Euler number |
|---|---|---:|
| No | No | 125 |
| Yes | No | 10 |
| No | Yes | 15 |
| Yes | Yes | 60 |

The two closed incidence loci have Euler numbers $\binom53\cdot7$ and $5\binom64$. Their intersection has Euler number $5\cdot4\cdot3$. The first three-space is unique since two different exterior squares span at least five dimensions. The common radical can have dimension at most one. These counts also follow from the projective choices over the two Grassmannians.

For a generic triangle without common radical, the three Koszul columns in the dual map have relation $\mathcal O(-2)$. Project their quotient onto the remaining two coordinates. On $X$ it is the kernel of $\mathcal O^2\to\mathcal O_Z(1)$ for the length-five intersection with the line cut out by $U$. The fourth column has independent entries restricting without a common zero on that line. Its cokernel is the ideal of a plane quintic and the disjoint length-five scheme $Z$, twisted by one. Cubics miss one value on $Z$. In the common-radical case the opposite presentation generically has ideal given by the four products of two pairs of linear coordinates. The two plane quintics meet in the ambient space at the radical, generically off $X$. Cubics miss one value because the two polynomial restrictions must agree at the ambient intersection. These are the two generic missed evaluations.

We assume the local reverse extensions of these presentations restore the deleted matrices once with the even-dimensional sign. This includes the shared flag, marks at the radical, special pencils and singular components, after subtracting the ordinary overlap. The missed evaluations motivate this assumption only on generic strata. In particular the intersection of Euler number 60 requires a separate local comparison. Under this hypothesis $R=10+15+60=85$. No wall-crossing formula enters this calculation.

## Fixed-polynomial sum

The [ordinary pairs](../../../data/X5/modular/alternating_pairs.csv) have degrees $(0,5),(1,6)$, first losses $0,4$ and widths $20,17$. Their sum is $-545\,151\,153\,646\,525$. The complementary cutoff is one and its signed width is $-15$. The [geometric overlap](../../../data/X5/modular/alternating_overlap.csv) leaves $B_{10}(5)+140\,467\,306\,791\,275$. The [GV specialization](../../../data/X5/modular/alternating_gv_overlap.csv) gives $-1\,200\,075$ after the free-point terms. The calculation checks all five preceding losses. The curve variable already appears at rank five in the earlier coordinates.

## Reproduction

From `code/python/msw_modular` with the earlier files installed, run

```sh
python -B alternating.py
python -B alternating.py --gv
python -B read_cubic_lifts.py X5 --mode alternating --check-and-export-form rebuilt/X5
python -B read_cubic_lifts.py X5 --mode alternating_gv --check-and-export-form rebuilt/X5
python -B low/check_lifts.py --grade 42
python -B combined.py --without-two-points --without-two-curve --k 5 --gv --verify --without-line
python -B combined.py --without-two-points --without-two-curve --k 5 --gv --verify --without-line --without-alternating --dest preceding
```

For the preceding rank-three families use `point` or `point_gv`. Both include the [marked pencil](PENCIL_POINT.md), which can also be omitted independently in the combined calculation.
