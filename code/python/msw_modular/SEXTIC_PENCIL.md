# A rank-three pencil at loss five on X6

[Calculation](sextic_pencil.py) · [Previous loss](SEXTIC_SIX.md) · [Combined results](COMBINED.md) · [Independent modular calculation](low/check_lifts.py)

This tests the free index `u_3_7` of the sextic at $(r,d,j)=(3,3,7)$, or $q^{-13/8}$. There is no multicover. The two **conditional** specializations differ by 124,334,820. Either one satisfies the modular equations. Both require geometric hypotheses, and neither is imposed by the combined reader.

| Treatment of determinants | Geometry only | With the optional GV curve factors | Modular families, geometry / with GV |
|---|---:|---:|---|
| Proper determinants | [$10 B_6(5)-90\,004\,923\,097\,740$](../../../data/X6/modular/sextic_pencil_open.csv) | [72,816,914,868,840](../../../data/X6/modular/sextic_pencil_open_gv.csv) | [12 inputs](../../../data/X6/modular/modular_form_r3_sextic_pencil_open.csv) / [9 inputs](../../../data/X6/modular/modular_form_r3_sextic_pencil_open_gv.csv) |
| Include the proposed boundary contribution | [$10 B_6(5)-90\,005\,047\,432\,560$](../../../data/X6/modular/sextic_pencil_restored.csv) | [72,816,790,534,020](../../../data/X6/modular/sextic_pencil_restored_gv.csv) | [12 inputs](../../../data/X6/modular/modular_form_r3_sextic_pencil_restored.csv) / [9 inputs](../../../data/X6/modular/modular_form_r3_sextic_pencil_restored_gv.csv) |

The [GV recursion](GV_RECURSION.md) gives $B_6(5)=16\,282\,183\,796\,658$. In the geometric branch this additional curve coordinate is already present at rank six. In the GV branch the substitution removes one index and leaves 34 of 44 polar positions numerical at rank three. No wall-crossing formula is used.

## Overlap of the two orientations

Assume the [two signed incidences](CUBIC_LIFTS.md#geometric-scope) on a general sextic, with the extension to the [proper and equal cases](DUAL.md#fixed-incidences-at-ranks-four-through-ten). Put $e=-204$, $N=7\,884$. For ordinary curves of degree three the section width is $-13$. The complementary curves have degree six with width $10$. With the residual hyperplane cutoff zero the two terms are
$$
71\,341\,266\,188\,088,\qquad 10 B_6(5)-161\,342\,584\,006\,140.
$$
The first five rows of the [calculation](../../../data/X6/modular/sextic_pencil_incidence.csv) recover the old coefficients. At loss five there is an extra issue even **before** the cases with neither section.

The equal pair has degrees one and four. Its ordinary term is $1\,951\,922\,927\,520$. Increasing the hyperplane cutoff from zero to one changes the complementary subtraction by
$$
10\{119\,422\,353\,888+e(-372\,944\,736)\}=1\,955\,030\,800\,320.
$$
At the previous loss the transfer was exact. Here the difference is $-50N^2$. Indeed $B_4(1)=15\,202\,620$ while the hyperplane coefficient of the ground line in the new sum is $15\,242\,040$. The missing $-5N$ is exactly the [degree-four graph term](../fixed_msw/graph_incidence.py), with the mark and the smoothing direction. Multiply by $10N$ to get the change. At the next pair the larger curve has degree five and at most one loss. Its genus bound $5-1>3$ forces a hyperplane. See also [the substituted sums](../../../data/X6/modular/sextic_pencil_gv_incidence.csv).

**Assumption on this transfer.** We count the whole ordinary pair and subtract the common hyperplane flags through one. This assigns the graph contribution outside that overlap. We require the two signed calculations to agree on the common part, including proper images, coincident lines and finite defects, with no other excess term. The arithmetic identity alone does not establish this assignment. Keeping the cutoff-zero answer would increase either prediction by $3\,107\,872\,800$.

## When neither orientation has a section

Write $F$ for the CM hull, $J=F(1)$ and $G=\mathcal Ext^1_X(J,\mathcal O_X(-1))$. Use the [projection hypotheses](../fixed_msw/CALCULATION.md#filtered-projection-for-small-ranks). Of [six lists](../../../data/X6/modular/sextic_pencil_profiles.csv) only
$$
 (3,-3),(1,-2),(2,-6),(1,-4),(2,-9)
$$
can have $H^0(F)=H^0(G)=0$. No allowance remains for a point defect. Thus $\chi(F)=13$, $\chi(J)=7$, and the projected terms give three sections of $J$ and at most ten of $J(1)$.

Consider the kernel $K$ and cokernel $Q$ of evaluation $\mathcal O_X^3\to J$. Use the [Chern inequalities](../fixed_msw/two_end.py). In image degree one the maximum is $-3/2<1/2$. In degree two the only list reaching the bound $1$ begins with the rank-two block of first Chern class $-H$. Its linear Plücker row must have three independent entries since a constant relation is impossible. They have at most a finite common zero on the triple cover. A nonzero map from their twisted ideal to $J$ yields a section of $F$ by depth. This excludes that block, including in the full-degree semistability test. A unit subobject would itself be a constant relation.

Consequently the expected full-degree kernel has $E=K(1)$ reflexive semistable of trivial determinant and $Hc_2(E)=3-\deg Q$. There are at least two independent linear relations. As in the [three-generator argument](THIRD_EQUAL.md#the-remaining-plane-profile) they give a saturated trivial pair with quotient $I_C$. Depth excludes embedded or isolated points. For the evaluation image $I$,
$$
\chi(I)=12+\chi(\mathcal O_C(-1)).
$$
The extension classes of $I_C$ by the unit are canonical sections. For degrees at most three filter the projected curve algebra by $1,z,z^2$, with the sheet variable $z$ of weight two. The successive cyclic quotients have decreasing degrees $a,b,c$ and twists $0,-2,-4$. The plane genus bound gives
$$
g-1\le \sum_{w=a,b,c} w(w-3)/2+2b+4c
$$
where repeated entries in the list are counted separately. Degree one has no such section. In degree two an elliptic curve requires the two line layers. In degree three genus at least three requires all three line layers. Equality uses the same line in the base and no residual points. We assume the general triple cover has the usual graph lines, elliptic residuals, and no pairs of distinct graph lines whose projected lines meet. The complete pencil may be reducible or singular.

### Linear square with full dual image

For empty $C$, the transposed square has a quotient $D=\mathcal Ext^2_X(Q,\mathcal O_X(-1))$ of degree three and characteristic two. Three sections are independent since $G$ has none, so $H^1(D)\ne0$. As in the [quintic argument](THIRD_EQUAL.md), a dual section maps to a canonical sheaf on a subcurve. A line has no canonical section, while the elliptic possibility needs separate treatment below. In the full-degree case purity makes the map from $D$ injective, so the target must be the canonical sheaf of a complete pencil $Y$ and $D=I_{p/Y}\omega_Y$.

The canonical embedding of $Y$ has coordinates $s^2,st,t^2,z$. With $p=(1,0,c)$ in weighted coordinates the three generators can be taken to be $st,t^2,z-cs^2$. Their linear relations consist of the two normal equations on each row and $(t,-s,0)$. The diagonal torus on these ordinary linear forms and rows preserves the last relation up to scale. The seven weights can be separated. Of [35 fixed triples](../../../data/X6/modular/sextic_pencil_flags.csv), eight without and eight with the binary relation have nonzero determinant. The incidence of $p$ and the projected line has Euler integral $3e$. The proper count is $-16(3e)=9\,792$ in dimension $5+12=17$.

For the square before passing to $D$, projection to a general plane gives three trivial summands in each of the twists $0,-2,-4$. A saturated subsheaf of surface degree $s=1,2$ has graded ranks $a\le b\le c$, of sum $3s$, by sheet multiplication. To threaten stability of $G$ the degree loss must be at most $s$. The twists cost $2(c-a)$, hence all ranks equal $s$. The three ordinary losses decrease along multiplication, so the last vanishes. The first layer is saturated in a trivial bundle and spans the same constant space as the last, hence is itself trivial. There would be $s$ independent sections with image of degree at most $s$ in $D$. On these subcurves of $Y$ the canonical sheaf with that support has at most $s-1$ sections.

### The elliptic cases

Let $Z$ be the elliptic residual to the graph $M$ over a line, and $R$ another graph, possibly $M$. Write $W_R=\ker(\mathcal O^2\to\mathcal O_R(1))$ for the evaluation kernel. Two different presentations can occur.

* **Trivial $E$, partial dual image.** A degree-two image of the dual section above must be $\omega_Z=\mathcal O_Z$, by generation and the genus bound. The pure kernel of $D\to\mathcal O_Z$ has degree one and characteristic two, hence is $\mathcal O_R(1)$. Two of the three independent sections of $D$ generate this line quotient and the last lifts the unit on $Z$. Thus $V=\ker(\mathcal O^3\to D)$ is an extension of $I_Z$ by $W_R$. This includes the split case even if the two curves are disjoint. Omitting this possibility would miss an entire projective space of presentations.
* **Degree-two kernel curve.** Now $E^\vee=\mathcal O\oplus U$ with $U$ the nonsplit extension of $I_Z$ by the unit, and $\chi(Q)=-3$. The quotient of $E^\vee$ is $\mathcal O_R(1)$. The two sections $a,b$ map isomorphically to the binary linear forms. Here $b$ vanishes on $Z$, excluding $R=M$ by the four intersections. For the remaining ordered pairs the image of $b$ moves in a pencil as in the [marked bundle](GRAPH_MARK.md). Again the kernel $V$ is an extension of $I_Z$ by $W_R$.

In both cases the transposed presentation uses three columns in $H^0(V(1))$. For disjoint curves the extension space has dimension two by the exact sequence defining $W_R$. The map from $\operatorname{Hom}(I_Z,\mathcal O^2)$ to $\operatorname{Hom}(I_Z,\mathcal O_R(1))$ is an isomorphism, and the two canonical classes survive. For $R=M$ the torsion-free restriction of $I_Z$ to $R$ is $\mathcal O_R(-4)$. Six binary quintics modulo multiples of the intersection quartic by two linear forms give four classes. The next map on $\operatorname{Ext}^1$ is injective since a binary linear form vanishing at the four points is zero. Equivalently at a transverse intersection the ideals have local equations $(u,v)$ and $(u,w)$. Restricting the relation on $u,v$ to the second curve leaves one reduced obstruction at the point. For these four classes the normal equations of the line map to zero, since they restrict to torsion.

There are five sections of $W_R(1)$, and both ordinary equations $x,y$ of the projected line of $Z$ lift. The three columns must project onto both equations. Otherwise a two-row linear square loses at most one line to the quotient and destabilizes $G$. Their intersection with the five directions is a row $fa+gb$. Proportional $f,g$ give a hyperplane quotient in the original orientation with at most the correction by $Q$ along $R$. Its slope is too small or, at equality, its characteristic is at most $4-3=1<7/3$. The allowed rows have Euler number $5-2\cdot2=1$. There are eight coordinates for lifting the two equations modulo this row. The two ends of the extension are simple, with no maps between them. For example an endomorphism of $W_R$ extends to a constant matrix preserving the binary evaluation kernel everywhere on $R$. Relative scaling projectivizes the eight lifts together with the extension class. In the split case this scaling is essential.

For a square with the elliptic quotient, two independent sections of $D$ with image on a single line must be the two mapping to $\mathcal O_R(1)$. The rank-two threat in the projected-square test therefore needs a two-column subsystem on these sections. The rank-one threat needs a decomposable column. Both have been removed. In the nonsplit bundle case write $X,Y$ for lifts through $U(1)$ and $\Delta=X\wedge Y$. The determinant has the form
$$
 f(\Delta+c_1y-c_2x)+g(xa_2-ya_1).
$$
The sheet coefficient of $\Delta$ is nonzero, since it is nonzero generically on the elliptic curve and restricts to zero on $M$. A linear factor must be $f$ and forces $xa_2-ya_1=fh$. The quotient on the quadric then maps by $(-h,-y,x)$ to the unit twisted by one, missing at most the graph $M$ in dimension one. At slope equality its characteristic is at least $8-2=6>14/3$. A low-slope hyperplane quotient would need a constant row or a moving pole of degree at most one, excluded by independence and the line bound.

For the ordinary determinants, localize on the row. Use $s,t$ for the two remaining ordinary coordinates. If the lines are skew the five directions can be written $sa,ta,sb,tb,ya-xb$. In the coincident case interchange the pairs of coordinates. The only independent fixed row is the binary relation. In either case wedging with the other four directions gives $L=\langle sx,sy,tx,ty\rangle$. The ordinary determinant map has image $xL+yL$ of dimension six. Over skew lines the two extension coordinates give a nonzero sheet term whenever the extension is nontrivial. Over the same line the four extension coordinates leave the determinant unchanged. This yields the following Euler integrals per pair.

| Lines | Projective parameter | Zero determinant | Proper | Dimension including row |
|---|---|---|---:|---:|
| Skew | $\mathbb P^9$ | $\mathbb P^1$ | 8 | 13 |
| Coincident | $\mathbb P^{11}$ | $\mathbb P^5$ | 6 | 15 |

As a check, in the split case the proper part has integral $8-2=6$. The nonsplit cases add two for the skew pair and zero for the coincident pair, where the allowed affine lifts have a linear subspace deleted. The dimension signs in the table are both negative.

### Complete pencil

Here $\chi(I)=6$ and the point quotient has length one. In the resolution of $E$ the relation is $(a,b,x,y)$, with $x,y$ the two normal equations and $a,b$ two quadrics giving a pencil on $Y$. The common zero has length one by duality of the point quotient. There is no binary linear syzygy, since it would give dependent sections or a common linear factor with a fibre of length three. Each of the three rows of $E\to\mathcal O_X(1)^3$ has shape
$$
 (ux+vy,wx+ty,-ua-wb+cy,-va-tb-cx)
$$
with scalar $u,v,w,t$ and ordinary linear $c$. The three constant rows must span a hyperplane in dimension four. A dependence gives a quotient on the plane $c=0$. There are ten affine choices for the linear parts after the two translations. The hyperplane parameter has Euler number four, all from rank-one normals since the rank-two locus has Euler number zero.

For the rank-two normal the first two columns reduce to $(x,y,0),(0,x,y)$. The two normal derivatives are independent on $Y$ and have only the one common zero. A linear factor would force dependence or a common fibre. For rank one take $(x,0,0),(0,x,y)$. The cubic is the union of $x=0$ and a quadric. The quotient on the quadric is its unit twisted by one away from a finite scheme, since a member vanishing on a component of $Y$ would force at least two common zeros. On $x=0$ the quotient has two quadratic generators whose common divisor has degree at most one by restriction to $Y$. Both quotients have strictly high slope. If the quadric splits, a subsheaf on one of its planes maps into the unit on that plane, giving the strict opposite bound. We assume these tests remain exhaustive at degenerations.

For the base of the parameter space fix $p\in Y$. Pencils with just this simple base point correspond to lines through the canonical image of $p$ meeting $Y$ in length one. Exclude the ruling on the cone, secants to points off its fibre, and tangent directions other than the ruling. The last have Euler number one except at a smooth ramification point, where the tangent is the ruling. This gives
$$
1-e(Y)+e(\text{fibre})+[\text{smooth ramification}].
$$
The Euler integrals of the loci with one, two and three distinct points in a fibre are $-144,504,-356$. The triple-root locus is a $(4,6)$ complete intersection, and ramification is a divisor of degree four with Euler number 360. Thus $T=\int \#(\text{fibre})^2=-1\,332$. Ordered pairs on a common line have integral $e^2+2T$ since equal projections give three line choices. A ramification point has one transverse line choice in Euler number. The integral of the displayed expression is $3e-e^2+T+360=-43\,200$. Multiply by four with positive sign from dimension $4+3+3+10=20$.

## Weight assumptions and checks

The [four contributions](../../../data/X6/modular/sextic_pencil_strata.csv) sum to $-497\,406\,888$ for proper maps. The second test adds $-19(3e)-2N(N-1)-6N=-124\,334\,820$ for the excluded determinant loci. As with the [octic calculation](OCTIC_MIDDLE.md#weights-and-scope), this restoration would have to come from missing incidences. We have no independent proof of it. Both versions assume the listed strata exhaust the stable objects with no section, the local weights across degenerations are the displayed dimension signs, and no further excess terms come from changes in the type of $E$. In particular the overlap assignment and the restoration of the determinant loci are independent questions.

Run `python -B sextic_pencil.py --gv --dest rebuilt` in `code/python/msw_modular`. The calculation checks the projected lists, finite counts, earlier losses, graph difference, and curve substitution. Run `python -B low/check_lifts.py` to reconstruct the homogeneous expressions from the low-rank equations. The latter checks the modular algebra for **each** choice of the geometric input. It cannot test the geometric hypotheses.
