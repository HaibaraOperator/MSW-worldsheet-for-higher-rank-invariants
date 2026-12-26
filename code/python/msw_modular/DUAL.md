# Polar coefficients from two orientations

[Code](dual_release.py) · [Reader](read_dual.py) · [Curve factors](dual_curves.py) · [Graph calculation](GRAPH_NETS.md) · [Further optional degree-one inputs](FRAMED_THREE.md) · [Optional neutral coefficients](NEUTRAL_FRAMES.md) · [Earlier geometric layer](BOUNDARY.md) · [GV conventions](GV_RECURSION.md) · [Modular families](README.md)

**The conditional geometric calculation and the optional GV specialization agree on all 7,215 common numerical positions through rank ten.** The two added geometric inputs close the shared curve variables in the [rank-three equations](CUBIC_LIFTS.md). There are still 32, 12 and 10 independent integer indices, respectively, at rank three. The forms below are exact affine families with the specified mock modular completion. Neither calculation fixes a unique form at any rank from three through ten.

| Model | Geometric polar table | With optional GV | Exact rank-three family | Counts | With GV |
|---|---:|---:|---|---|---|
| X5 | [4,420](../../../data/X5/modular/dual_polar.csv) | [7,086](../../../data/X5/modular/dual_gv_polar.csv) | [32 directions](../../../data/X5/modular/modular_form_r3_dual.csv) | [By rank](../../../data/X5/modular/dual_summary.csv) | [By rank](../../../data/X5/modular/dual_gv_summary.csv) |
| X6 | [1,783](../../../data/X6/modular/dual_polar.csv) | [2,742](../../../data/X6/modular/dual_gv_polar.csv) | [12 directions](../../../data/X6/modular/modular_form_r3_dual.csv) | [By rank](../../../data/X6/modular/dual_summary.csv) | [By rank](../../../data/X6/modular/dual_gv_summary.csv) |
| X8 | [1,012](../../../data/X8/modular/dual_polar.csv) | [1,343](../../../data/X8/modular/dual_gv_polar.csv) | [10 directions](../../../data/X8/modular/modular_form_r3_dual.csv) | [By rank](../../../data/X8/modular/dual_summary.csv) | [By rank](../../../data/X8/modular/dual_gv_summary.csv) |

In each model column read **geometric / with GV / total** polar positions. Numerical positions include zeros. The last three columns give the additional independent inputs when extending the system by one rank, **geometric / with GV**. These are dimensions over the rationals for the indicated equations and assumptions.

| Rank | X5 | X6 | X8 | X5 inputs | X6 inputs | X8 inputs |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 7 / 7 / 7 | 4 / 4 / 4 | 4 / 4 / 4 | 0 / 0 | 0 / 0 | 0 / 0 |
| 2 | 36 / 36 / 36 | 19 / 19 / 19 | 14 / 14 / 14 | 0 / 0 | 0 / 0 | 0 / 0 |
| 3 | 63 / 63 / 96 | 31 / 31 / 44 | 21 / 21 / 32 | 32 / 32 | 12 / 12 | 10 / 10 |
| 4 | 123 / 123 / 241 | 52 / 52 / 105 | 31 / 31 / 65 | 115 / 115 | 53 / 53 | 33 / 33 |
| 5 | 236 / 273 / 475 | 94 / 104 / 197 | 49 / 51 / 117 | 235 / 200 | 101 / 91 | 67 / 65 |
| 6 | 372 / 505 / 923 | 156 / 197 / 378 | 86 / 94 / 203 | 493 / 414 | 204 / 178 | 116 / 109 |
| 7 | 515 / 796 / 1,549 | 210 / 307 / 608 | 126 / 153 / 333 | 852 / 749 | 342 / 298 | 194 / 178 |
| 8 | 746 / 1,215 / 2,595 | 303 / 471 / 1,014 | 171 / 224 / 519 | 1,501 / 1,374 | 591 / 543 | 313 / 292 |
| 9 | 983 / 1,698 / 3,928 | 384 / 646 / 1,497 | 223 / 317 / 774 | 2,403 / 2,224 | 910 / 848 | 483 / 454 |
| 10 | 1,339 / 2,370 / 5,961 | 530 / 911 / 2,283 | 287 / 434 / 1,121 | 3,824 / 3,586 | 1,450 / 1,368 | 724 / 684 |

Relative to the earlier `boundary_` and `gv_` tables the additions are 101 and 984 numerical values. These include the six [cubic predictions](CUBIC_LIFTS.md). Every added number is nonzero. With both orientations the GV option gives another 3,956 numerical entries compared with geometry alone. Of 25,142 positions, 7,215 or 11,171 respectively are numerical. The corresponding nonzero counts are 2,649 and 6,605. No zero is assigned to a missing parameter.

## Scope and signs

Use the assumptions of the [fixed calculation](../fixed_msw/CALCULATION.md), [support tests](BOUNDARY.md), [marked incidence](INCIDENCE.md) and [two orientations](CUBIC_LIFTS.md). There are further assumptions below, principally about the signed weights of coincident, singular and proper images. The code checks inequalities, projective widths, coefficient identities and finite systems of equations. It does not verify all local geometric identifications. All calculations concern a fixed Hilbert polynomial with no formula for a change in chamber.

The new X5 table uses the [direct fibre convention](SUPPORT_SIGN.md) for degrees 13 and 17. The two hyperplane calculations recover both signs. This resolves six overlaps which would otherwise disagree, including three polynomial identities. The original tables keep the earlier convention. The direct sign changes 15 previously numerical entries. Nine are fixed indices of the original modular family. Use `read_dual.shifts` and the corresponding period changes for rank six and above. Substituting free variables alone misses these shifts.

The [degree-six calculation at loss three](SIX_CONTACT.md) now includes a moving conic, collinear incidence on the graph and a matching first derivative. This changes [42 values](../../../data/X5/modular/dual_six_revisions.csv) and [1,501 equations in the current range](../../../data/X5/modular/dual_six_delta.csv) relative to the first two-orientation calculation. Of the 42 values, 39 were already numerical in the earlier `boundary_` table. Including the sign choices above, both the [geometric branch](../../../data/X5/modular/dual_revisions.csv) and [GV specialization](../../../data/X5/modular/dual_gv_revisions.csv) have 54 changes relative to that earlier table. Agreement of the common entries is a consistency check. The two branches share rank-one and other geometric inputs.

## Restriction to one hyperplane

In either reverse test of [the earlier construction](BOUNDARY.md#hyperplane-flags-at-fixed-curve-polynomial) the degree-two restriction $K$ is killed by a single linear equation. Take its hull for the upper Euler bound. The pushforward to the plane has rank $2k$. Over the function field of the plane the algebra of the integral hyperplane is generated by one element of weight $w=4/(k-1)$, of degree $k$. A prefix of plane rank $g$ generates a module of dimension $t=1$ or $2$ over this field extension, hence of length $N=kt$ over the plane field. In particular $t\le g\le N$.

Take the filtration of the generated module by powers of the remaining variable applied to the prefix. The successive dimensions decrease weakly, start at $g$ and vanish after $k$ layers. Equivalently there are $g$ strings of lengths $1\le l_i\le k$ with sum $N$. Starting at length one, fill each string up to $k$ before adding to the next. This minimizes every cumulative count $\sum_i\min(l_i,j+1)$ simultaneously and maximizes the moment $M=w\sum_i\binom{l_i}2$. Use this relaxation for every prefix and its dual. With normalized charge $d$, prefix degree $u$ and last slope $\lambda$ the moment test is
$$
 u+(N-g)\lambda\le N(d-5k)/(2k)+M .
$$
The cumulative counts must fit before every subsequent slope drop as in the [plane calculation](../fixed_msw/projection.py). The [program](hyperplane_rank2.py) removes impossible lists in both orientations. The improvements to the old semistable ceiling, in order of folded charge $0,\dots,k$, are $4,3,2,1,1,0$ on X5, $3,2,1,0$ on X6 and $2,1,0$ on X8. The unit double on a hyperplane survives.

## Two rank-three curve inputs

For $n=2k+x$ with $0\le x<k$, take the residual cutoff $a=\lceil(n-k)/2\rceil-1$. Test minimal equations of degree at least three by the [earlier bounds](minimal_surface.py). An unstable ideal on a first quadric already gives a hyperplane cut with residual at most $a$. For the semistable case $F=I_{C/Q}(1)$ has no sections by minimality. The profile test for its quadric dual debits the nonnegative prefix of $F$ as well. When this forces a section, the slope excludes proper image because $x<k$. Dualizing identifies $F$ with a surface ideal in degree $x$. If $2P_b<b$ for every $1\le b\le x$, an embedding of this ideal into $\mathcal O_Q(1)$ comes from a linear equation by the pole bound. This leaves residual degree at most $x\le a$. The reverse tests now use the smaller bound for $K$.

On [X5](../../../data/X5/modular/dual_small.csv) this gives $B_{12}(3)=1\,740\,547\,789\,348\,750$ and $B_{13}(3)=2\,175\,677\,447\,038\,750$. The resulting cubic index at $(d,j)=(3,7)$ is $164\,552\,275\,834\,000$. The other shared input $B_8(3)$ on X6 needs the [graph-line calculation](GRAPH_NETS.md), which also checks an earlier X8 coefficient.
## Fixed incidences at ranks four through ten

Write $D=kr-d$, $H=(r-1)(kr-2d)/(2r)$, $h=\max(0,\lceil H\rceil-1)$ and $U=m_r-rD+P_D$. Work in a positive folded degree. The ordinary side uses the [two-ideal calculation](INCIDENCE.md#test-and-formula) with $0\le x\le h$ and $y=d+x$. Its first loss is
$$
 f_x=rx+P_d-P_x-P_{d+x}=P_D-P_x-P_{D-x}-x .
$$
On the complementary side we keep the full twisted unit. Remove the common hyperplane flags $\mathcal H_{D,x}$ of [the earlier calculation](BOUNDARY.md#hyperplane-flags-at-fixed-curve-polynomial). This gives an extra summand
$$
 (-1)^{U-1}(U-i)\sum_{l=0}^i p_{i-l}
 \left[B_D(l)-\sum_{x=0}^h\mathcal H_{D,x}(l)\right],
$$
where $p$ is the free point series. The test requires $D-2h>k$ and positive widths throughout. The ordinary side passes its support and uniqueness inequalities. For $H=0$ use the equal-slope gap test instead. A possible extra pole from a subcurve of degree $b$ in the complement would require $2P_b\ge rb$. On the locus avoiding these large hyperplane cuts the bound on $P_b$ improves by requiring residual degree greater than $h-(D-b)$.

[The tests](dual_tests.py) retain the full launch conditions of [the map bounds](BOUNDARY.md#surface-tests-and-negative-twists) with the improved rank-two ceiling. They distinguish the following cases.

* An untwisted pair with $x>h$ must have its larger curve on a hyperplane. A non-unit pair in the opposite twist has to return to the ordinary side by a hyperplane with residual at most $h$. Negative twists must pass the division test, allowing zero residual pole in the middle when the gap test passes.
* For a proper section or kernel, use the restriction exclusion before assigning a lift. A retained kernel with $y=0$ must lift on the complementary side. For a nonzero $y$ the ordinary primitive lift needs $x=0$. A proper image must have $x-y\ge H$. When $x>0$ the test requires $y=0$ and either a ground primitive quotient or its reflected lift test.
* As in [the rank-three calculation](CUBIC_LIFTS.md), assume these surviving charts exhaust the signed integral. We require the assigned lift on singular or nonreduced supports, including the proper ground case, and restoration of the deleted presentations with the stated projective weights. When $H$ is a positive integer and $f_H\le i$, the equal axis must give the same weighted sum under the two presentations after including the proper images. `equal_axis` and `proper_high` flag these extra assumptions. These are local hypotheses at one polynomial. They are stronger than a list of slope inequalities.

All 5,463 previous incidences in the accepted ranges agree, including the identities of polynomials after the fibre correction. There are 978 additional equations. The program checks each multicover against its proper divisors, including an X5 rank-four case whose divisor is zero. All 61 modular pivots still vary with free indices, as certified by the same-rank witnesses.

### Paired restrictions and the neutral range

When the negative twist has one primitive torsion degree on **each** side, bound each Euler term before adding them. For slope $\beta$ and deficit $p$ on the positive side take $D=k(1/2-\beta)+p$ in the primitive restriction formula. The lower limits are $b>D+2k\beta$ and $z+b>p$. These follow by comparing the slopes of the rank-two restriction and its minimum quotient with $\beta$. On the opposite side use $\beta'=-c-\beta$, deficit $q$, and weak inequalities as in the [dual construction](BOUNDARY.md#surface-tests-and-negative-twists). The two upper bounds apply to the same presentation. The [height test](projection_height.py) is also used with the actual residual cutoff of each division, including smaller cutoffs.

In neutral degree at ranks five through ten stop strictly below the first quadric cost. Both orientations have degree $kr$. Verify that the large hyperplane is forced for each unit and that the reverse test passes. Thus the entire complementary expression cancels. Beyond the ordinary support cutoff we still require the return to the other orientation through a hyperplane, with the same signed deletion hypothesis. These tests add 21 neutral equations, with a further 67 positive-degree equations on X5. The neutral rank-four cases require a separate treatment.

## Higher curve degrees

[The height test](projection_height.py) extends the [minimal-equation bound](BOUNDARY.md#curves-meeting-a-hyperplane-in-large-degree) above degree $4k$. Put
$$
 a_0=\lceil(n-k)/2\rceil-1,\qquad
 U_2=n+n^2/(4k)-E_2(n),\qquad f=P_n-U_2 .
$$
First try to exclude every minimal degree $a\ge3$ at genus minus one at least $v=U_2$, off the hyperplane flags with residual at most $a_0$. On failure try $U_2+1$. Retain all earlier unstable bounds. On a semistable surface write $I=I_{C/S}$ and $D=I^\vee$. We have $H^0(I(a-1))=0$. A second vanishing $H^0(D(-b))=0$ follows in the tested cases as follows.

Put $g=n-kab$. A full section would give a residual of degree $g$ with first equation at least $a-b$ and genus minus one at least $v-kab(a+b)/2-bg$. Compare this with the residual bounds. Degree zero would make $C$ a complete intersection with a smaller equation when $b<a$. A negative degree excludes any section by slope. For $0\le g<ka$ the proper case requires an image of degree $s=a-1$ with integral gain $0\le x\le s(g/a-k/2)$. Its saturation has characteristic at most $A=m_s+P_x-sx$. The primitive quotient has degree parameter $d=g-ks-x$ and characteristic at least
$$
 m_a+v-(a+b)n+kab(a+b)/2-A.
$$
Bound it both by primitive energy and by sections in twist $b+1$. In this twist the whole has zero second cohomology by minimality. Hence the quotient does as well and its first cohomology surjects onto the second cohomology of the image. For $x=0$ use the unit's contribution $h^0(\mathcal O_s(s-b-1))$ to this lower bound. This step assumes the CM saturation and residual construction on the surfaces in question.

The plane search uses the moment and cumulative tests on both halves of the list, split at slope $-(a+3)/2$. For each no-section twist $t$ the prefix of slopes at least $-t$ has $\chi\le0$. Charge the entire prefix by replacing its plane Euler upper estimate with zero. The two prefixes are disjoint in the tested range. For the exceptional zero-determinant rank-two prefix on the quintic use the [gap argument](CUBIC_LIFTS.md#forcing-a-section). The search records any surviving list as a failed exclusion. When the test passes, the ordinary hyperplane rule applies below the quadric loss only where the reverse test passes too.

### First quadric contribution

There is an additional flag hypothesis at $i=f$ when the height bound works at $U_2$ and the reverse test passes at $f-1$. Assume the minimal quadric part comes from the ground rank-two quotient of $I_C(2)$ by the unit, that the signed incidence restores discarded pencils and reverse axes, and that all remaining lower-dimensional degeneracies have the resulting weights. The reverse inequality at $f$ alone does not prove this. The affected rows have method `simple` or `split` in `dual_curve_flags.csv`. Set $L=m_2+U_2-2n$, $d$ the folded residue of $n$ modulo $2k$ and $j=\lfloor E_2(n)\rfloor$.

For $d\ne k$ use a single framed ground object with weight $(-1)^{f+L-1}L\bar h_{2,d}[j]$. For $d=k$ use the two-unit linear presentation, $s=m_1$ and $w=L/2$. The extra term at that loss is
$$
 (-1)^f\left[\binom{s}{2}w^2+s\binom{w}{2}+s(s-1)^2w\right] .
$$
The first two terms count distinct and repeated split units. For an ordered nonsplit extension the projectivized extension contributes $s-2$ on distinct units and $s-1$ for coincident ones. The frame has nonzero restriction on the distinguished unit, leaving affine choices over $\mathbb P^{w-1}$. The third term sums these two parts. We assume the stable open part of the two-by-two linear presentations has zero signed integral, as suggested by scaling the arrows independently, and the split and nonsplit parts have their smooth normalization. For the higher grades we use the [fixed section calculation](QUADRIC_FRAMES.md) with its separate tests and signed incidence hypotheses. The improved ideal bound in that note also applies to the two primitive restrictions.

### Optional GV series

[The derivative and Euler-product algorithms](GV_RECURSION.md#which-recursion-is-used) agree through loss 128 in every retained degree. Earlier geometric flags supply missing top connected coefficients before the lower genera of the same degree can be used. A high flag can itself use previously computed GV residuals. These reconstructed entries are inputs to the recursion and are excluded from the comparison counts.

| Model | Degrees | Raw GV | Inferred top entries | Other comparisons | First missing degree, loss, genus |
|---|---:|---:|---:|---:|---|
| [X5](../../../data/X5/modular/dual_gv_sources.csv) | 1–33 | 1,293 | 252 | 714 match | 34, 45, 87 |
| [X6](../../../data/X6/modular/dual_gv_sources.csv) | 1–26 | 983 | 248 | 538 match | 27, 54, 82 |
| [X8](../../../data/X8/modular/dual_gv_sources.csv) | 1–19 | 733 | 0 | 522 match | none needed through rank ten |

Every curve coordinate used in the accepted two-orientation equations is numerical after specialization. This still leaves 8,694, 3,391 and 1,825 free integer indices, respectively, through rank ten, plus the 61 modular pivots that depend on them. The geometric calculation without GV leaves 9,455, 3,663 and 1,940 independent inputs. The [extra cubic hypothesis](FRAMED_THREE.md) is separate from both totals.

Only the GV column is used, skipping records tagged `wall` before their value is parsed. [The archive provenance warning](GV_RECURSION.md#input-provenance) applies. Nothing here uses the rank-one wall inversion of [Section 4.2](https://arxiv.org/pdf/2301.08066#page=28). Positions outside the geometric range of a given presentation remain open even with every curve input, as on X8.

## Files and reproduction

The comparison tables for [X5](../../../data/X5/modular/dual_gv_compare.csv), [X6](../../../data/X6/modular/dual_gv_compare.csv) and [X8](../../../data/X8/modular/dual_gv_compare.csv) count common numerical positions, nonzero entries in that overlap, differences, additions using GV and positions still open. They compare both the integer and rational indices.

The two prefixes are `dual` for the geometric calculation and `dual_gv` for the optional specialization. The [reader](read_dual.py) uses the published folder for the selected model.

| Suffix | Contents |
|---|---|
| `_polar.csv`, `_summary.csv` | Each folded polar position and its status, then totals and dimensions by rank. The integer column is `Omega` and the rational column is `bar_Omega`. |
| `_terms.csv` | All surviving polynomials in the raw curve variables. Multiply the coefficient by each nonempty factor and sum at fixed rank, degree and grade. |
| `_coordinates.csv`, `_basis.csv` | Raw variables at first appearance and independence certificate for each terminal rank. |
| `_pieces.csv`, `_tests.csv` | Ordinary and complementary pieces of each new incidence, together with the equality and proper-image flags. An omitted summand is zero. |
| `_witness.csv`, `_revisions.csv` | Unresolved modular pivots and changes relative to `boundary_polar.csv`. A `fixed` revision also needs a change of fixed modular data. |

The common `dual_sectors.csv` gives the first failed geometric test in each positive folded degree at ranks 4–10 and in neutral degree from rank five. `dual_pairs.csv` lists ordinary contributions. `dual_last_maps.csv` gives the maps at the last accepted grade. `dual_restriction.csv`, `dual_small.csv`, `dual_graph_nets.csv` where applicable, `dual_heights.csv`, `dual_profiles.csv` and `dual_curve_flags.csv` give the auxiliary checks. When `last_extended_loss` is negative, the new height test did not extend the earlier rule. The optional `dual_gv_curves.csv` gives every tested curve factor and its comparison or input status. The two rank-three tables are identical between branches at all numerical positions.

For each terminal rank [the elimination](dual_rank.py) first recovers any new curve variable occurring with a nonzero constant diagonal and with all other variables already recovered. Every remaining quadratic involves only recovered factors. The remaining linear equations have full row rank in the unrecovered variables. Retain those original integer indices as coordinates. This procedure proves both the upper and the lower dimension count. Integer realizability can impose divisibility constraints on a proposed vector. The reduced basis may change when the terminal rank is increased. Use `raw=True` to keep the same curve variables throughout. The generator compares both readers and the preceding parametrization on two signed assignments.

Run in `code/python/msw_modular` with Python 3.11 or later and assertions enabled. The second command below repeats the geometric calculation before the optional GV step. The path is quoted for its ampersand.

```sh
python dual_release.py --dest rebuilt
python dual_release.py --dest rebuilt --gv-root "../../../data/GV&PT"
python read_dual.py X5 10 --numeric
python read_dual.py X6 9 --gv --degree 2
python read_dual.py X8 10 --basis
python read_cubic_lifts.py X5 --mode dual --check-and-export-form rebuilt/X5
python read_cubic_lifts.py X6 --mode dual --degree 1 --grade 1000
```

The generators take `--k 5`, `--k 3` and `--k 2` for X5, X6 and X8. For raw rank-three series use the [reader through grade 1,000](low/README.md#rank-three-through-grade-1000). The [low-rank test](low/check_lifts.py) also solves the rank-three system again with these six indices supplied.
