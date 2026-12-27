# Counting curves with one or two quadratic equations

[Polar tables](COMBINED.md) · [Calculation](quadric_overlap.py) · [Checks](overlap_check.py) · [Ordinary pencils](QUADRIC_INTERVAL.md) · [Rank-two sections](QUADRIC_FRAMES.md)

The following twelve additional curve coefficients use a fixed Hilbert polynomial. The calculation needs the geometric rank-one and rank-two tables and lower curve counts. It does not require a change of stability condition. We used numerical comparisons to investigate the range and the proposed correction. Conditional agreement with the series is a consistency check, since the inputs overlap.

| Variety | Degrees and losses | Curve coefficients | Overlap | Comparison | Polar changes |
|---|---|---|---|---|---|
| X5 | 16 (7), 17 (8), 18 (10), 19 (12), 20 (14) | [5](../../../data/X5/modular/quadric_overlap.csv) | [Fibre counts](../../../data/X5/modular/quadric_overlap_balance.csv) | [5](../../../data/X5/modular/quadric_overlap_checks.csv) | [CSV](../../../data/X5/modular/quadric_overlap_changes.csv) |
| X6 | 10 (5), 11 (7), 12 (9–10) | [4](../../../data/X6/modular/quadric_overlap.csv) | [Fibre counts](../../../data/X6/modular/quadric_overlap_balance.csv) | [4](../../../data/X6/modular/quadric_overlap_checks.csv) | [CSV](../../../data/X6/modular/quadric_overlap_changes.csv) |
| X8 | 7 (4), 8 (6–7) | [3](../../../data/X8/modular/quadric_overlap.csv) | [Fibre counts](../../../data/X8/modular/quadric_overlap_balance.csv) | [3](../../../data/X8/modular/quadric_overlap_checks.csv) | [CSV](../../../data/X8/modular/quadric_overlap_changes.csv) |

## Hypotheses

Continue the [signed section hypothesis](QUADRIC_FRAMES.md) and the [linked pencil hypothesis](QUADRIC_INTERVAL.md) with the same weights for finite modifications. We assume that on the unique-quadric locus the projective and pair prescription works with the virtual section dimension. On the linked locus we assume disintegration of this signed count over the marked residual ideal, with the same virtual dimension on each quadric and the compact pencil weight for the actual curves. This includes restoration over improper intersections, reducible surfaces, equal-slope factors and singular strata. In particular, a dimension jump must preserve the signed residual measure. The dimension argument below alone does not identify these virtual multiplicities.

Use the usual [purity, projection and saturation hypotheses](../fixed_msw/CALCULATION.md#filtered-projection-for-small-ranks). In the two line cases in degree 19 and 20 on X5 use the quadric containing the curve. We assume the presentation with a residual line gives no extra signed term when the curve already has a quadric, just as for the degree $4k+1$ ground test. Results under this additional assumption can be identified in the [line file](../../../data/X5/modular/quadric_overlap_line.csv).

## A correction independent of the first jump

Put $k=H^3$, $m_a=h^0(\mathcal O_X(a))$, $n=4k-t$, $f=n-2k$, $i=f+j$, $h=m_2-2t+P_t-j$, with $0\le t<k$. Let $W$ be the [framed rank-two term](quadric_frames.py), including the unordered pair of primitive sections when applicable. Let $A$ be the hyperplane sum. The formula is
$$
 B_n(i)=A+W-(-1)^f\binom{h+1}2
 \sum_{\ell=0}^j B_t(\ell)p_{j-\ell},\qquad
 \sum p_i q^i=\prod_{a\ge1}(1-q^a)^{-a e(X)} .
$$
The summands are available for [X5](../../../data/X5/modular/quadric_overlap_marks.csv), [X6](../../../data/X6/modular/quadric_overlap_marks.csv) and [X8](../../../data/X8/modular/quadric_overlap_marks.csv).

Two quadrics with a common plane leave at most $k$ off that plane, already covered. For a proper pencil the residual is a curve of degree $t$ with a finite modification. There is no third independent quadric. Indeed on the complete intersection the extra equation would give a section of $\omega_U(-2)$ on the residual curve, excluded by $P_b<b$ for $1\le b\le t$. The [duality calculation](QUADRIC_INTERVAL.md#two-quadrics-with-marks) describes the modified residual by an ideal $I_Z$.

Write $s=h^0(I_Z(2))$. One chosen quadric contributes $h$ virtual sections, and the quadratic equations through $Z$ have projective Euler number $s$. This part of $W$ over the residual counts $hs$. The desired pencil count is $\binom s2$. Their difference is
$$
 hs-\binom s2=\binom{h+1}2-\binom{s-h}2 .
$$
It suffices to have $s=h$ or $s=h+1$. This explains the choice of subtraction even when the dimension is not constant. On the earlier pencil range $W=(-1)^f h^2\sum B_t p$, so the subtraction recovers the previous linked count. The two calculations agree on 20 earlier cases. At degree 8, loss 6 on X8 the new net term is 1,206,064. Using only ordinary pencils would miss 160.

### Evaluation bound

The lower bound $s\ge h$ follows from evaluation and $H^1(\mathcal O_Z(2))=0$. A nonzero dual section on a curve would contradict the same subcurve inequality. For the upper bound one needs at least $2t-P_t+j-1$ independent conditions.

* For points alone, the quintic needs at most four marks. Linear and then quadratic polynomials on a finite scheme gain at least one dimension per step until they span its functions. On the octic the projected image of a length-three scheme has length at least two, since the finite projection has degree two. On the sextic a length-four scheme has image of length at least two. If it has image length two, the extra coordinate of weight two must add a function, since together these coordinates generate the algebra on an affine chart.
* A line imposes three conditions. On X5 its ideal is linearly generated. In a quotient of length three the linear generators and their linear multiples span at least two dimensions, by generation in an affine chart. On X6 the graph ideal is generated through degree two, so a quotient of length two adds at least one condition. On X8 no increase is needed.
* For quintic curves of degree two, three and four, a general hyperplane slice gives at least $1+\min(2,t)+\min(3,t)$ conditions in degree two. For a conic with total loss two we need six. A nonplanar support gives at least four independent linear forms and then two further conditions. A plane conic has maximal genus and the remaining nonempty finite modification adds at least one equation by generation of its ideal through degree two. The argument uses scheme-theoretic spans. For sextic degree two one needs four conditions. Projection to a curve of degree two gives at least five. Over a line the additional weight-two function supplies the fourth unless the curve is already a graph of degree one.

The verifier enumerates both possible fibre dimensions over each summand and computes the point series by direct multiplication. The calculator uses its logarithmic derivative.

## Ruling out a higher first surface

Take the cutoff $e=\lfloor(n-k-1)/2\rfloor$. The files list [X5](../../../data/X5/modular/quadric_overlap_height.csv), [X6](../../../data/X6/modular/quadric_overlap_height.csv) and [X8](../../../data/X8/modular/quadric_overlap_height.csv) separately. All reverse tests below $f$ pass. The [earlier bounds](QUADRIC_INTERVAL.md) suffice except for the following cases.

**Unstable cubic.** On X5 at 19 and 20 the remaining strict split has a kernel of degree one over a quadric quotient of degree 18 or 19. Both bounds are equalities. The latter curve is linked by two quadrics at the ground grade. The kernel on the line is $\mathcal O_L(-2)$, so a linear combination of the two quadrics maps to zero there. The entire curve lies on a quadric.

**Semistable case.** For $D=I_{C/S}^\vee$ on the first surface $S$ of degree $a$, a full section of $D(-1)$ forces a large plane cut by the short-unit argument. For $g=n-ka=k$ in the cubic case use the semistable bound minus $6k+g$, strictly below $P_k$. A section on proper support is excluded by $2g<ka$. The remaining plane search gives [four exceptional lists on X5](../../../data/X5/modular/quadric_overlap_exception.csv) and [one on X6](../../../data/X6/modular/quadric_overlap_exception.csv). The sextic list is exactly the [degree-two exclusion](CUBIC_DEGREE_TWO.md#x6), with $\chi(D)=8$. Two quintic lists have the dual pair of the [previous calculation](QUADRIC_INTERVAL.md), now followed by a block of rank three or four. Both omitted coordinates preserve an impossible rank two.

For the quintic kernel arguments the original unit is among the evaluated sections, so the image has full surface degree. Use the [linear Plücker test](ALTERNATING.md#reduction-to-the-tangent-bundle) at determinant degree minus one. A constant vector gives a constant relation. A constant span of at least two generators would force two independent sections on a hyperplane. Its possible gain is at most $\lfloor(n-15)/3\rfloor$, at most one, too small for an additional section. A moving family gives a section of $D(-1)$ away from a finite set or a line. As in the [four-section argument](QUADRIC_INTERVAL.md#four-sections-on-the-first-quartic), extending across a line costs at most one. A proper image on a surface of degree $s<3$ would need
$$
 -1\le s\left((n-15)/3-5(3-s)/2\right)
$$
which fails. At full image the enlarged unit has gain at most $n-14$. Up to gain four it forces a plane cut. In the borderline case of gain five a new section requires the maximal degree-five curve, a plane intersection on $X$. If the cubic through this intersection is $lQ+mR$ for two linear forms $l,m$, the extra generator has local expressions $Q/m,-R/l$. An original unit independent of the linear multiples gives a quadric on the enlarged curve by clearing a denominator. It also contains the original curve by duality. This contradicts minimality.

* **Degree 18.** The remaining list starts with three trivial summands. The growth test gives exactly three new dimensions in degree one. Projection to the following block of slope $-1$ uses constant maps, so there are at least three linear relations. Their evaluation kernel has rank three and determinant $-3H$. The degree-zero and linear Plücker exclusions give semistability. After twisting by one the three sections give a trivial bundle by the determinant and reflexivity. Thus the image is a linear square of characteristic 15. Its quotient in $D$ is pure of degree three and characteristic $10-15=-5$. Dualize as in the sextic argument. The quotient dual twisted by $-1$ has characteristic two and three independent sections because the dual cubic has no section in the corresponding twist. Nonzero first cohomology would give a generically onto map to a dualizing sheaf on a subcurve of degree at most three. Through degree two there are no canonical sections. In degree three the map would be injective by purity, but $P_3=0$.
* **Degree 19.** If there are only three sections use the [three-section argument](CUBIC_LIFTS.md#forcing-a-section) with one unused unit and the line test above. With four sections use the [alternating argument](ALTERNATING.md). The initial blocks have ranks $4,3,3$, and the surviving growth vectors start $4,3,3$. The degree-one and degree-two products span the corresponding blocks by the constant maps after twisting. This gives five linear relations with a linear dependence among their multiples. The kernel now has $H\operatorname{ch}_2\ge 7/2$. The rank-three case of determinant $-2H$ and the full tangent presentation each allow at most $5/2$.

## Reproduction

Run in `code/python/msw_modular`. The first command uses no optional series. The second adds the comparisons. The last command re-expands every earlier polar polynomial, including all occurrences of the twelve substitutions in products.

```sh
python -B quadric_overlap.py
python -B quadric_overlap.py --gv
python -B combined.py --gv --verify --without-quadric-overlap --dest before
python -B combined.py --gv --verify --dest after
python -B overlap_check.py --before before --after after
```

If later steps are available, turn them off in both runs when reproducing this transition.
