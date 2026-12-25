# Additional equations from lifted sections

[Guide](README.md) · [Generator and reader](lift.py) · [Underlying polar tables](RESTRICTED.md) · [Map test](../fixed_msw/CALCULATION.md#fixed-charge-map-test)

These **conditional** equations supplement the combined polar system. They give 12 further numerical candidates and 118 relations involving curve factors. Together they remove 95 independent inputs across the three models. No GV/PT data or comparison between stability chambers is used. The previous tables and the [nine open X5 sign comparisons](SUPPORT_SIGN.md) are unchanged.

| Model | New equations | Numerical | Inputs removed | Remaining through rank 10 | Files |
|---|---:|---:|---:|---:|---|
| X5 | [48](../../../data/X5/modular/lift_equations.csv) | 7 | 35 | 10,957 | [Terms](../../../data/X5/modular/lift_terms.csv) · [Pivots](../../../data/X5/modular/lift_pivots.csv) · [Tests](../../../data/X5/modular/lift_tests.csv) · [Counts](../../../data/X5/modular/lift_summary.csv) |
| X6 | [45](../../../data/X6/modular/lift_equations.csv) | 2 | 35 | 4,248 | [Terms](../../../data/X6/modular/lift_terms.csv) · [Pivots](../../../data/X6/modular/lift_pivots.csv) · [Tests](../../../data/X6/modular/lift_tests.csv) · [Counts](../../../data/X6/modular/lift_summary.csv) |
| X8 | [37](../../../data/X8/modular/lift_equations.csv) | 3 | 25 | 2,207 | [Terms](../../../data/X8/modular/lift_terms.csv) · [Pivots](../../../data/X8/modular/lift_pivots.csv) · [Tests](../../../data/X8/modular/lift_tests.csv) · [Counts](../../../data/X8/modular/lift_summary.csv) |

Here “remaining” counts rational coordinates first used at each rank, with all lower ranks fixed. Numerical totals include zeros and the conditional estimates.

| Rank | X5 numerical | X5 remaining | X6 numerical | X6 remaining | X8 numerical | X8 remaining |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 7 | 0 | 4 | 0 | 4 | 0 |
| 2 | 36 | 0 | 19 | 0 | 14 | 0 |
| 3 | 58 | 37 | 29 | 14 | 21 | 10 |
| 4 | 117 | 121 | 51 | 54 | 31 | 33 |
| 5 | 205 | 268 | 82 | 113 | 45 | 71 |
| 6 | 352 | 564 | 140 | 234 | 72 | 131 |
| 7 | 509 | 1,010 | 202 | 398 | 106 | 225 |
| 8 | 731 | 1,773 | 298 | 696 | 153 | 360 |
| 9 | 956 | 2,796 | 378 | 1,065 | 209 | 554 |
| 10 | 1,288 | 4,388 | 514 | 1,674 | 277 | 823 |

The separate [X6 degree-six analysis](SEXTIC_SIX.md) supplies six further candidates, including a rank-three value with an additional assumption on the two orientations. These are excluded from the counts above.

## Geometry and limits

The earlier optional [rank-zero test](RANK_ZERO.md) stopped when it saw other numerical signatures. We now examine the signatures separately. We keep the original rank-zero constant on X5 and use the zero-correction **hypothesis** on X6 and X8. For the particular charge, `tested_gamma` gives the largest point on the earlier 17-point grid that also works. All stored tests use zero. Curve factors inferred from other charges require their own hypotheses.

Use $2d<kr$ and the [section argument](../fixed_msw/CALCULATION.md#the-surface-ideal-presentation) on the CM side. Each `lift_tests.csv` lists all signatures still within budget, with the loss already spent and the allowance left. Any unclassified map, positive pole in the untwisted case, failed lift or failed strict inequality stops this test for the sector.

* A full untwisted map has $x=0$ and $y=d$. Check positive width, the strict proper-support inequalities and $2P(b)<rb$ for $1\le b\le d$.
* In the twisted case the hyperplane deficit for the degree-$x$ curve must exceed the allowance. A hyperplane containing this curve gives a section in the untwisted orientation, after extension across the finite defect. This works also when $y>0$.
* For a primitive kernel require $x=0$ and put $h=d-k(r-1)-y$. Test every distribution of the allowance between the CM cost and the finite defect by [`proper_lift`](../fixed_msw/bounds.py). The primitive evaluation and first-cohomology tests must both pass. For a proper image we require $x=y=0$. A unit on the degree-$(r-1)$ image would have slope $-(r-1)/2>-r/2+d/(kr)$.

We use the [genus bound](../fixed_msw/CALCULATION.md#genus-and-hyperplane-containment) on auxiliary curves through degree $10k$. The following refinement depends on the earlier support thresholds through rank seven and on minimality in the residual sequence. These geometric inputs are hypotheses of the extension. The calculation checks the resulting inequalities. It does not prove the thresholds.

For the first equation of degree $a$ on a curve of degree $n$, write $U_a(n)$ for the upper estimate on $g-1$. Take $U_1(n)=P(n)$. For $2\le a\le7$ take the smaller of the Hilbert tail bound and the maximum of the following possibilities.

1. For the semistable ideal use $an/2+n^2/(2ka)-E_a(n)$, rounded down. Start $E_a$ at the original bound in the folded residue of $n$. Also minimize over every integral equal-slope split $x=bn/a-kb(a-b)/2$, using $E_b(x)+E_{a-b}(n-x)+kab(a-b)/8$. The last term is the cubic difference at equal slope.
2. For each strict split $0<x<bn/a-kb(a-b)/2$ use $U_b(x)+(a-b)x+U_{a-b}(n-x)$. Each residual part must require its indicated equation degree. A lower equation times the equation of the other part would cut out a containing surface below degree $a$. This argument uses an annihilating product in the residual exact sequence and requires the same bound after removal of finite torsion.

Include the no-equation case through degree seven by the tail at eight. Intersect with the original nonconstant-function or nonpencil-slice bound. The induction uses the complete pencil bound at degree $n$ and the smaller degrees for residual parts. The code verifies a strictly positive off-hyperplane deficit at each degree and takes the stronger of this estimate and any previously justified special case.

## From support to a signed index

The [shared signed incidence hypothesis](SHARED.md#hypothesis-and-scope) must extend to these rows. It includes the net weight after any evaluation failure, the local factorization, and independence of the ambient rank. For a single ideal the proposed value is
$$
 \bar\Omega_{r,d}[j]=(-1)^{V-1}(V-i)\sum_{a=0}^i B_d(a)\,p_{i-a},\qquad
 V=m_r-rd+P_d,\quad i=j-\lfloor E_0\rfloor .
$$
The program checks that every multicover is zero. On X5 at $(4,6,10)$ the possible double cover comes from an explicitly vanishing pole. It gives the conditional value $-71790402990000$ after imposing [`B_6(3)`](QUINTIC_SIX.md). The gap and lift tests alone do not certify the local weights. The same caveat applies to the [degree-ten](QUINTIC_TEN.md), [degree-fifteen](SCROLL.md) and [octic](OCTIC_THREE.md) inputs.

For the two new X6 values the [degree-three evaluation argument](INCIDENCE.md#single-ideal-ranges) also works at $r=5$, $i=4,5$. The full pencil has linear generators and the maximum standard weight for at most five marks is four. In the other case the projected quotient omitted by the first two generators has length at most $i-3\le2$. The remaining generator has twist four, so $r-4=1$ suffices. The first two generators have initial deficiency at most $i-3$ in twist two, which drops to zero by twist five. This addresses the evaluation only.

## Using the equations

Each `parameter` is a former independent index from `restricted_coordinates.csv`. Sum the rows of `lift_terms.csv` for it, multiplying each coefficient by the named curve variable if present. A blank numerical field is unresolved. A `pivot` marks a first use of a new or earlier curve variable. The diagonal is nonzero. Other curve variables in that row have smaller loss. `lift_pivots.csv` includes the old position if the variable has moved. Thus some new equations first replace one free coordinate by another. A repeated use or numerical value gives an actual reduction.

Run `python lift.py --dest rebuilt` from this directory to regenerate all fifteen files. The program checks 143, 76 and 42 old non-seed rows respectively plus 42, 24 and 12 seed rows. These checks share geometric inputs. Two signed substitutions at each rank reproduce the unsimplified incidence calculation. The independent witnesses in [the combined system](RESTRICTED.md) still apply to every modular pivot.

```python
from lift import folder, schema, lift
src = folder("X5")
required = schema(src, r=7)  # coordinate name to first (r,d,j)
# Supply an integer for each name, with no defaults.
u = lift(src, values, r=7)
```

The result `u` is an assignment in the original independent index variables. This routine does not choose any of the remaining physical inputs.
