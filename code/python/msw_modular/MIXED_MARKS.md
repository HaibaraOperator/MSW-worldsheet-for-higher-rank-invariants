# One and two marks on the mixed cubic

[Unmarked family](MIXED_CUBIC.md) · [Marked net](MARKED_NETS.md) · [Support and incidence calculation](mixed_marks.py) · [Polynomial verification](mixed_marks_check.py) · [Combined tables](COMBINED.md)

Five new conditional geometric equations remove five independent inputs through rank ten. They change 206 geometric polynomials. In the optional GV calculation the two new X5 curve coefficients give **29 more numerical MSW indices** and change 101 other polynomials. No wall-crossing identity is used. The X8 two-mark test fails and is excluded.

| Model | Degree | Losses used | Reduced equations | With GV | Affected MSW positions |
|---|---:|---:|---|---|---|
| X5 | 35 | 51, 52 | [Two equations](../../../data/X5/modular/mixed_marks_reduced.csv) | [Two new curve values](../../../data/X5/modular/mixed_marks_gv.csv) | [112 geometry, 130 GV](../../../data/X5/modular/mixed_marks_changes.csv) |
| X6 | 21 | 31, 32 | [Two equations](../../../data/X6/modular/mixed_marks_reduced.csv) | [Two checks](../../../data/X6/modular/mixed_marks_gv.csv) | [61 geometry](../../../data/X6/modular/mixed_marks_changes.csv) |
| X8 | 14 | 21 | [One value](../../../data/X8/modular/mixed_marks_reduced.csv) | [One check, one failure](../../../data/X8/modular/mixed_marks_gv.csv) | [33 geometry](../../../data/X8/modular/mixed_marks_changes.csv) |

| X5 rank | Folded degrees with new numerical values after GV | Number | Changed polynomials after GV |
|---|---|---:|---:|
| 8 | 5 at grades 66 and 67 | 2 | 0 |
| 9 | 10 through 15, two grades each | 12 | 14 |
| 10 | 15 through 21, two grades each, and 22 at grade 122 | 15 | 87 |

Rank eight on X5 now has no remaining curve variable in the optional GV polar equations. Its 1,138 new independent MSW indices remain open. In geometry the two X5 equations involve other curve factors. Their reduction in the dimension first appears at rank nine. On X6 the [rank-eight threshold](ORDER_RANK.md) in geometry falls to 43 complete orders.

## Geometric hypotheses and support

Put $n=7k$, $i=10k+j$ with $j=1,2$, and $k=H^3$. These calculations assume the signed fixed-polynomial rules of the [first mixed cubic](MIXED_CUBIC.md), including the compact boundary. In addition, assume the new marked strata are exhausted by the indicated quotients, with the same sign through collisions, nonproper matrices and common-plane degenerations. The short and long descriptions of the same boundary must be counted once. This extension requires a local geometric proof. The following support tests are necessary for this prescription and do not prove the exhaustion or signs.

The hyperplane contribution uses residuals through $3k-1$. Include the short quadrics and the ordered flags of the [short-cut calculation](QUADRIC_CUTS.md). At the target genus minus one $18k-j$, the only surviving unstable first-cubic split has degrees $(2,1)$ and kernel charge $3k$. Apply the full-prefix growth tests and the weighted section bounds to first equations of degrees four through ten. At both losses all such tests pass. The Hilbert tail bounds later equations. The semistable cubic projection test has an extra complementary-curve case precisely at $(k,j)=(2,2)$.

| Model | Support | Splits | Prefix tests | Short weights | Ordered flags | Net | Matrix |
|---|---|---|---|---|---|---|---|
| X5 | [Height](../../../data/X5/modular/mixed_marks_height.csv) | [Splits](../../../data/X5/modular/mixed_marks_splits.csv) | [11 profiles](../../../data/X5/modular/mixed_marks_prefix.csv) | [Weights](../../../data/X5/modular/mixed_marks_weights.csv) | [Flags](../../../data/X5/modular/mixed_marks_nested.csv) | [Net](../../../data/X5/modular/mixed_marks_net.csv) | [Matrix](../../../data/X5/modular/mixed_marks_matrix.csv) |
| X6 | [Height](../../../data/X6/modular/mixed_marks_height.csv) | [Splits](../../../data/X6/modular/mixed_marks_splits.csv) | [1 profile](../../../data/X6/modular/mixed_marks_prefix.csv) | [Weights](../../../data/X6/modular/mixed_marks_weights.csv) | [Flags](../../../data/X6/modular/mixed_marks_nested.csv) | [Net](../../../data/X6/modular/mixed_marks_net.csv) | [Matrix](../../../data/X6/modular/mixed_marks_matrix.csv) |
| X8 | [Height](../../../data/X8/modular/mixed_marks_height.csv) | [Splits](../../../data/X8/modular/mixed_marks_splits.csv) | None needed | [Weights](../../../data/X8/modular/mixed_marks_weights.csv) | [Flags](../../../data/X8/modular/mixed_marks_nested.csv) | [Net](../../../data/X8/modular/mixed_marks_net.csv) | [Matrix](../../../data/X8/modular/mixed_marks_matrix.csv) |

For the split term, convolve the signed outer widths with the net excess over the ordinary hyperplane count,
$$
 \sum_{a=0}^j W(7k,3k,a)\,\Delta_{3k}(k+j-a).
$$
The net excess is the `additional` column in `marked_nets.csv`. This step inherits its assumptions on vertical pairs.

## The marked matrix count

Write $s=h^0(H)$, $t=h^0(2H)$, $e=e(X)$, $R=3t-s$, $G=\binom{s}{3}$, $A=\binom{s-1}{3}$ and $B=\binom{s-2}{3}$. Let $\epsilon=(-1)^{2s+3t-10}$. Over a three-space of linear forms $\ell$ the quadratic column $Q$ is taken modulo $\ell L$ and scaling. A cyclic quotient of the dualizing module up to twist imposes $a\ell+bQ=0$ on the marked scheme for a generating row $(a,b)$. The calculation counts these incidences on the compact presentation.

At one point the evaluation of $\ell$ is nonzero for Euler weight $G-A$. Proportionality imposes two conditions on $Q$. On the vanishing stratum the quotient with $b=0$ is automatic, and $Q(p)=0$ gives a further affine family of rows of Euler number one. This gives
$$
 M_1=\epsilon e\big((G-A)(R-2)+A(2R-3)\big).
$$

For two different projected points classify the three-space by whether it vanishes at neither, one or both. In the second case a row with $b=0$ at the vanishing point imposes only the two conditions at the other point, while a row with $b\ne0$ adds three. For two vanishing points sum over the four choices. For a tangent scheme use the two charts of the quotient row over the dual numbers. If the linear evaluation vanishes only on the reduced point, the unit-$b$ chart gives $R-5$ and the remaining chart has Euler weight one. If the whole jet vanishes the two weights are $R-6$ and $R$. The split punctual quotient requires both columns to vanish at the point. The resulting weights are
$$
 \begin{aligned}
 D&=(G-2A+B)(R-4)+2(A-B)(2R-7)+B(4R-12),\\
 T&=(G-B)(R-4)+B(2R-6),\\
 S&=A(R-3).
 \end{aligned}
$$
For vertical pairs, linear evaluations coincide. On X6 the quadrics still separate the pair. Replacing the independent evaluations by the common one adds $(A-B)(R-2)$. On X8 the quadrics also have equal evaluations, giving the trial correction $2(G-A)+3A$ in addition. With $v=0,e,4$ on X5, X6, X8 respectively, the ordinary compact count is
$$
 M_2=\epsilon\left[\frac{e(e-1)}2D+3eT+eS+
 v\left((A-B)(R-2)+\mathbf 1_{X8}(2(G-A)+3A)\right)\right].
$$
The formula for the geometric branch uses only the preceding geometric curve equations. On substitution of the optional series the two X6 tests and the first X8 test agree. These checks can share lower inputs and motivated the boundary analysis. At X8 loss 22 the series exceeds this prediction by **954**. The companion support case is a possible source of missing contributions. The calculation does not identify the cause or use the discrepancy as a fitted term. The failed prediction is retained in `constant` with status `open` and an empty `B` field. The earlier optional series value is unchanged.

## Reproduction

```sh
python -B mixed_marks.py --gv
python -B combined.py --gv --verify --without-mixed-marks --dest before
python -B combined.py --gv --verify --without-linked-mark --dest after
python -B mixed_marks_check.py --before before --after after
```

The generator computes the geometric equations first. Omit `--gv` for geometry alone. The verifier substitutes the reduced equations into the old polynomials and checks each term, the unchanged rows, and the integer values. The [X5](../../../data/X5/modular/mixed_marks_sensitivity.csv), [X6](../../../data/X6/modular/mixed_marks_sensitivity.csv) and [X8](../../../data/X8/modular/mixed_marks_sensitivity.csv) files give the response to a change of each curve coefficient. An empty multiplier variable denotes a constant. The X5 substitution also acts on the earlier affine GV recursion. Its raw files retain the inputs of that historical stage.
