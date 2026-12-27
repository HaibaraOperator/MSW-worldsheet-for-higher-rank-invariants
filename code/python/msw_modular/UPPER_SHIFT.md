# Changes in the series with the first six ranks fixed

[Calculator](upper_shift.py) · [Polar coordinates](COMBINED.md) · [Cusp basis](CUSP.md) · [Absolute coefficient polynomials](UPPER_SERIES.md)

Given two assignments in the **same** branch, this calculator returns their exact difference at every pole and the first ten nonnegative orders in every sector at ranks seven through ten. It requires agreement of the underlying polar inputs through rank six. This approach eliminates the common undetermined contribution by subtraction. It does not provide an absolute physical index without a base value.

The example CSVs use **artificial signed inputs**. They show $\Delta\Omega$ only. There are 1,800 nonnegative positions per branch. Of these, 1,221 extend beyond the range with stored absolute coefficient polynomials, including all 530 rank-ten positions. All positions here are counted by $(r,d,j)$, irrespective of whether the particular example difference vanishes.

| Model | Geometry test | Optional GV test | Total nonnegative | Further positions | Rank ten | Checks including poles |
|---|---|---|---:|---:|---:|---:|
| X5 | [CSV](../../../data/X5/modular/upper_shift_combined.csv) | [CSV](../../../data/X5/modular/upper_shift_combined_gv.csv) | 880 | 595 | 260 | [14,318](../../../data/X5/modular/upper_shift_check.csv) |
| X6 | [CSV](../../../data/X6/modular/upper_shift_combined.csv) | [CSV](../../../data/X6/modular/upper_shift_combined_gv.csv) | 540 | 391 | 160 | [5,551](../../../data/X6/modular/upper_shift_check.csv) |
| X8 | [CSV](../../../data/X8/modular/upper_shift_combined.csv) | [CSV](../../../data/X8/modular/upper_shift_combined_gv.csv) | 380 | 235 | 110 | [2,892](../../../data/X8/modular/upper_shift_check.csv) |

## Why the difference is computable

A splitting of total rank at most ten contains at most one varying factor of rank at least seven. Its complementary factors have total rank at most three. Every proper divisor has rank at most five. Consequently the change in the rational series equals the change in the primitive series.

For $7\le r\le10$ propagate the particular term
$$
 C_r=\sum_{s=7}^{r-1}K_{r,s}\,\Delta h_s .
$$
The adjacent operators use the fixed rank-one form. The two-step operators use ranks one and two. In the three-step operator at rank ten, use the stored block computed at the original cubic reference plus the binary kernel paired with the change from that reference to the common rank-three series. This last adjustment matters even when rank three agrees between the two assignments.

The remainder $\Delta h_r-C_r$ has zero anomaly in the chosen representation. Its independent poles are the requested changes of the corresponding polar entries less the poles of $C_r$. Transform those differences to the [normalized polynomial in $J$](CUSP.md), expand with zero anomaly moments and add $C_r$. This also determines the pivot changes. The calculation propagates enough extra grades at earlier ranks for every term that can reach a requested exponent. All these operations use rational arithmetic and check integrality. The method assumes the original modular and splitting equations, with no wall-crossing step or new numerical integration.

| Model | Rank-nine block | Rank-ten blocks |
|---|---|---|
| X5 | [Rows](../../../data/X5/modular/r9_shift_blocks.csv) | [Rows](../../../data/X5/modular/r10_shift_blocks.csv) |
| X6 | [Rows](../../../data/X6/modular/r9_shift_blocks.csv) | [Rows](../../../data/X6/modular/r10_shift_blocks.csv) |
| X8 | [Rows](../../../data/X8/modular/r9_shift_blocks.csv) | [Rows](../../../data/X8/modular/r10_shift_blocks.csv) |

## Reproduction

Run from this directory. The first command regenerates the example files and checks every shared coefficient against a direct subtraction of the two separately evaluated families. The `checked_against_family` field is one when an absolute polynomial was available for this check. The check includes the primitive and rational series. The same construction applies to both branches.

```sh
python -B upper_shift.py 2 3 5 --test-all --dest check
python -B upper_shift.py 5 --before a.csv --after b.csv --dest difference
python -B upper_shift.py 3 --gv --before c.csv --after d.csv --dest difference_gv
```

Here 5, 3, 2 denote X5, X6, X8. Each input has `coordinate,value` columns and must contain every independent coordinate of the rank-ten system in the chosen branch. Use `read_dual.coordinates(src, 10, mode)` to obtain the labels, with `mode` equal to `combined` or `combined_gv`. The program checks the underlying values after substitutions, so changes of shared curve factors are permitted only if the first six ranks remain fixed. A custom run writes `upper_changes.csv` including the polar positions. It refuses to overwrite a prior result. The optional `--archive` mode imports the working lattice sums and is unnecessary for evaluation from the repository.
