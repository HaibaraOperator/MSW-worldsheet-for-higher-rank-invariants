# Polar coverage through rank ten

[Modular guide](README.md) · [Rebuild and check](polar_coverage.py) · [Main assumptions](PERIODS.md) · [Rank-eight and rank-nine expansions](EIGHT.md)

This view combines the [restricted calculation](RESTRICTED.md), [lifted-section hypotheses](LIFT.md) and, on X6, all six [degree-six predictions](SEXTIC_SIX.md). It leaves the original files unchanged. All three models use the MSW completion and geometric inputs without any GV/PT index data or wall crossing. The optional conditions are hypotheses. Numerical entries are conditional on their respective sources.

| Model | Polar positions | Main numerical | Added by optional geometry | Nonzero | Zero | Unresolved | Independent inputs through rank 10 |
|---|---:|---:|---:|---:|---:|---:|---:|
| X5 | [15,811](../../../data/X5/modular/combined_polar.csv) | 4,068 | 191 | 1,287 | 2,972 | 11,552 | [10,957](../../../data/X5/modular/combined_counts.csv) |
| X6 | [6,149](../../../data/X6/modular/combined_polar.csv) | 1,668 | 55 | 639 | 1,084 | 4,426 | [4,246](../../../data/X6/modular/combined_counts.csv) |
| X8 | [3,182](../../../data/X8/modular/combined_polar.csv) | 855 | 77 | 422 | 510 | 2,250 | [2,207](../../../data/X8/modular/combined_counts.csv) |

## Reading a position

Use `X,r,d,j` to join the tables. Each row represents one folded charge and one negative power, with exponent `q_power`. The integer index `Omega` and the rational index `bar_Omega` are blank wherever the index remains unknown. A written zero is a calculated value. The `multicover` column can be determined separately from lower ranks. Recomputing all covers fixes three extra corrections on X5 and four on X6 relative to `restricted_polar.csv`.

The `numeric_layer` column identifies where an absolute value first appears. The values `main`, `restricted`, `lift` and `sextic_six` correspond to `polar.csv`, `restricted_polar.csv`, `lift_equations.csv` and `sextic_six.csv`. The value `open` includes both independent inputs and dependent expressions with unknown arguments. The two status columns preserve the earlier classification even when a later calculation supplies a number. The `lift_equation` flag includes symbolic equations. On X5, `review_fibre_Omega` records the alternative value for each of the [nine disputed sign choices](SUPPORT_SIGN.md). The primary columns retain the original convention.

## What remains

The `new_inputs` count holds lower ranks fixed. It can be smaller than the number of unresolved positions, since the same input can affect several coefficients. On X6 the six additional predictions remove two inputs, one at rank three and one at rank six. The first two ranks have all-order expressions under the stated assumptions. Every higher rank here still has independent polar data to determine.

Run `python polar_coverage.py` in this directory to check all positions, counts and known covers. Add `--output scratch` to write the two CSVs under `scratch/X5`, `scratch/X6` and `scratch/X8`.
