# Applying the fixed X5 corrections to the modular families

[Combined inputs](COMBINED.md) · [Origin of the changes](DUAL.md#scope-and-signs) · [Reader](read_combined.py) · [Transfer calculation](fixed_delta.py)

The earlier modular families use the fixed indices in `polar.csv`. The geometric and GV branches of `combined` use the same nine [fixed corrections](../../../data/X5/modular/dual_revisions.csv) on X5, one at rank six and two per rank from seven to ten. The other revisions are changes in the values assigned to free variables. At fixed values of those variables, changing a fixed pole also changes the modular solution in higher grades and ranks.

| Response | Polar pivots | Further orders per sector | Dependence of the correction |
|---|---:|---:|---|
| [Rank 6](../../../data/X5/modular/r6_fixed_delta.csv) | 4 | 15 | Constant |
| [Rank 7](../../../data/X5/modular/r7_fixed_delta.csv) | 4 | 9 | Constant |
| [Rank 8](../../../data/X5/modular/r8_fixed_delta.csv) | 6 | 5 | Constant |
| [Rank 9](../../../data/X5/modular/r9_fixed_delta.csv) | 6 | 0 | Constant and linear in the 37 rank-three variables of the original family |
| [Rank 10](../../../data/X5/modular/r10_fixed_delta.csv) | 5 | 0 | Constant and linear in 37 rank-three and 122 rank-four variables |

Each row adds `delta_Omega` times the indicated parameter. A blank parameter means a constant. At directly changed poles add the original fixed changes once. The tables above contain only the induced changes. No proper divisor through rank ten can have rank six, so multicover terms stay unchanged. At rank ten the 800 terms contain one constant and 159 linear terms per pivot. The two direct changes remain separate.

## Evaluation with explicit inputs

The [reader](read_combined.py) applies the substitutions, the fixed shifts and their induced corrections. It checks every known integer and rational polar value and recomputes all divisors. It evaluates all three models through [rank ten](TEN.md).

To get the list of coordinates, run `python -B read_dual.py X5 7 --combined --gv --basis` in this directory. Provide one integer per coordinate in a CSV with columns `coordinate,value`. The assignment must include every coordinate at the requested terminal rank. The reduced coordinates can change when that rank changes. For example,

```sh
python -B read_combined.py X5 7 --gv --values chosen.csv --output evaluated.csv
python -B read_combined.py X6 10 --sample --extended
```

The second command uses a nonphysical test assignment. Omit `--gv` from both the coordinate query and the evaluation for the geometric branch alone. The `--extended` option adds the available nonpolar orders through rank eight. An evaluated assignment retains the status of each polar position. Only `numeric` is independent of the choice under these hypotheses.

## Derivation and checks

Use the [adjoint interpolation](RESPONSE.md) in the original pivot basis. At each rank subtract the part supported on the independent poles. Pair this part with the actual fixed changes and contract the remaining functional against the lower-rank operators. Continue down to six. Two changed factors cannot occur together before rank twelve. Through rank eight the remaining total rank in a nonlinear term is at most two, with the original low-rank solution held fixed. At rank nine it can be three. The additional bilinear kernel coupling ranks six and three supplies the linear terms at rank nine. At rank ten the remaining weight can be four. The input of rank six at $(13,23)$ shifts by $10\,165\,427\,637\,500$, giving the additional pairings with both ranks three and four. See [the two rank-ten checks](TEN.md#x5).

The calculation checks two choices of the auxiliary lattice on the full range of varying columns. The generated operators are truncated at the earliest variable exponent. The changed fixed poles are within that range, as checked in each rank. All published linear responses from ranks six and above are recovered for the pivot rows. Repeating the mixed calculation with the extra rank-six column preserves both pivot sets and reproduces all 128,538 previous mixed rank-nine responses. No curve data enter this linear propagation.

To regenerate the differences through rank nine, follow the [build instructions](README.md) through the [three-step operators](BLOCKS.md), including both variants of the rank-nine kernel at depth zero. Copy `dual_revisions.csv` and the response CSVs into `basis/X5/` if needed, then run `python -B fixed_delta.py --lib bands.dll`. The reader needs only the committed tables and the Python standard library.
