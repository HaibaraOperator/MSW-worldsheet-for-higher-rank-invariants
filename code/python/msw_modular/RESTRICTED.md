# Combining the optional geometry

[Guide](README.md) · [Program](restricted.py) · [Main polar equations](PERIODS.md) · [Rank 8–10 formulas](UPPER.md)

The optional [lifted-section extension](LIFT.md) gives 12 additional numerical candidates and lowers the totals of remaining coordinates to 10,957, 4,248 and 2,207 respectively. The tables below describe the system before this extension.

See the [support sign comparison](SUPPORT_SIGN.md) for nine X5 inputs under review. The combined branch uses the stored values for these entries.

The five files below give a single, stronger set of boundary conditions. They leave the main files unchanged. All numerical values rely on the geometric and modular assumptions of their sources. There is no GV/PT index input or comparison between chambers.

| Model | All positions through rank 10 | Rank counts | Remaining inputs | Shared-curve polynomials | Sensitivity of each modular pivot |
|---|---|---|---|---|---|
| X5 | [15,811](../../../data/X5/modular/restricted_polar.csv) | [Summary](../../../data/X5/modular/restricted_summary.csv) | [10,992](../../../data/X5/modular/restricted_coordinates.csv) | [Terms](../../../data/X5/modular/restricted_terms.csv) | [31 rows](../../../data/X5/modular/restricted_witness.csv) |
| X6 | [6,149](../../../data/X6/modular/restricted_polar.csv) | [Summary](../../../data/X6/modular/restricted_summary.csv) | [4,283](../../../data/X6/modular/restricted_coordinates.csv) | [Terms](../../../data/X6/modular/restricted_terms.csv) | [16 rows](../../../data/X6/modular/restricted_witness.csv) |
| X8 | [3,182](../../../data/X8/modular/restricted_polar.csv) | [Summary](../../../data/X8/modular/restricted_summary.csv) | [2,232](../../../data/X8/modular/restricted_coordinates.csv) | [Terms](../../../data/X8/modular/restricted_terms.csv) | [14 rows](../../../data/X8/modular/restricted_witness.csv) |

The table counts new independent rational coordinates at rank $r$ with lower ranks fixed. Columns headed “numerical” include zeros. A pole expressed as a nonconstant polynomial is still of unknown value. Solving several such rows in terms of one coordinate can reduce the number of inputs without supplying an absolute value.

| Rank | X5 numerical | X5 remaining | X6 numerical | X6 remaining | X8 numerical | X8 remaining |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 7 | 0 | 4 | 0 | 4 | 0 |
| 2 | 36 | 0 | 19 | 0 | 14 | 0 |
| 3 | 58 | 37 | 29 | 14 | 21 | 10 |
| 4 | 116 | 122 | 51 | 54 | 31 | 33 |
| 5 | 203 | 270 | 80 | 115 | 45 | 71 |
| 6 | 351 | 567 | 140 | 235 | 71 | 132 |
| 7 | 508 | 1,015 | 202 | 403 | 104 | 227 |
| 8 | 730 | 1,780 | 298 | 703 | 153 | 363 |
| 9 | 955 | 2,805 | 378 | 1,075 | 209 | 562 |
| 10 | 1,288 | 4,396 | 514 | 1,684 | 277 | 834 |

## Which conditions are combined

* Start with all [primary assumptions](README.md), including the [extended local incidence calculation](INCIDENCE.md), [low pencils](LOW_PENCILS.md), [marked cubic](MARKED_CUBIC.md) and the four conditional X5 rank-two values.
* On X5 impose the [shared equations](SHARED.md) with the [degree-five calculation](QUINTIC_FIVE.md), its [genus-one specialization](ELLIPTIC.md), the [degree-six graph calculation](QUINTIC_SIX.md), the [degree-nine calculation](NINE.md), the [degree-ten calculation](QUINTIC_TEN.md) and the [degree-15 calculation](SCROLL.md). This eliminates 720 inputs. Of the 908 affected slots, 184 become numerical. The others depend on 188 shared coordinates.
* On X6 and X8 use the [stronger rank-zero hypothesis](RANK_ZERO.md) and the [two-mark cubic candidates](CUBIC_TWO.md). The stronger system already contains the shared equations. Counting it once removes 182 and 70 inputs respectively, including one rank-three input per model.
* On X8 also use the [marked degree-three calculation](OCTIC_THREE.md) through loss twelve. This eliminates ten further inputs and supplies 29 additional numerical candidates, and the [degree-four calculation](OCTIC_FOUR.md) adds one elimination and five more candidates. The combined reduction is 81. The source `octic_four` takes precedence over `octic_three` for the mixed rows.

## Reading the files

`restricted_polar.csv` preserves `fixed`, `conditional` and `modular` values of the main file. Additional numerical candidates carry status `additional`. Each `input` is an ordinary unknown integer index. Each `polynomial` is the sum in `restricted_terms.csv` for its parameter. Multiply the coefficient by each nonempty factor field. `dependent` marks a pivot of the modular equations in `weights.csv` and `moments.csv`. Blank numerical fields are unknown. The program recomputes charge divisions, so sometimes the multicover becomes known even when the index stays undetermined.

Each row of `restricted_coordinates.csv` represents one free index `u` or one shared curve input `b`. For `b` the position is its first triangular pivot. The pivot value differs from the coordinate by the terms and diagonal in the [shared calculation](SHARED.md). The active coordinates have a triangular polynomial inverse over the rationals because the original pivot coefficients are nonzero and substituting known factors preserves each remaining diagonal. The program checks two signed assignments and every initial rank segment against that system.

## Why the modular equations do not yet give a unique answer

In `restricted_witness.csv` choose the given parameter and increase it by one. Keep lower ranks, shared coordinates and all other independent inputs at this rank fixed. This coordinate enters no shared equation. Its own pole increases by one and the lower-rank periods and covers are unchanged. In a normalized modular equation the corresponding pivot changes by the negative of its input weight. The program checks the pivot identity matrix and writes a nonzero response for **every** dependent pole. For example, on X5 changing `u_10_0_103` by one changes the degree-one grade-229 pivot by one. This is an exact direction in the rational polar system. The full change of the homogeneous modular form can be recovered with the principal-part inverse. One change can affect several pivots.

This test concerns the stated equations at the given rank. It does not prove that two physical theories exist, or that no further geometric or arithmetic restriction can fix the poles. Congruences and integrality away from the polar range may matter.

## Reproduction

Run `python restricted.py --dest rebuilt` from this directory. Only the Python standard library is needed. To lift a full assignment of restricted coordinates through rank `r` into the original parameters, use

```python
from restricted import expand, folder
u = expand(folder("X5"), inputs, r=6)
```

Here `inputs` is a dictionary from the required coordinate names to integers. Omitted or extraneous names are errors. Use the result in the coefficient-family readers. At ranks where raw periods are still present the periods also need evaluation.
