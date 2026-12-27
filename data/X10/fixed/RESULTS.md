# X10 fixed-polarization calculation through rank 10

[Geometric poles](extended_poles.csv) · [With GV](gv_poles.csv) · [Disagreements](extended_changes.csv) · [Rank four](BOUNDARY.md) · [Method](METHOD.md) · [Reproduce](../../../code/python/x10_fixed/REPRODUCE.md)

**The full polar series remains undetermined.** The fixed geometric calculation gives conditional numerical values for **419 of 970** polar entries. Allowing GV inputs in the fixed-flag equations gives **572 of 970**. Both counts include 111 zero entries. Both calculations use the worldsheet completion and the same earlier geometric inputs. Neither calculation uses a formula transporting the index between stability conditions.

Rank 4 is the first unresolved rank. In the GV calculation 22 of 26 values are numerical. The others depend on **2 independent integers** after the modular relation and the degree-26 equation. The [explicit formulas](constrained_rank4.csv) make it possible to substitute future determinations directly.

## Coverage

The 35 series use charge conjugation. The starting column counts the previously derived fixed-geometry entries used here. It is a separate stage from the [published direct series through rank 50](../X10.csv). These snapshots overlap and their counts must not be added. The two free columns count integral parameters after the respective relations. Blank values in the pole tables are unknown. A printed zero is a prediction.

| Rank | Polar | Start | Geometry | Free | With GV | Open with GV | Free with GV |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 2 | 2 | 2 | 0 | 2 | 0 | 0 |
| 2 | 7 | 7 | 7 | 0 | 7 | 0 | 0 |
| 3 | 11 | 11 | 11 | 0 | 11 | 0 | 0 |
| 4 | 26 | 15 | 19 | 6 | 22 | 4 | 2 |
| 5 | 37 | 16 | 18 | 19 | 18 | 19 | 19 |
| 6 | 71 | 24 | 31 | 39 | 31 | 40 | 39 |
| 7 | 98 | 31 | 45 | 52 | 50 | 48 | 47 |
| 8 | 165 | 49 | 71 | 93 | 92 | 73 | 72 |
| 9 | 217 | 59 | 88 | 128 | 131 | 86 | 85 |
| 10 | 336 | 85 | 127 | 208 | 208 | 128 | 127 |
| **All** | **970** | **299** | **419** | **545** | **572** | **398** | **391** |

The [geometric ranges](extended_ranges.csv) and [ranges with GV](gv_ranges.csv) give the last contiguous grade reached, the first gap and any later numerical entries. At rank 10 there are six residues after charge conjugation. In increasing order of the degree representative, the last contiguous grades with GV are 34, 35, 34, 34, 34, 31. The last polar grade is 55 in all six.

## What changes when GV data are used?

There are 273 [additional predictions](new_poles.csv) beyond the starting entries. Of the 120 additional positions reached in both calculations, **97 agree and 23 differ**. The remaining 153 have an evaluation only with GV. The two branches should be kept separate. An agreement may reflect a shared geometric assumption. The list of [signed contributions](pieces.csv) uses the same position and method labels. The proof column of the new-pole table names a case file inside the [calculation archive](../../../code/python/x10_fixed/calculation.zip).

The [curve comparison](curve_check.csv) finds six differences in 163 overlapping coefficients. [Perturbation tests](curve_response_summary.csv) measure sensitivity to those differences with previously supplied MSW inputs fixed. A separate issue is already visible at rank 4. The charged grade-five geometric estimate is 154,401,045,614. The degree-23 and degree-25 calculations both give 154,401,569,088 under the flag hypotheses. The discrepancy of 523,474 remains unresolved. No averaging or automatic substitution between branches is made.

## Coefficients through grade 64

Each compressed file has 2,275 records. It includes every grade 0 through 64 for each series, even when the coefficient is unknown. A coefficient depending on a parameter is an exact polynomial under the stated hypotheses, not a numerical prediction. Each record gives the primitive integer index and the rational multicover index. At ranks 1–3 all 325 records are numerical in each branch.

| Inputs | Numerical through grade 64 | Symbolic | Coordinates | Exact formulas |
|---|---:|---:|---|---|
| Geometry | 724 | 1551 | [545 inputs](extended_inputs.json) | [JSON Lines, gzip](extended_through64.jsonl.gz) |
| With GV | 877 | 1398 | [391 inputs](constrained_inputs.json) | [JSON Lines, gzip](constrained_through64.jsonl.gz) |

The [geometric index](extended_index64.csv) and [index with GV](constrained_index64.csv) give each coefficient's parameter count. The second file also indicates which expressions involve the degree-26 parameter. Use the [reader](../../../code/python/x10_fixed/coefficients.py) to specialize any subset of the integral coordinates. Values are encoded as strings in the polynomial files to preserve exact large integers and fractions.

## Interpretation

The worldsheet constrains the flux sectors, continuum contribution, modular anomaly and homogeneous ambiguity. Its compact sector still needs geometric data. The [rank-by-rank inverse](inversion_inverse.jsonl.gz) gives a conditional way to use additional curve data. Its existence does not supply the missing right-hand sides. The rank-one inversion in [Alexandrov, Feyzbakhsh, Klemm, Pioline and Schimannek, section 4.2](https://arxiv.org/pdf/2301.08066#page=28) uses wall crossing and does not provide this higher-rank step.

The underlying assumptions include the surface and curve support bounds, completeness and signed weighting of the fixed strata, the identification of ordinary flag residues with rational MSW coefficients, and the chosen modular completion. The earlier 299 inputs, geometric low-rank expansions and modular polynomial basis are supplied in the archive. Earlier work included comparisons with other determinations. This is a reconstruction subject to those assumptions, with no claim of blind validation.
