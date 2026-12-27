# X10 fixed-polarization calculation through rank 10

[Endpoint geometry](endpoint_poles.csv) · [Endpoint calculation](ENDPOINT.md) · [Section counts](SECTIONS.md) · [With GV](gv_poles.csv) · [Comparison](endpoint_comparison.csv) · [Rank four](BOUNDARY.md) · [Method](METHOD.md) · [Reproduce](../../../code/python/x10_fixed/REPRODUCE.md)

**The full polar series remains undetermined.** The fixed geometric calculation gives conditional numerical values for **454 of 970** polar entries. Allowing GV inputs in the fixed-flag equations gives **580 of 970**. Both counts include 111 zero entries. Both calculations use the worldsheet completion and the same earlier geometric inputs. Neither calculation uses a formula transporting the index between stability conditions.

Rank 4 is the first unresolved rank. In the GV calculation 22 of 26 values are numerical. The four remaining entries depend on **one integer** after the modular relation and two degree-26 equations. The second equation requires the marked-kernel count and the chosen modular continuation. The [explicit formulas](refined_rank4.csv) make it possible to substitute future determinations directly. Two [excluded higher-loss estimates](FRONTIER.md) violate a necessary congruence, even before imposing the second degree-26 equation.

## Coverage

The 35 series use charge conjugation. The starting column counts the previously derived fixed-geometry entries used here. It is a separate stage from the [published direct series through rank 50](../X10.csv). These snapshots overlap and their counts must not be added. The [earlier geometric calculation](extended_poles.csv) uses the previous curve seeds with the latest available support bounds. [Endpoint geometry](ENDPOINT.md) incorporates the width-three and width-four terminal contributions. The two free columns count integral parameters after the respective relations. Blank values in the pole tables are unknown. A printed zero is a prediction.

| Rank | Polar | Start | Earlier geometry | Endpoint geometry | Free at endpoint | With GV | Open with GV | Free with GV |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 2 | 2 | 2 | 2 | 0 | 2 | 0 | 0 |
| 2 | 7 | 7 | 7 | 7 | 0 | 7 | 0 | 0 |
| 3 | 11 | 11 | 11 | 11 | 0 | 11 | 0 | 0 |
| 4 | 26 | 15 | 19 | 19 | 6 | 22 | 4 | 1 |
| 5 | 37 | 16 | 18 | 18 | 19 | 18 | 19 | 19 |
| 6 | 71 | 24 | 32 | 33 | 37 | 33 | 38 | 37 |
| 7 | 98 | 31 | 46 | 48 | 49 | 51 | 47 | 46 |
| 8 | 165 | 49 | 74 | 79 | 85 | 93 | 72 | 71 |
| 9 | 217 | 59 | 91 | 97 | 119 | 133 | 84 | 83 |
| 10 | 336 | 85 | 129 | 140 | 195 | 210 | 126 | 125 |
| **All** | **970** | **299** | **429** | **454** | **510** | **580** | **390** | **382** |

The [geometric ranges](endpoint_ranges.csv) and [ranges with GV](gv_ranges.csv) give the last contiguous grade reached, the first gap and any later numerical entries. At rank 10 there are six residues after charge conjugation. In increasing order of the degree representative, the last contiguous grades with GV are 34, 35, 35, 34, 35, 31. The last polar grade is 55 in all six.

## Higher-order determinant tests

The [wide-line calculation](wide_line.csv) checks four previous leading terms and gives six additional predictions at (6,2,9), (7,1,12), (8,1,19), (9,3,25), (9,4,25) and (10,4,35). The three coordinates are rank, degree representative and polar grade. Each row separates the short contributions, an ordinary count and the correction for two identical lines. See [individual terms](wide_line_terms.csv), [lower-rank weights](wide_line_needs.csv) and the [first missing inputs](endpoint_missing.csv) in the geometric run. The extension assumes the repeated-line incidence and its critical weighting. The geometric run requires all of the indicated lower curve and surface inputs.

## What changes when GV data are used?

There are 281 [additional GV predictions](new_poles.csv) beyond the starting entries. That method catalogue keeps the earlier geometry for reference. Use [the updated comparison](endpoint_comparison.csv) for the endpoint calculation. Of the 155 additional positions reached in both calculations, **130 agree and 25 differ**. The remaining 126 have an evaluation only with GV. The two branches should be kept separate. An agreement may reflect a shared geometric assumption. The list of [signed contributions](pieces.csv) uses the same position and method labels. The proof column of the new-pole table names a case file inside the [calculation archive](../../../code/python/x10_fixed/calculation.zip).

The [initial curve comparison](curve_check.csv) found six differences in its sample of 163. The [updated comparison](endpoint_curve_check.csv) includes 1612 curve terms. [Perturbation tests](curve_response_summary.csv) measure sensitivity to those differences with previously supplied MSW inputs fixed. The updated geometry gives **154,401,569,088** at rank 4, charged grade five. This matches the degree-23 and degree-25 period calculations under the flag hypotheses. The [derivation](ENDPOINT.md) explains the change of 523,474. The [section calculation](SECTIONS.md) also corrects the cubic term at loss six, giving −163,511,575,952,096. A test replacing just the degree-three curve inputs from loss seven in the updated calculation removes all 25 remaining differences on the common domain. The geometric series preserves its own cubic tail.

## Coefficients through grade 64

Each compressed file has 2,275 records. It includes every grade 0 through 64 for each series, even when the coefficient is unknown. A coefficient depending on a parameter is represented by an exact polynomial under the stated hypotheses. Each record gives the primitive integer index and the rational multicover index. At ranks 1–3 all 325 records are numerical in each branch.

| Inputs | Numerical through grade 64 | Symbolic | Coordinates | Exact formulas |
|---|---:|---:|---|---|
| Endpoint geometry | 759 | 1516 | [510 inputs](endpoint_inputs.json) | [JSON Lines, gzip](endpoint_through64.jsonl.gz) |
| Earlier geometry | 734 | 1541 | [535 inputs](extended_inputs.json) | [JSON Lines, gzip](extended_through64.jsonl.gz) |
| With GV, first degree-26 equation | 885 | 1390 | [383 inputs](constrained_inputs.json) | [JSON Lines, gzip](constrained_through64.jsonl.gz) |
| With GV, both degree-26 equations | 885 | 1390 | [382 inputs](refined_inputs.json) | [JSON Lines, gzip](refined_through64.jsonl.gz) |

The [geometric index](endpoint_index64.csv) and [index with GV](refined_index64.csv) give each coefficient's parameter count. The second file also identifies the 1009 primitive expressions involving the remaining rank-four parameter. The [intermediate index](constrained_index64.csv) keeps the earlier two-parameter stage available. Use the [reader](../../../code/python/x10_fixed/coefficients.py) to specialize any subset of the integral coordinates. Values are encoded as strings in the polynomial files to preserve exact large integers and fractions.

## Interpretation

The worldsheet constrains the flux sectors, continuum contribution, modular anomaly and homogeneous ambiguity. Its compact sector still needs geometric data. The [rank-by-rank inverse](inversion_inverse.jsonl.gz) gives a conditional way to use additional curve data. Its existence does not supply the missing right-hand sides. The rank-one inversion in [Alexandrov, Feyzbakhsh, Klemm, Pioline and Schimannek, section 4.2](https://arxiv.org/pdf/2301.08066#page=28) uses wall crossing and does not provide this higher-rank step.

The underlying assumptions include the surface and curve support bounds, completeness and signed weighting of the fixed strata, the identification of ordinary flag residues with rational MSW coefficients, and the chosen modular completion. The earlier 299 inputs, geometric low-rank expansions and modular polynomial basis are supplied in the archive. Earlier work included comparisons with other determinations. This is a reconstruction subject to those assumptions, with no claim of blind validation.
