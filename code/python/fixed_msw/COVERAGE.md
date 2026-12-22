# X5, X6 and X8 through rank 10

[Repository guide](../../../README.md) · [Calculation and assumptions](CALCULATION.md) · [Reproduce](build.py) · [Check](verify.py)

A sector is a conjugate pair at fixed rank and degree. The target is **three nonzero coefficients** of the rational MSW series. Proved zero prefixes are retained in the CSVs and contribute nothing toward that target. The rank-one totals use the longer primitive expansions, with no duplication of their polar terms.

The first count in each rank table includes conditional predictions. The second excludes every grade listed in `qualified_grades`. The next two columns give the degrees still short, including all predictions. The final column lists additional degrees that drop below three if those predictions are removed. A dash means the set is empty. Open grades have no assigned number.

| Model | Total sectors | At least three | Without extra assumptions | Still short | Further terms for three | Conditional polar rows |
|---|---:|---:|---:|---:|---:|---:|
| [X5](#x5) | 145 | 145 | 121 | 0 | 0 | 27 |
| [X6](#x6) | 90 | 90 | 74 | 0 | 0 | 18 |
| [X8](#x8) | 65 | 65 | 47 | 0 | 0 | 22 |
| **All** | **300** | **300** | **242** | **0** | **0** | **67** |

## X5

[Polar data](../../../data/X5/X5.csv) · [Exact grades and first obstruction](../../../data/X5/X5_coverage.csv) · [Primitive series through grade 1,000](../../../data/X5/X5_primitive_j1000.csv)

Of the 3,604 polar rows, 2,972 are below the support threshold, 605 use the direct calculation without extra local assumptions and 27 are conditional. The number of open polar grades is 12,207.

| Rank | ≥3 with predictions | ≥3 without predictions | One term at degrees | Two terms at degrees | Need predictions for three at degrees |
|---:|---:|---:|---|---|---|
| 1 | 3/3 | 3/3 | — | — | — |
| 2 | 6/6 | 3/6 | — | — | 2, 3, 4 |
| 3 | 8/8 | 5/8 | — | — | 3, 4, 7 |
| 4 | 11/11 | 7/11 | — | — | 4, 7, 8, 9 |
| 5 | 13/13 | 10/13 | — | — | 7, 9, 11 |
| 6 | 16/16 | 13/16 | — | — | 7, 11, 14 |
| 7 | 18/18 | 16/18 | — | — | 7, 11 |
| 8 | 21/21 | 19/21 | — | — | 7, 11 |
| 9 | 23/23 | 21/23 | — | — | 7, 11 |
| 10 | 26/26 | 24/26 | — | — | 7, 11 |

| Calculation flag | `D` | `F` | `H` | `I` | `J` | `L` | `L2` | `M` | `P` | `Q` | `R` | `S` | `S2` | `Y` | `Z` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Polar rows | 76 | 186 | 116 | 38 | 48 | 1 | 4 | 9 | 8 | 110 | 6 | 2 | 1 | 27 | 2972 |

## X6

[Polar data](../../../data/X6/X6.csv) · [Exact grades and first obstruction](../../../data/X6/X6_coverage.csv) · [Primitive series through grade 1,000](../../../data/X6/X6_primitive_j1000.csv)

Of the 1,473 polar rows, 1,084 are below the support threshold, 371 use the direct calculation without extra local assumptions and 18 are conditional. The number of open polar grades is 4,676.

| Rank | ≥3 with predictions | ≥3 without predictions | One term at degrees | Two terms at degrees | Need predictions for three at degrees |
|---:|---:|---:|---|---|---|
| 1 | 2/2 | 2/2 | — | — | — |
| 2 | 4/4 | 2/4 | — | — | 1, 2 |
| 3 | 5/5 | 2/5 | — | — | 1, 2, 4 |
| 4 | 7/7 | 4/7 | — | — | 2, 4, 5 |
| 5 | 8/8 | 6/8 | — | — | 5, 7 |
| 6 | 10/10 | 8/10 | — | — | 7, 8 |
| 7 | 11/11 | 10/11 | — | — | 7 |
| 8 | 13/13 | 12/13 | — | — | 7 |
| 9 | 14/14 | 13/14 | — | — | 7 |
| 10 | 16/16 | 15/16 | — | — | 7 |

| Calculation flag | `B` | `D` | `F` | `H` | `I` | `J` | `L` | `L2` | `M` | `Q` | `R` | `S` | `S2` | `Y` | `Z` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Polar rows | 1 | 54 | 136 | 36 | 10 | 45 | 1 | 2 | 10 | 72 | 5 | 2 | 1 | 14 | 1084 |

## X8

[Polar data](../../../data/X8/X8.csv) · [Exact grades and first obstruction](../../../data/X8/X8_coverage.csv) · [Primitive series through grade 1,000](../../../data/X8/X8_primitive_j1000.csv)

Of the 794 polar rows, 510 are below the support threshold, 262 use the direct calculation without extra local assumptions and 22 are conditional. The number of open polar grades is 2,388.

| Rank | ≥3 with predictions | ≥3 without predictions | One term at degrees | Two terms at degrees | Need predictions for three at degrees |
|---:|---:|---:|---|---|---|
| 1 | 2/2 | 2/2 | — | — | — |
| 2 | 3/3 | 2/3 | — | — | 1 |
| 3 | 4/4 | 1/4 | — | — | 1, 2, 3 |
| 4 | 5/5 | 1/5 | — | — | 1, 2, 3, 4 |
| 5 | 6/6 | 3/6 | — | — | 3, 4, 5 |
| 6 | 7/7 | 5/7 | — | — | 5, 6 |
| 7 | 8/8 | 6/8 | — | — | 5, 7 |
| 8 | 9/9 | 8/9 | — | — | 5 |
| 9 | 10/10 | 9/10 | — | — | 5 |
| 10 | 11/11 | 10/11 | — | — | 5 |

| Calculation flag | `D` | `F` | `H` | `I` | `J` | `L` | `L2` | `M` | `Q` | `R` | `S` | `S2` | `S4` | `V` | `Y` | `Z` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Polar rows | 48 | 101 | 14 | 14 | 31 | 2 | 1 | 8 | 42 | 4 | 2 | 1 | 1 | 8 | 7 | 510 |

## How to audit a sector

For a given `(X,r,d)` read `first_supported_j`, `last_j` and `first_uncomputed_j` in coverage. The first two bound the supported polar part when that interval is nonempty. `last_available_j` includes the rank-one file. `reason` explains the first open step. The `cell` and `scope` columns in the polar table give the status of each coefficient. For a conservative subset select only `scope` beginning with `full coefficient`. To isolate the additional incidence arguments (Q, H, J, Y), see `marked_incidence_grades`.

The arithmetic checks verify the charge lattice, the multicover sum, the row flags, the rank-one overlap and reproducibility. They cannot establish the geometric hypotheses.
