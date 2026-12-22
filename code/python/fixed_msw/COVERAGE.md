# X5, X6 and X8 through rank 10

[Repository guide](../../../README.md) · [Calculation and assumptions](CALCULATION.md) · [Reproduce](build.py) · [Check](verify.py)

A sector is a conjugate pair at fixed rank and degree. The target is **three nonzero coefficients** of the rational MSW series. Proved zero prefixes are retained in the CSVs and contribute nothing toward that target. The rank-one totals use the longer primitive expansions, with no duplication of their polar terms.

The first count in each rank table includes conditional predictions. The second excludes every grade listed in `qualified_grades`. The next two columns give the degrees still short, including all predictions. The final column lists additional degrees that drop below three if those predictions are removed. A dash means the set is empty. Open grades have no assigned number.

| Model | Total sectors | At least three | Without extra assumptions | Still short | Further terms for three | Conditional polar rows |
|---|---:|---:|---:|---:|---:|---:|
| [X5](#x5) | 145 | 145 | 112 | 0 | 0 | 36 |
| [X6](#x6) | 90 | 90 | 67 | 0 | 0 | 25 |
| [X8](#x8) | 65 | 65 | 41 | 0 | 0 | 28 |
| **All** | **300** | **300** | **220** | **0** | **0** | **89** |

## X5

[Polar data](../../../data/X5/X5.csv) · [Exact grades and first obstruction](../../../data/X5/X5_coverage.csv) · [Primitive series through grade 1,000](../../../data/X5/X5_primitive_j1000.csv)

Of the 3,604 polar rows, 2,972 are below the support threshold, 596 use the direct calculation without extra local assumptions and 36 are conditional. The number of open polar grades is 12,207.

| Rank | ≥3 with predictions | ≥3 without predictions | One term at degrees | Two terms at degrees | Need predictions for three at degrees |
|---:|---:|---:|---|---|---|
| 1 | 3/3 | 3/3 | — | — | — |
| 2 | 6/6 | 2/6 | — | — | 2, 3, 4, 5 |
| 3 | 8/8 | 4/8 | — | — | 3, 4, 6, 7 |
| 4 | 11/11 | 6/11 | — | — | 4, 6, 7, 8, 9 |
| 5 | 13/13 | 9/13 | — | — | 6, 7, 9, 11 |
| 6 | 16/16 | 12/16 | — | — | 6, 7, 11, 14 |
| 7 | 18/18 | 15/18 | — | — | 6, 7, 11 |
| 8 | 21/21 | 18/21 | — | — | 6, 7, 11 |
| 9 | 23/23 | 20/23 | — | — | 6, 7, 11 |
| 10 | 26/26 | 23/26 | — | — | 6, 7, 11 |

| Calculation flag | `B` | `D` | `F` | `H` | `I` | `J` | `L` | `L2` | `M` | `P` | `Q` | `R` | `S` | `S2` | `Y` | `Z` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Polar rows | 8 | 76 | 186 | 116 | 38 | 40 | 1 | 4 | 9 | 8 | 110 | 6 | 2 | 1 | 27 | 2972 |

## X6

[Polar data](../../../data/X6/X6.csv) · [Exact grades and first obstruction](../../../data/X6/X6_coverage.csv) · [Primitive series through grade 1,000](../../../data/X6/X6_primitive_j1000.csv)

Of the 1,473 polar rows, 1,084 are below the support threshold, 364 use the direct calculation without extra local assumptions and 25 are conditional. The number of open polar grades is 4,676.

| Rank | ≥3 with predictions | ≥3 without predictions | One term at degrees | Two terms at degrees | Need predictions for three at degrees |
|---:|---:|---:|---|---|---|
| 1 | 2/2 | 2/2 | — | — | — |
| 2 | 4/4 | 1/4 | — | — | 1, 2, 3 |
| 3 | 5/5 | 2/5 | — | — | 1, 2, 4 |
| 4 | 7/7 | 4/7 | — | — | 2, 4, 5 |
| 5 | 8/8 | 5/8 | — | — | 4, 5, 7 |
| 6 | 10/10 | 7/10 | — | — | 4, 7, 8 |
| 7 | 11/11 | 9/11 | — | — | 4, 7 |
| 8 | 13/13 | 11/13 | — | — | 4, 7 |
| 9 | 14/14 | 12/14 | — | — | 4, 7 |
| 10 | 16/16 | 14/16 | — | — | 4, 7 |

| Calculation flag | `B` | `D` | `F` | `H` | `I` | `J` | `L` | `L2` | `M` | `Q` | `R` | `S` | `S2` | `Y` | `Z` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Polar rows | 7 | 54 | 136 | 36 | 10 | 39 | 1 | 2 | 10 | 72 | 5 | 2 | 1 | 14 | 1084 |

## X8

[Polar data](../../../data/X8/X8.csv) · [Exact grades and first obstruction](../../../data/X8/X8_coverage.csv) · [Primitive series through grade 1,000](../../../data/X8/X8_primitive_j1000.csv)

Of the 794 polar rows, 510 are below the support threshold, 256 use the direct calculation without extra local assumptions and 28 are conditional. The number of open polar grades is 2,388.

| Rank | ≥3 with predictions | ≥3 without predictions | One term at degrees | Two terms at degrees | Need predictions for three at degrees |
|---:|---:|---:|---|---|---|
| 1 | 2/2 | 2/2 | — | — | — |
| 2 | 3/3 | 1/3 | — | — | 1, 2 |
| 3 | 4/4 | 1/4 | — | — | 1, 2, 3 |
| 4 | 5/5 | 1/5 | — | — | 1, 2, 3, 4 |
| 5 | 6/6 | 3/6 | — | — | 3, 4, 5 |
| 6 | 7/7 | 4/7 | — | — | 3, 5, 6 |
| 7 | 8/8 | 5/8 | — | — | 3, 5, 7 |
| 8 | 9/9 | 7/9 | — | — | 3, 5 |
| 9 | 10/10 | 8/10 | — | — | 3, 5 |
| 10 | 11/11 | 9/11 | — | — | 3, 5 |

| Calculation flag | `B` | `D` | `F` | `H` | `I` | `J` | `L` | `L2` | `M` | `Q` | `R` | `S` | `S2` | `S4` | `V` | `Y` | `Z` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Polar rows | 5 | 48 | 101 | 14 | 14 | 26 | 2 | 1 | 8 | 42 | 4 | 2 | 1 | 1 | 8 | 7 | 510 |

## How to audit a sector

For a given `(X,r,d)` read `first_supported_j`, `last_j` and `first_uncomputed_j` in coverage. The first two bound the supported polar part when that interval is nonempty. `last_available_j` includes the rank-one file. `reason` explains the first open step. The `cell` and `scope` columns in the polar table give the status of each coefficient. For a conservative subset select only `scope` beginning with `full coefficient`. To isolate the additional incidence arguments (Q, H, J, Y), see `marked_incidence_grades`.

The arithmetic checks verify the charge lattice, the multicover sum, the row flags, the rank-one overlap and reproducibility. They cannot establish the geometric hypotheses.
