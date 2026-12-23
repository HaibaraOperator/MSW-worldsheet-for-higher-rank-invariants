# X5, X6 and X8 through rank 10

[Repository guide](../../../README.md) · [First three coefficients](FIRST_TERMS.md) · [Calculation and assumptions](CALCULATION.md) · [Reproduce](build.py) · [Check](verify.py)

A sector is a conjugate pair at fixed rank and degree. The target is **three nonzero coefficients** of the rational MSW series. Proved zero prefixes are retained in the CSVs and contribute nothing toward that target. The rank-one totals use the longer primitive expansions, with no duplication of their polar terms.

Each rank table gives the number of sectors meeting the target without extra local hypotheses, the range of nonzero counts across the rank, and the degrees still short. A dash means the set is empty. The grade tables give the inclusive interval from `first_supported_j` through `last_available_j`. Grades below it are computed zeros. Grades beyond it are open unless covered by a separate formula. A bold interval covers every polar grade. The rank-one intervals also include nonpolar grades.

The [rank-two modular test](RANK_TWO.md) predicts the remaining neutral polar terms on X6 and X8 and gives one relation among four gaps on X5. It assumes the rank-two MSW modular anomaly. The direct counts and open grades below exclude these conditional predictions.

These are research calculations. The [geometric arguments](CALCULATION.md), including the [rank-two quintic term](QUADRIC.md), [neutral cubics](CUBIC.md), [neutral quartics](QUARTIC.md), [neutral pencil pairs on X8](OCTIC_PENCILS.md), [X8 at rank seven](OCTIC_SEVEN.md), [six marks in rank ten](SIX.md), [degree 23 on X5](TWO.md), [one point on a graph presentation](GRAPH_POINT.md), [two points on X5](GRAPH_TWO.md), [space cubics on X8](OCTIC_CUBICS.md), [longer complementary graph matrices](LONGER_GRAPHS.md), [residual lines on X5](QUINTIC_FLAGS.md), [three marks at the rank-two middle degree](THREE.md), [two degree-three sectors on X8](OCTIC.md), [the neutral terms at grade r + 3](NEUTRAL.md), [the longer neutral prefixes](PAIR_PROJECTION.md), [degree-two pairs at zero charge](TWO_PAIRS.md), [the longer degree-one series](CHARGED_PAIRS.md), [the degree-two ribbon cases](RIBBON_PAIRS.md), [the next quintic intervals](QUINTIC_PAIRS.md), [elliptic and pencil pairs on X6](SEXTIC_PAIRS.md), [rank-ten graph poles on X8](OCTIC_PAIRS.md), [marked pencil poles on both covers](MARKED_POLES.md), [skew pairs on X5](SKEW_PAIRS.md), [the sextic ribbon pole](SEXTIC_RIBBON.md), [longer octic pencil poles](OCTIC_POLES.md) and [the moving pencils on X6 and X8](RESIDUAL.md), still require independent mathematical review.

| Model | Total sectors | At least three | Without extra assumptions | Still short | Further terms for three | Conditional polar rows |
|---|---:|---:|---:|---:|---:|---:|
| [X5](#x5) | 145 | 145 | 145 | 0 | 0 | 0 |
| [X6](#x6) | 90 | 90 | 90 | 0 | 0 | 0 |
| [X8](#x8) | 65 | 65 | 65 | 0 | 0 | 0 |
| **All** | **300** | **300** | **300** | **0** | **0** | **0** |

## First open polar grade

Each unfinished sector appears once, grouped by one unresolved step for its next coefficient. These are sufficient tests. A failed test does not establish that the missing configurations exist or that the coefficient vanishes. Where several tests are inconclusive, the table prioritizes the specialized calculation already used in that sector.

| Calculation needed next | X5 | X6 | X8 | Total sectors |
|---|---:|---:|---:|---:|
| Sharpen the genus bound or count curves off a hyperplane | 41 | 26 | 15 | 82 |
| Determine the supporting surface or resolve competing maps | 35 | 27 | 20 | 82 |
| Count additional curve pairs, modifications or missed evaluations | 24 | 11 | 9 | 44 |
| Extend the graph and pencil calculation beyond two marks | 8 | 8 | 8 | 24 |
| Resolve the next curve or point strata on the pencil | 7 | 9 | 5 | 21 |
| Classify the remaining low-rank presentations and local weights | 5 | 3 | 3 | 11 |
| Count the next quintic quartic families and their marks | 12 | 0 | 0 | 12 |
| Extend the quintic degree-seven calculation beyond two marks | 8 | 0 | 0 | 8 |
| Check stability at the middle degree | 0 | 1 | 1 | 2 |
| **Total unfinished** | 140 | 85 | 61 | 286 |

For each series the coverage CSV gives `first_uncomputed_j`. Its `reason` records the loss `i = first_uncomputed_j - first_supported_j`, the category and the specific test. At low rank, slack measures the unused Euler allowance in a surviving plane projection profile. Each such profile is only a numerical possibility. Additional unresolved tests can occur at the same grade.

## X5

[Polar data](../../../data/X5/X5.csv) · [Exact grades and first obstruction](../../../data/X5/X5_coverage.csv) · [Primitive series through grade 1,000](../../../data/X5/X5_primitive_j1000.csv) · [Separate rank-two constraint](../../../data/X5/X5_rank2_constraint.csv)

Of the 3,826 polar rows, 2,972 are below the support threshold, 854 use the direct calculation without extra local assumptions and 0 are conditional. The number of open polar grades is 11,985.

| Rank | Degrees | ≥3 without extra hypotheses | Nonzero terms per sector | Short degrees | Complete polar degrees | Open polar grades |
|---:|---|---:|---:|---|---|---:|
| 1 | 0–2 | 3/3 | 999–1,001 | — | 0, 1, 2 | 0 |
| 2 | 0–5 | 6/6 | 3–5 | — | 2, 3 | 4 |
| 3 | 0–7 | 8/8 | 3–6 | — | — | 40 |
| 4 | 0–10 | 11/11 | 3–10 | — | — | 125 |
| 5 | 0–12 | 13/13 | 3–15 | — | — | 283 |
| 6 | 0–15 | 16/16 | 3–17 | — | — | 613 |
| 7 | 0–17 | 18/18 | 3–19 | — | — | 1,111 |
| 8 | 0–20 | 21/21 | 3–21 | — | — | 1,950 |
| 9 | 0–22 | 23/23 | 3–23 | — | — | 3,072 |
| 10 | 0–25 | 26/26 | 3–25 | — | — | 4,787 |

### X5 Fourier grades by rank and degree

| Degree | r=1 | r=2 | r=3 | r=4 | r=5 | r=6 | r=7 | r=8 | r=9 | r=10 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | **0–1000** | 0–4 | 0–5 | 0–9 | 0–14 | 0–16 | 0–18 | 0–20 | 0–22 | 0–24 |
| 1 | **1–1000** | 2–4 | 2–5 | 3–9 | 3–14 | 4–18 | 4–20 | 5–23 | 5–25 | 6–28 |
| 2 | **2–1000** | **3–5** | 4–6 | 5–10 | 6–14 | 7–18 | 8–22 | 9–25 | 10–28 | 11–31 |
| 3 |  | **3–5** | 4–6 | 6–9 | 7–12 | 9–16 | 10–18 | 12–21 | 13–23 | 15–26 |
| 4 |  | 2–4 | 4–6 | 6–8 | 8–10 | 10–12 | 12–14 | 14–16 | 16–18 | 18–20 |
| 5 |  | 1–4 | 3–5 | 5–9 | 8–12 | 10–14 | 12–16 | 15–19 | 17–21 | 20–24 |
| 6 |  |  | 5–7 | 7–9 | 10–12 | 13–15 | 16–18 | 19–21 | 22–24 | 25–27 |
| 7 |  |  | 6–8 | 9–11 | 12–14 | 15–17 | 19–21 | 22–24 | 26–28 | 29–31 |
| 8 |  |  |  | 9–11 | 13–15 | 17–19 | 20–22 | 24–26 | 28–30 | 32–34 |
| 9 |  |  |  | 9–11 | 13–15 | 17–19 | 21–23 | 26–28 | 30–32 | 34–36 |
| 10 |  |  |  | 7–9 | 12–15 | 16–19 | 21–24 | 26–29 | 31–34 | 36–39 |
| 11 |  |  |  |  | 13–16 | 19–22 | 24–27 | 29–32 | 34–37 | 40–43 |
| 12 |  |  |  |  | 14–16 | 20–22 | 26–28 | 31–33 | 37–39 | 43–45 |
| 13 |  |  |  |  |  | 20–23 | 26–29 | 33–36 | 39–42 | 45–48 |
| 14 |  |  |  |  |  | 20–22 | 26–29 | 33–37 | 40–44 | 46–50 |
| 15 |  |  |  |  |  | 18–22 | 25–29 | 32–36 | 40–44 | 47–51 |
| 16 |  |  |  |  |  |  | 27–31 | 35–39 | 42–46 | 50–54 |
| 17 |  |  |  |  |  |  | 28–31 | 36–39 | 44–47 | 52–55 |
| 18 |  |  |  |  |  |  |  | 37–41 | 45–49 | 54–58 |
| 19 |  |  |  |  |  |  |  | 36–39 | 45–49 | 54–58 |
| 20 |  |  |  |  |  |  |  | 35–40 | 44–49 | 54–59 |
| 21 |  |  |  |  |  |  |  |  | 46–51 | 56–61 |
| 22 |  |  |  |  |  |  |  |  | 47–51 | 57–61 |
| 23 |  |  |  |  |  |  |  |  |  | 58–62 |
| 24 |  |  |  |  |  |  |  |  |  | 57–61 |
| 25 |  |  |  |  |  |  |  |  |  | 56–62 |

| Calculation flag | `D` | `F` | `G` | `H` | `I` | `J` | `L` | `Q` | `S` | `S2` | `S3` | `Y` | `Z` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Polar rows | 76 | 187 | 21 | 122 | 38 | 95 | 1 | 117 | 2 | 1 | 1 | 193 | 2972 |

## X6

[Polar data](../../../data/X6/X6.csv) · [Exact grades and first obstruction](../../../data/X6/X6_coverage.csv) · [Primitive series through grade 1,000](../../../data/X6/X6_primitive_j1000.csv) · [Separate rank-two constraint](../../../data/X6/X6_rank2_constraint.csv)

Of the 1,582 polar rows, 1,084 are below the support threshold, 498 use the direct calculation without extra local assumptions and 0 are conditional. The number of open polar grades is 4,567.

| Rank | Degrees | ≥3 without extra hypotheses | Nonzero terms per sector | Short degrees | Complete polar degrees | Open polar grades |
|---:|---|---:|---:|---|---|---:|
| 1 | 0–1 | 2/2 | 1,000–1,001 | — | 0, 1 | 0 |
| 2 | 0–3 | 4/4 | 3–4 | — | 1, 2, 3 | 1 |
| 3 | 0–4 | 5/5 | 3–5 | — | — | 17 |
| 4 | 0–6 | 7/7 | 3–7 | — | — | 55 |
| 5 | 0–7 | 8/8 | 3–9 | — | — | 118 |
| 6 | 0–9 | 10/10 | 3–11 | — | — | 250 |
| 7 | 0–10 | 11/11 | 3–17 | — | — | 427 |
| 8 | 0–12 | 13/13 | 3–20 | — | — | 742 |
| 9 | 0–13 | 14/14 | 3–22 | — | — | 1,151 |
| 10 | 0–15 | 16/16 | 3–24 | — | — | 1,806 |

### X6 Fourier grades by rank and degree

| Degree | r=1 | r=2 | r=3 | r=4 | r=5 | r=6 | r=7 | r=8 | r=9 | r=10 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | **0–1000** | 0–3 | 0–4 | 0–6 | 0–8 | 0–10 | 0–16 | 0–19 | 0–21 | 0–23 |
| 1 | **1–1000** | **2–4** | 2–4 | 3–5 | 3–8 | 4–11 | 4–14 | 5–20 | 5–22 | 6–25 |
| 2 |  | **2–4** | 3–5 | 4–6 | 5–9 | 6–11 | 7–14 | 8–17 | 9–19 | 10–21 |
| 3 |  | **0–3** | 2–4 | 3–5 | 4–7 | 6–9 | 7–10 | 9–12 | 10–13 | 12–15 |
| 4 |  |  | 3–5 | 5–7 | 7–9 | 9–11 | 11–13 | 13–15 | 15–17 | 17–19 |
| 5 |  |  |  | 6–8 | 8–10 | 10–12 | 13–15 | 15–17 | 17–19 | 20–22 |
| 6 |  |  |  | 4–6 | 7–9 | 10–13 | 12–15 | 15–18 | 18–21 | 21–24 |
| 7 |  |  |  |  | 9–11 | 12–14 | 15–17 | 19–21 | 22–24 | 25–27 |
| 8 |  |  |  |  |  | 12–14 | 16–18 | 20–22 | 24–26 | 28–30 |
| 9 |  |  |  |  |  | 11–13 | 15–18 | 19–22 | 24–27 | 28–31 |
| 10 |  |  |  |  |  |  | 17–20 | 22–25 | 26–29 | 31–34 |
| 11 |  |  |  |  |  |  |  | 22–25 | 27–31 | 33–37 |
| 12 |  |  |  |  |  |  |  | 21–26 | 26–31 | 32–37 |
| 13 |  |  |  |  |  |  |  |  | 28–32 | 34–38 |
| 14 |  |  |  |  |  |  |  |  |  | 35–39 |
| 15 |  |  |  |  |  |  |  |  |  | 33–39 |

| Calculation flag | `D` | `F` | `G` | `H` | `I` | `J` | `L` | `Q` | `S` | `S2` | `S3` | `Y` | `Z` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Polar rows | 54 | 139 | 16 | 43 | 10 | 60 | 1 | 72 | 2 | 1 | 1 | 99 | 1084 |

## X8

[Polar data](../../../data/X8/X8.csv) · [Exact grades and first obstruction](../../../data/X8/X8_coverage.csv) · [Primitive series through grade 1,000](../../../data/X8/X8_primitive_j1000.csv) · [Separate rank-two constraint](../../../data/X8/X8_rank2_constraint.csv)

Of the 849 polar rows, 510 are below the support threshold, 339 use the direct calculation without extra local assumptions and 0 are conditional. The number of open polar grades is 2,333.

| Rank | Degrees | ≥3 without extra hypotheses | Nonzero terms per sector | Short degrees | Complete polar degrees | Open polar grades |
|---:|---|---:|---:|---|---|---:|
| 1 | 0–1 | 2/2 | 1,000–1,001 | — | 0, 1 | 0 |
| 2 | 0–2 | 3/3 | 3–4 | — | 1, 2 | 1 |
| 3 | 0–3 | 4/4 | 3–4 | — | — | 13 |
| 4 | 0–4 | 5/5 | 3–6 | — | — | 35 |
| 5 | 0–5 | 6/6 | 3–7 | — | — | 72 |
| 6 | 0–6 | 7/7 | 3–9 | — | — | 133 |
| 7 | 0–7 | 8/8 | 3–11 | — | — | 234 |
| 8 | 0–8 | 9/9 | 3–14 | — | — | 382 |
| 9 | 0–9 | 10/10 | 3–18 | — | — | 589 |
| 10 | 0–10 | 11/11 | 3–22 | — | — | 874 |

### X8 Fourier grades by rank and degree

| Degree | r=1 | r=2 | r=3 | r=4 | r=5 | r=6 | r=7 | r=8 | r=9 | r=10 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | **0–1000** | 0–3 | 0–3 | 0–5 | 0–6 | 0–8 | 0–10 | 0–13 | 0–17 | 0–21 |
| 1 | **1–1000** | **2–4** | 2–4 | 3–5 | 3–6 | 4–9 | 4–10 | 5–12 | 5–16 | 6–20 |
| 2 |  | **0–3** | 1–3 | 2–4 | 3–6 | 4–9 | 5–12 | 6–14 | 7–16 | 8–20 |
| 3 |  |  | 3–5 | 4–6 | 5–7 | 7–9 | 8–10 | 10–12 | 11–13 | 13–15 |
| 4 |  |  |  | 3–5 | 4–6 | 6–8 | 8–10 | 10–12 | 12–14 | 14–16 |
| 5 |  |  |  |  | 6–8 | 9–11 | 11–13 | 13–15 | 16–18 | 18–20 |
| 6 |  |  |  |  |  | 7–9 | 10–12 | 13–15 | 16–18 | 18–20 |
| 7 |  |  |  |  |  |  | 12–14 | 15–18 | 18–21 | 22–25 |
| 8 |  |  |  |  |  |  |  | 14–17 | 17–20 | 21–24 |
| 9 |  |  |  |  |  |  |  |  | 19–22 | 24–28 |
| 10 |  |  |  |  |  |  |  |  |  | 22–27 |

| Calculation flag | `D` | `F` | `G` | `H` | `I` | `J` | `L` | `Q` | `S` | `S2` | `S3` | `S4` | `V` | `Y` | `Z` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Polar rows | 48 | 107 | 19 | 14 | 14 | 42 | 2 | 43 | 2 | 1 | 1 | 1 | 2 | 43 | 510 |

## How to audit a sector

For a given `(X,r,d)` read `first_supported_j`, `last_j` and `first_uncomputed_j` in coverage. The first two bound the supported polar part when that interval is nonempty. `last_available_j` includes the rank-one file. `reason` explains the first open step. The `cell` and `scope` columns in the polar table give the status of each coefficient. The coverage field `qualified_grades` flags any additional assumptions. For the marked incidence calculations (Q, H, J, Y, G, V), see `marked_incidence_grades`.

The arithmetic checks verify the charge lattice, the multicover sum, the row flags, the rank-one overlap and reproducibility. They cannot establish the geometric hypotheses.
