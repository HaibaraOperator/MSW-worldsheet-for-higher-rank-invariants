# MSW worldsheets and higher-rank invariants

This repository collects Maldacena–Strominger–Witten (MSW) indices, Gopakumar–Vafa (GV) and Pandharipande–Thomas (PT) invariants, and comparisons with worldsheet predictions.

- [`data/`](data) — [D4 indices](#higher-rank-d4-indices), coverage and column definitions
- [`data/X10/`](data/X10) — [modular forms](#x10-modular-forms) and coefficient generator
- [`data/GV&PT/`](data/GV%26PT) — [curve data](#gv-and-pt-data) and [worldsheet comparisons](#worldsheet-comparison)
- [`code/python/fixed_msw/`](code/python/fixed_msw) — [build](code/python/fixed_msw/build.py) and [verify](code/python/fixed_msw/verify.py) the [X5, X6 and X8 tables](#x5-x6-and-x8-through-rank-10)
- [`code/python/msw_modular/`](code/python/msw_modular) — [X5, X6 and X8 modular reconstruction](#x5-x6-and-x8-modular-reconstruction)
- [`code/lean/`](code/lean) — [proofs and verification archives](#lean-code) for Theorems 8.1 and 8.4

## Higher-rank D4 indices

**The direct D4 tables use neither GV data nor wall crossing.** The X10 table flags conditional entries. Coverage files list the first open grade in each sector.

| Hypersurface (CSV) | κ | Ranks | Series | Computed | Zeros | Nonzero | Open | Coverage |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| [X5 · quintic](data/X5/X5.csv) | 5 | 1–10 | 145 | 3,826 | 2,972 | 854 | 11,985 | [CSV](data/X5/X5_coverage.csv) |
| [X6 · sextic](data/X6/X6.csv) | 3 | 1–10 | 90 | 1,582 | 1,084 | 498 | 4,567 | [CSV](data/X6/X6_coverage.csv) |
| [X8 · octic](data/X8/X8.csv) | 2 | 1–10 | 65 | 849 | 510 | 339 | 2,333 | [CSV](data/X8/X8_coverage.csv) |
| [X10 · decantic](data/X10/X10.csv) | 1 | 1–50 | 675 | 91,345 | 66,973 | 24,372 | 1,360,021 | [CSV](data/X10/X10_coverage.csv) |
| [X10 · fixed geometry](data/X10/fixed/fixedgeo_poles.csv) (conditional snapshot) | 1 | 1–10 | 35 | 508 | 111 | 397 | 462 | [Ranges](data/X10/fixed/fixedgeo_ranges.csv) · [Cubic reflection](data/X10/fixed/REFLECTION.md) · [Assumptions](data/X10/fixed/METHOD.md) |

### Reading the indices

`cell=Z` marks a computed zero. Missing polar grades remain open. [Column guide](data/README.md#reading-the-indices) · [X10 ranks 11–50](data/X10/X10-coverage.md)

<details>
<summary>Calculation flags and conditional entries</summary>

**X5, X6 and X8**

| Flags | Method |
|---|---|
| `D`, `S`, `L` | Original direct geometry, matrix stack and local charts |
| `F` | Fixed-stability extension, including [neutral grades on the covers](code/python/fixed_msw/CUBIC.md#further-neutral-grades-on-the-covers) |
| `I` | [Small curve ideals](code/python/fixed_msw/CALCULATION.md#small-curve-ideals-flag-i) and [longer point configurations on X8](code/python/fixed_msw/CALCULATION.md#octic-degree-two-with-six-to-ten-points-flag-i) |
| `Q`, `H` | Marked incidences, including the [pencil integrals](code/python/fixed_msw/CALCULATION.md#three-marks-on-a-linear-pencil-flag-q), [four marks on X5](code/python/fixed_msw/CALCULATION.md#four-marks-on-the-quintic-pencil-flag-q), [higher-degree bounds](code/python/fixed_msw/CALCULATION.md#stronger-bounds-for-a-minimal-equation), [quintic degree 23](code/python/fixed_msw/TWO.md) and the [X8 branch calculation](code/python/fixed_msw/CALCULATION.md#degree-two-on-x8-through-loss-five-flag-q) |
| `J` | [Neutral cubics](code/python/fixed_msw/CUBIC.md), [neutral quartics](code/python/fixed_msw/QUARTIC.md), [neutral pencil pairs on X8](code/python/fixed_msw/OCTIC_PENCILS.md), missed evaluations for [one](code/python/fixed_msw/CALCULATION.md#a-single-missed-evaluation-on-a-graph-flag-j), [two or three](code/python/fixed_msw/CALCULATION.md#a-divisor-of-two-or-three-points-on-the-graph-flag-j) points on a graph, [elliptic and double-fibre pairs](code/python/fixed_msw/CALCULATION.md#two-further-pair-calculations-flag-j), [two marks on a graph pencil](code/python/fixed_msw/CALCULATION.md#two-marks-on-a-graph-pencil-flag-j) and [generated pencil quotients](code/python/fixed_msw/CALCULATION.md#generated-pencil-quotients-at-loss-two-flag-j) |
| `J` | [Two marks on a graph quadric](code/python/fixed_msw/CALCULATION.md#two-marks-on-a-graph-quadric-flag-j), [residual lines, cubics and quartics on X5](code/python/fixed_msw/QUINTIC_FLAGS.md), [sextic degree 11](code/python/fixed_msw/LONGER_GRAPHS.md#first-sextic-residuals-at-degree-11), [octic degree five](code/python/fixed_msw/CALCULATION.md#degree-five-on-the-double-octic-flags-j-and-g), [quintic degree seven](code/python/fixed_msw/CALCULATION.md#quintic-degree-seven-at-the-second-loss-flag-j) and [degree twelve](code/python/fixed_msw/CALCULATION.md#degree-twelve-on-the-quintic-flag-j), [X6 triple fibres](code/python/fixed_msw/CALCULATION.md#sextic-degrees-six-and-nine-flag-j), [the rank-two quintic at grade four](code/python/fixed_msw/QUADRIC.md), [neutral alternating nets](code/python/fixed_msw/CALCULATION.md#rank-two-neutral-three-point-terms-flag-j) and the [first charged X8 mark](code/python/fixed_msw/CALCULATION.md#rank-two-on-the-octic-with-one-charged-mark-flag-j) |
| `G` | [Two generated sections in rank two](code/python/fixed_msw/CALCULATION.md#rank-two-with-two-generated-sections-flag-g), [marked residual lines](code/python/fixed_msw/CALCULATION.md#rank-two-residual-lines-with-two-marks-flag-g), [the marked X5 cubic](code/python/fixed_msw/CALCULATION.md#the-marked-rank-two-cubic-on-x5-flag-g), [first complementary graph matrices](code/python/fixed_msw/CALCULATION.md#first-complementary-graph-matrices-flag-g), [three or four points on the complementary graph](code/python/fixed_msw/LONGER_GRAPHS.md), [the rank-ten octic graph](code/python/fixed_msw/GRAPH_POINT.md#degree-nine-on-x8-in-rank-ten), [elliptic matrices on X6](code/python/fixed_msw/CALCULATION.md#elliptic-matrices-on-x6-flag-g), [rank-three pencils](code/python/fixed_msw/CALCULATION.md#complementary-pencils-in-rank-three-flag-g), [ordered line pairs on X5](code/python/fixed_msw/QUINTIC_FLAGS.md#complementary-ordered-lines-in-ranks-six-and-eight), [degree-twelve complements](code/python/fixed_msw/CALCULATION.md#degree-twelve-as-the-complement-on-x5-flag-g), [marked graph matrices](code/python/fixed_msw/CALCULATION.md#marked-matrices-on-x5-and-x6-flag-g), [even complements on X8](code/python/fixed_msw/CALCULATION.md#even-complements-on-the-double-octic-flag-g) as well as the octic cubics in [degree one](code/python/fixed_msw/CALCULATION.md#marked-cubic-on-the-double-octic-flag-g) and [degree three](code/python/fixed_msw/CALCULATION.md#the-first-middle-cubic-on-x8-flag-g) and the [rank-five middle sector](code/python/fixed_msw/CALCULATION.md#the-middle-quintic-on-x8-flag-g) |
| `Y` | [First pair of nonzero curve degrees](code/python/fixed_msw/CALCULATION.md#first-pair-of-nonzero-curve-degrees-flag-y), [low-rank cases](code/python/fixed_msw/CALCULATION.md#low-rank-reduction-for-the-first-pair), [neutral terms at grade r + 3](code/python/fixed_msw/NEUTRAL.md), [longer neutral series](code/python/fixed_msw/PAIR_PROJECTION.md), [degree-two pairs at zero charge](code/python/fixed_msw/TWO_PAIRS.md), [longer degree-one series](code/python/fixed_msw/CHARGED_PAIRS.md), [degree-two ribbons](code/python/fixed_msw/RIBBON_PAIRS.md), [further X5 terms in degrees 1–3](code/python/fixed_msw/QUINTIC_PAIRS.md), [elliptic and pencil pairs on X6](code/python/fixed_msw/SEXTIC_PAIRS.md), [rank-ten graph poles on X8](code/python/fixed_msw/OCTIC_PAIRS.md), [marked pencil poles on both covers](code/python/fixed_msw/MARKED_POLES.md), [skew lines on X5](code/python/fixed_msw/SKEW_PAIRS.md), [the sextic ribbon pole](code/python/fixed_msw/SEXTIC_RIBBON.md), [longer octic pencil poles](code/python/fixed_msw/OCTIC_POLES.md), [the rank-seven contact on X8](code/python/fixed_msw/OCTIC_SEVEN.md), [one more mark on X5](code/python/fixed_msw/CALCULATION.md#one-more-mark-on-a-pair-of-curve-ideals-flag-y), [moving X5 quartics](code/python/fixed_msw/CALCULATION.md#a-marked-line-and-a-moving-quartic-on-x5-flag-y), [moving pencils on X6 and X8](code/python/fixed_msw/RESIDUAL.md) and [the four elliptic contacts on X6](code/python/fixed_msw/CALCULATION.md#a-marked-line-and-an-elliptic-residual-on-x6-flag-y) |
| `H` | [Six modifications in the middle sector of rank ten on X5 and X6](code/python/fixed_msw/SIX.md) and [loss five in degree 12 on X6](code/python/fixed_msw/SIX.md#three-more-coefficients-at-loss-five-on-x6) |
| `S2` | [Two marks on the rank-two middle square](code/python/fixed_msw/CALCULATION.md#marked-square-flag-s2) and the extension count at one polynomial |
| `S3` | [Three marks on the rank-two middle square and the isolated primitive residual](code/python/fixed_msw/THREE.md) |
| `S4` | [Equal-slope quartic and two extension orders](code/python/fixed_msw/CALCULATION.md#weights-of-the-middle-quartic-on-x8-flag-s4) |
| `V` | [Two marks in degree three on X8](code/python/fixed_msw/OCTIC.md), including two independent counts and the local signs at ranks 3 and 4 |

**X10 ranks 11–50** · [Flag definitions for all ranks](data/README.md#x10-flags)

| Rows | Flags | Basis |
|---:|---|---|
| 2,300 | `D` | Direct formula |
| 5,050 | `A`, `Q`, `L`, `E`, `T`, plus `R` only at excitation level 2 | Deformation arguments requiring review |
| 16,911 | All remaining nonzero entries | Conditional on intersection weights. Of these, 4,546 (`S` or `T7`–`T50`) also require a rank-two boundary assumption. |

</details>

### Modular ambiguity at fixed anomaly

The [direct D4 tables](#higher-rank-d4-indices) give part of the polar spectrum at each rank. Once the lower-rank series, anomaly, multiplier and pole bound are fixed, any two solutions differ by a weakly holomorphic vector-valued modular form of weight −3/2. If there are *n* polar positions, *C* independent relations from dual cusp forms and *A* independent prescribed coefficients, the remaining dimension is **n − C − A**. This counts the freedom left by the D4 inputs alone, assuming a compatible solution exists. The [dimension formula](https://arxiv.org/pdf/2204.02207#page=27) counts relations among all polar positions. The rank of the prescribed coefficients requires a separate check.

For [X10](data/X10/X10.csv) at rank 4, the 26 positions obey one relation. The ten computed coefficients impose ten independent conditions, leaving **15 parameters**, or **19** when the four coefficients requiring local weight assumptions are withheld. At rank 50 the 6,618 recorded positions leave 130,638 of 137,256 parameters. The counts include computed zeros and assume the matrix prescription throughout. The flags on the inputs carry over to any reconstruction that uses them.

At rank 2 the direct tables leave **3 parameters on [X5](data/X5/X5.csv)** and **none on [X6](data/X6/X6.csv) or [X8](data/X8/X8.csv)**. Zero remaining dimension gives uniqueness conditional on the inputs and anomaly. The [extended reconstructions](#x5-x6-and-x8-modular-reconstruction) use additional information.

<details>
<summary>How the independence of the inputs is checked</summary>

The recorded grades form an initial segment in each independent charge sector. At a fixed Fourier order, successive Serre derivatives of the theta vector give monic polynomials in the distinct leading exponents of its components. After normalizing the leading coefficients, the resulting Vandermonde matrices allow the prescribed terms to be fixed in order, starting with the vanishing of all forbidden poles. Direct row reduction covers the last blocks where fewer scalar forms are available, at rank 1 on X6 and X8 and rank 2 on X5, X6 and X8. This checks all 80 combinations of rank and hypersurface in the direct tables. Independent Fourier expansions give the same dimensions through rank 5 on X10 and rank 3 on X5, X6 and X8.

</details>

### X5, X6 and X8 through rank 10

[First three terms](code/python/fixed_msw/FIRST_TERMS.md) · [Coverage by rank and degree](code/python/fixed_msw/COVERAGE.md) · [Calculation notes](code/python/fixed_msw/CALCULATION.md) · [Rank-two constraints](code/python/fixed_msw/RANK_TWO.md)

| Model | Primitive coefficients through grade 1,000 | Sectors with at least three terms | Short sectors | Fourier grades |
|---|---|---:|---:|---|
| X5 | [3 series](data/X5/X5_primitive_j1000.csv) | 145/145 | 0 | [By rank and degree](code/python/fixed_msw/COVERAGE.md#x5-fourier-grades-by-rank-and-degree) |
| X6 | [2 series](data/X6/X6_primitive_j1000.csv) | 90/90 | 0 | [By rank and degree](code/python/fixed_msw/COVERAGE.md#x6-fourier-grades-by-rank-and-degree) |
| X8 | [2 series](data/X8/X8_primitive_j1000.csv) | 65/65 | 0 | [By rank and degree](code/python/fixed_msw/COVERAGE.md#x8-fourier-grades-by-rank-and-degree) |

### X5, X6 and X8 modular reconstruction

[Guide and generator](code/python/msw_modular) · [Rank 1–3 formulas](code/python/msw_modular/low) · [Polar data through rank 10](code/python/msw_modular/DUAL.md) · [Rank 3 updates](code/python/msw_modular/CUBIC_LIFTS.md) · [Optional X6 and X8 cubics](code/python/msw_modular/FRAMED_THREE.md) · [Rank 4](code/python/msw_modular/FOUR.md) · [Rank 5](code/python/msw_modular/FIVE.md) · [Rank 6](code/python/msw_modular/SIX.md) · [Additional geometry](code/python/msw_modular/INCIDENCE.md) · [Ranks 8–10](code/python/msw_modular/UPPER.md) · [Conditional X5 inputs](code/python/msw_modular#quintic-at-rank-two)

| Model | Polar status, ranks 1–10 | Ranks 1 and 2 through grade 1,000 | Rank 3 [through grade 1,000](code/python/msw_modular/low#rank-three-through-grade-1000) | Rank 1–3 expressions | Rank 4 family | Rank 5 family | Rank 6 family |
|---|---|---|---|---|---|---|---|
| X5 | [All slots](data/X5/modular/polar.csv) · [Counts](data/X5/modular/summary.csv) | [1](data/X5/modular/X5_r1_j1000.csv) · [2, conditional](data/X5/modular/X5_r2_j1000.csv) | [0–100](data/X5/modular/X5_r3_j100.csv) · [101–200](data/X5/modular/X5_r3_extended.csv) · [201–1,000](data/X5/modular/X5_r3_j201_1000.csv.gz) | [CSV](data/X5/modular/modular_form_X5.csv) | [Series](data/X5/modular/X5_r4_first10.csv) · [Form](data/X5/modular/modular_form_r4.csv) | [Series](data/X5/modular/X5_r5_first7.csv) · [Form](data/X5/modular/modular_form_r5.csv) | [Series](data/X5/modular/X5_r6_first4.csv) · [Products](data/X5/modular/r6_products.csv) · [Form](data/X5/modular/modular_form_r6.csv) |
| X6 | [All slots](data/X6/modular/polar.csv) · [Counts](data/X6/modular/summary.csv) | [1](data/X6/modular/X6_r1_j1000.csv) · [2](data/X6/modular/X6_r2_j1000.csv) | [0–100](data/X6/modular/X6_r3_j100.csv) · [101–200](data/X6/modular/X6_r3_extended.csv) · [201–1,000](data/X6/modular/X6_r3_j201_1000.csv.gz) | [CSV](data/X6/modular/modular_form_X6.csv) | [Series](data/X6/modular/X6_r4_first10.csv) · [Form](data/X6/modular/modular_form_r4.csv) | [Series](data/X6/modular/X6_r5_first7.csv) · [Form](data/X6/modular/modular_form_r5.csv) | [Series](data/X6/modular/X6_r6_first4.csv) · [Products](data/X6/modular/r6_products.csv) · [Form](data/X6/modular/modular_form_r6.csv) |
| X8 | [All slots](data/X8/modular/polar.csv) · [Counts](data/X8/modular/summary.csv) | [1](data/X8/modular/X8_r1_j1000.csv) · [2](data/X8/modular/X8_r2_j1000.csv) | [0–100](data/X8/modular/X8_r3_j100.csv) · [101–200](data/X8/modular/X8_r3_extended.csv) · [201–1,000](data/X8/modular/X8_r3_j201_1000.csv.gz) | [CSV](data/X8/modular/modular_form_X8.csv) | [Series](data/X8/modular/X8_r4_first10.csv) · [Form](data/X8/modular/modular_form_r4.csv) | [Series](data/X8/modular/X8_r5_first7.csv) · [Form](data/X8/modular/modular_form_r5.csv) | [Series](data/X8/modular/X8_r6_first4.csv) · [Products](data/X8/modular/r6_products.csv) · [Form](data/X8/modular/modular_form_r6.csv) |

[Nine X5 sign comparisons](code/python/msw_modular/SUPPORT_SIGN.md) are open for review. See [polar values and open positions by rank](code/python/msw_modular/COVERAGE.md) and [modular constraints](code/python/msw_modular/RESTRICTED.md). Ranks 1 and 2 have all-order answers under the stated assumptions. Ranks 3–6 have [extended series](code/python/msw_modular/CONTINUE.md). [Rank 7](code/python/msw_modular/SEVEN.md) gives quadratic families. See the [extended polar tables](code/python/msw_modular/BOUNDARY.md) with 200 more conditional nonzero entries and the [X6 specialization](code/python/msw_modular/SEXTIC_SIX.md). [Rank 8](code/python/msw_modular/EIGHT.md) includes [five nonnegative orders on X5](data/X5/modular/X5_r8_first5.csv), three on X6 and two on X8. Rank 9 gives all six dependent polar coefficients on [X5](code/python/msw_modular/EIGHT.md#rank-nine-on-x5) and three each on [X6](code/python/msw_modular/EIGHT.md#rank-nine-on-x6) and [X8](code/python/msw_modular/EIGHT.md#rank-nine-on-x8). [Rank 10](code/python/msw_modular/TEN.md) gives four pivot equations on X6 and three on X8. The [general formulas for ranks 8–10](code/python/msw_modular/UPPER.md) retain lower-rank anomaly integrals. See the [response tables](code/python/msw_modular/TRIPLE.md) and [geometric inputs](code/python/msw_modular/INCIDENCE.md). This branch uses no GV/PT index data or wall crossing. Blank indices are unresolved.

The [combined tables](code/python/msw_modular/COMBINED.md) cover 25,142 polar positions through rank ten. After the [geometric checks and corrections](code/python/msw_modular/TWIST.md), 7,250 are numerical, rising to 13,120 with the [conditional cubic counts](code/python/msw_modular/MIXED_CUBIC.md) and [GV recursion](code/python/msw_modular/GV_UPPER.md). Both calculations exclude wall-crossing formulas. Under the [rank-three hypotheses](code/python/msw_modular/COMBINED.md#coverage-and-ambiguity), the GV calculation still needs 24, 10 and 5 independent inputs on X5, X6 and X8.

| Current combined data · [assumptions](code/python/msw_modular/COMBINED.md) | Polar positions | Geometry | With GV | Nonzero with GV | Rank 3 inputs, geometry / GV | Inputs through rank 10, geometry / GV | Rank 10 pivot equations | Latest changes |
|---|---:|---:|---:|---:|---:|---:|---|---|
| [X5](data/X5/modular/combined_gv_summary.csv) | 15,811 | [4,563](data/X5/modular/combined_polar.csv) | [8,386](data/X5/modular/combined_gv_polar.csv) | 5,414 | [23](data/X5/modular/modular_form_r3_combined.csv) / [22](data/X5/modular/modular_form_r3_combined_gv.csv) | 8,696 / 7,283 | [5](data/X5/modular/r10_pivot_index.csv) | [Changes](data/X5/modular/linked_mark_changes.csv) |
| [X6](data/X6/modular/combined_gv_summary.csv) | 6,149 | [1,851](data/X6/modular/combined_polar.csv) | [3,244](data/X6/modular/combined_gv_polar.csv) | 2,160 | [10](data/X6/modular/modular_form_r3_combined.csv) / [9](data/X6/modular/modular_form_r3_combined_gv.csv) | 3,410 / 2,889 | [4](data/X6/modular/r10_pivot_family.csv) | [Changes](data/X6/modular/linked_boundary_changes.csv) |
| [X8](data/X8/modular/combined_gv_summary.csv) | 3,182 | [1,101](data/X8/modular/combined_polar.csv) | [1,552](data/X8/modular/combined_gv_polar.csv) | 1,042 | [6](data/X8/modular/modular_form_r3_combined.csv) / [5](data/X8/modular/modular_form_r3_combined_gv.csv) | 1,835 / 1,616 | [3](data/X8/modular/r10_pivot_family.csv) | [Changes](data/X8/modular/linked_boundary_changes.csv) |
| **Total** | **25,142** | **7,515** | **13,182** | **8,616** | **39 / 36** | **13,941 / 11,788** | [Rank 10](code/python/msw_modular/TEN.md) | [Tests](code/python/msw_modular/LINKED_BOUNDARY.md) |

| [Nonnegative orders per sector](code/python/msw_modular/LONGER.md) | Rank 4 | Rank 5 | Rank 6 | Added formulas | [Inputs, geometry / GV](code/python/msw_modular/LONGER.md#all-order-formulas) |
|---|---:|---:|---:|---:|---|
| X5 | [60–61](data/X5/modular/X5_r4_longer_ranges.csv) | [50–51](data/X5/modular/X5_r5_longer_ranges.csv) | [45](data/X5/modular/X5_r6_longer_ranges.csv) | 978 | [803](data/X5/modular/modular_form_r6_combined.csv) / [671](data/X5/modular/modular_form_r6_combined_gv.csv) through rank 6 |
| X6 | [62–63](data/X6/modular/X6_r4_longer_ranges.csv) | [57–58](data/X6/modular/X6_r5_longer_ranges.csv) | [46–47](data/X6/modular/X6_r6_longer_ranges.csv) | 740 | [347](data/X6/modular/modular_form_r6_combined.csv) / [310](data/X6/modular/modular_form_r6_combined_gv.csv) through rank 6 |
| X8 | [61–62](data/X8/modular/X8_r4_longer_ranges.csv) | [56–57](data/X8/modular/X8_r5_longer_ranges.csv) | [44–45](data/X8/modular/X8_r6_longer_ranges.csv) | 507 | [209](data/X8/modular/modular_form_r6_combined.csv) / [204](data/X8/modular/modular_form_r6_combined_gv.csv) through rank 6 |
| [Verification](code/python/msw_modular/longer_verify.py) | [Generator](code/python/msw_modular/longer_series.py) | [Bounds](code/python/msw_modular/LONGER.md#integer-recovery) | [Reader](code/python/msw_modular/read_combined.py) | **2,225** | [All-order families](code/python/msw_modular/LONGER.md#all-order-formulas) |

| [Modular families, geometry / GV](code/python/msw_modular/CUSP.md) | Ranks 1–6 | Rank 7 | Rank 8 | Rank 9 | Rank 10 | [Theta basis](code/python/msw_modular/CUSP.md#construction-of-the-basis) |
|---|---|---|---|---|---|---|
| [X5](data/X5/modular/cusp_forms_check.csv) | [Geo](data/X5/modular/cusp_low_combined.csv) / [GV](data/X5/modular/cusp_low_combined_gv.csv) | [Geo](data/X5/modular/modular_form_r7_combined.csv) / [GV](data/X5/modular/modular_form_r7_combined_gv.csv) | [Geo](data/X5/modular/modular_form_r8_combined.csv) / [GV](data/X5/modular/modular_form_r8_combined_gv.csv) | [Geo](data/X5/modular/modular_form_r9_combined.csv) / [GV](data/X5/modular/modular_form_r9_combined_gv.csv) | [Geo](data/X5/modular/modular_form_r10_combined.csv) / [GV](data/X5/modular/modular_form_r10_combined_gv.csv) | [Basis and inverse](data/X5/modular/cusp_basis.csv) |
| [X6](data/X6/modular/cusp_forms_check.csv) | [Geo](data/X6/modular/cusp_low_combined.csv) / [GV](data/X6/modular/cusp_low_combined_gv.csv) | [Geo](data/X6/modular/modular_form_r7_combined.csv) / [GV](data/X6/modular/modular_form_r7_combined_gv.csv) | [Geo](data/X6/modular/modular_form_r8_combined.csv) / [GV](data/X6/modular/modular_form_r8_combined_gv.csv) | [Geo](data/X6/modular/modular_form_r9_combined.csv) / [GV](data/X6/modular/modular_form_r9_combined_gv.csv) | [Geo](data/X6/modular/modular_form_r10_combined.csv) / [GV](data/X6/modular/modular_form_r10_combined_gv.csv) | [Basis and inverse](data/X6/modular/cusp_basis.csv) |
| [X8](data/X8/modular/cusp_forms_check.csv) | [Geo](data/X8/modular/cusp_low_combined.csv) / [GV](data/X8/modular/cusp_low_combined_gv.csv) | [Geo](data/X8/modular/modular_form_r7_combined.csv) / [GV](data/X8/modular/modular_form_r7_combined_gv.csv) | [Geo](data/X8/modular/modular_form_r8_combined.csv) / [GV](data/X8/modular/modular_form_r8_combined_gv.csv) | [Geo](data/X8/modular/modular_form_r9_combined.csv) / [GV](data/X8/modular/modular_form_r9_combined_gv.csv) | [Geo](data/X8/modular/modular_form_r10_combined.csv) / [GV](data/X8/modular/modular_form_r10_combined_gv.csv) | [Basis and inverse](data/X8/modular/cusp_basis.csv) |
| [Reader](code/python/msw_modular/read_cusp.py) | [Files](code/python/msw_modular/CUSP.md#files) | [Checks](code/python/msw_modular/CUSP.md#reproduction) | [Coefficients](code/python/msw_modular/cusp_series.py) | [Generator](code/python/msw_modular/cusp_forms.py) | [Periods](code/python/msw_modular/PERIODS.md) | [Construction](code/python/msw_modular/cusp_basis.py) |

| [Orders needed at fixed lower ranks](code/python/msw_modular/ORDER_RANK.md) | Rank 3 | Rank 4 | Rank 5 | Rank 6 | Rank 7 | Rank 8 | Rank 9 | Rank 10 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| [X5, geometry / GV](data/X5/modular/order_curves.csv) | 3 / 3 | 10 / 10 | 18 / 14 | 29 / 23 | 45 / 34 | 67 / 55 | 96 / 80 | 135 / 117 |
| [X6, geometry / GV](data/X6/modular/order_curves.csv) | 2 / 2 | 8 / 8 | 12 / 11 | 20 / 17 | 30 / 23 | 43 / 36 | 60 / 50 | 84 / 73 |
| [X8, geometry / GV](data/X8/modular/order_curves.csv) | 2 / 2 | 7 / 7 | 11 / 11 | 16 / 15 | 24 / 21 | 34 / 29 | 47 / 40 | 62 / 55 |

| [Extended nonnegative orders](code/python/msw_modular/UPPER_SERIES.md) | Rank 7 | Rank 8 | Rank 9 | Extra coefficient polynomials |
|---|---:|---:|---:|---:|
| [X5](data/X5/modular/X5_r7_longer_check.csv) | [12](data/X5/modular/X5_r7_longer.csv) | 5 | 0 | 54 |
| [X6](data/X6/modular/X6_r7_longer_check.csv) | [19](data/X6/modular/X6_r7_longer.csv) | 3 | 0 | 132 |
| [X8](data/X8/modular/X8_r7_longer_check.csv) | [20](data/X8/modular/X8_r7_longer.csv) | [5](data/X8/modular/X8_r8_longer.csv) | [2](data/X8/modular/X8_r9_longer.csv) | 159 |

| [Change with ranks 1–6 fixed](code/python/msw_modular/UPPER_SHIFT.md) | Nonnegative positions, ranks 7–10 | Of which rank 10 | Example differences only |
|---|---:|---:|---|
| [X5](data/X5/modular/upper_shift_check.csv) | 880 | 260 | [Geometry](data/X5/modular/upper_shift_combined.csv) / [GV](data/X5/modular/upper_shift_combined_gv.csv) |
| [X6](data/X6/modular/upper_shift_check.csv) | 540 | 160 | [Geometry](data/X6/modular/upper_shift_combined.csv) / [GV](data/X6/modular/upper_shift_combined_gv.csv) |
| [X8](data/X8/modular/upper_shift_check.csv) | 380 | 110 | [Geometry](data/X8/modular/upper_shift_combined.csv) / [GV](data/X8/modular/upper_shift_combined_gv.csv) |

### X10 modular forms

[Rank 1–3 formulas](data/X10/modular_form_X10.csv) · [5,005 coefficients through grade 1,000](data/X10/X10_coefficients_j1000.csv) · [Python generator](data/X10/modular_form_X10.py) · [Reconstruction notes](data/X10/README.md)

The separate rank-3 reconstruction uses PT data and wall crossing. It leaves the direct coverage totals unchanged.

<details>
<summary>Missing inputs for X10 ranks 4–6</summary>

| Rank | Polar entries | Direct entries | Modular constraints | Direct inputs still needed | Missing direct grades by degree | [Geometry](data/X10/fixed/fixedgeo_poles.csv) | [With GV](data/X10/fixed/fixedgv_poles.csv) | [Free with GV](data/X10/fixed/RESULTS.md) |
|---:|---:|---:|---:|---:|---|---:|---:|---:|
| 4 | 26 | 10 | 1 | 15 | `d=0` 4–8, `d=1` 3–8, `d=2` 3–7 | 26 | 26 | [0](data/X10/fixed/CLOSURE.md) |
| 5 | 37 | 13 | 0 | 24 | `d=0` 5–12, `d=1,2` 4–11 | 31 | 33 | [4](data/X10/fixed/NEXT.md) |
| 6 | 71 | 21 | 1 | 49 | `d=0` 6–17, `d=1,2` 5–17, `d=3` 5–16 | 39 | 41 | 29 |

</details>

## GV and PT data

[File formats and PT extraction](data/GV%26PT/README.md) · [Sources](#sources)

| Model | GV rows (CSV) | PT degree (JSON) | Wall terms (CSV) | Integration archive (JSON.gz) |
|---|---:|---:|---:|---|
| X5 | [3,931](data/GV%26PT/X5/GV_X5.csv) | [1–33](data/GV%26PT/X5/PT_X5.json) | [269](data/GV%26PT/X5/boundary_X5.csv) | [Genus 0–85](data/GV%26PT/X5/integrated_X5.json.gz) |
| X6 | [3,917](data/GV%26PT/X6/GV_X6.csv) | [1–27](data/GV%26PT/X6/PT_X6.json) | [311](data/GV%26PT/X6/boundary_X6.csv) | [Genus 0–84](data/GV%26PT/X6/integrated_X6.json.gz) |
| X8 | [3,505](data/GV%26PT/X8/GV_X8.csv) | [1–28](data/GV%26PT/X8/PT_X8.json) | [453](data/GV%26PT/X8/boundary_X8.csv) | CYCLOPS input, genus 0–108 |
| X10 | [5,440](data/GV%26PT/X10/GV_X10.csv) | [1–22](data/GV%26PT/X10/PT_X10.json) | [834](data/GV%26PT/X10/boundary_X10.csv) | [Genus 0–109](data/GV%26PT/X10/integrated_X10.json.gz) |
| X10 · fixed flags | [3,406](data/X10/fixed/period130.csv) | — | None used | [Genus 0–130, conditional](data/X10/fixed/METHOD.md) |

## Worldsheet comparison

[Tables by model](data/GV%26PT/worldsheet/by-model) · [Wall crossing and shared inputs](data/GV%26PT/README.md#worldsheet-comparison)

| File | Contents |
|---|---|
| [Primitive MSW coefficients](data/GV%26PT/worldsheet/primitive.csv) | 1,813 coefficients through grade 36. We expanded four hypersurface traces directly and reconstructed ten other models by modularity. Polar data guided the choice of traces and supplied the reconstruction inputs. |
| [PT and GV pairs](data/GV%26PT/worldsheet/curves.csv) | 27,153 pairs satisfying the strict one-wall inequalities, with degree ≤ 120 and grade ≤ 36. Join to the primitive table on `(model, mu, grade)`. |
| [X10 examples](data/GV%26PT/worldsheet/high_genus.csv) | 63 of those pairs at degrees 3–15, including the primitive coefficient `H_j`. |
| [X10 fixed-polarization results](data/X10/fixed/RESULTS.md) | Ranks 1–10, 508 of 970 poles with geometric inputs and [616 with GV](data/X10/fixed/fixedgv_poles.csv). [Rank four](data/X10/fixed/FOLD.md) closes conditionally without GV. [Rank five](data/X10/fixed/NEXT.md) reaches grades 12, 9, 9 with GV. [Marked squares](data/X10/fixed/MULTI.md) extend ranks 6, 8 and 10. No wall-crossing formula. [Comparison](data/X10/fixed/closure_comparison.csv) · [349 free parameters](data/X10/fixed/fixedgv_inputs.json). |
| [X10 coefficient reader](code/python/x10_fixed/REPRODUCE.md) | Primitive and rational formulas through grade 64. [Geometry](data/X10/fixed/fixedgeo_through64.jsonl.gz) · [With GV](data/X10/fixed/fixedgv_through64.jsonl.gz) · [Rank 4 through grade 256](data/X10/fixed/closure_rank4_j256.csv.gz) · [Nonpolar constraints](data/X10/fixed/NONPOLAR.md) · [Rebuild archive](code/python/x10_fixed/calculation.zip). |
| [GV comparison](data/GV%26PT/worldsheet/gv_comparison.csv) · [Reference values](data/GV%26PT/worldsheet/gv_reference.csv) | 290 CYCLOPS checks through genus 111 cover 59 MSW coefficients. Of these checks, 175 use a nonpolar coefficient. |

## Lean code

[Lean 4 project guide](code/lean/README.md) · [Theorem 8.4 extension](code/lean/README.md#theorem-84-extension) · [Verification report in Chinese](code/lean/验收说明.md)

The formalizations are partial. Download the [verification archive](code/lean/MSW-Lean-verification-b149eaf.zip) and [Theorem 8.4 sources](code/lean/MSW-8.4-P0-b149eaf.zip) for revision `b149eaf`.

### Geometric hypotheses in Section 8

The [statement-by-statement guide](code/lean/README.md#reading-section-8-in-lean) separates the arguments checked in Lean from the geometric data that a sheaf on the decantic must supply. The [axiom report](code/lean/Audit.lean) records logical dependencies. A hypothesis passed to a theorem remains a hypothesis even when the report lists only standard Lean axioms.

| Statement | What Lean proves from the inputs | What the geometric argument supplies |
|---|---|---|
| Theorem 8.1, neutral grades $0\le j<r-2$ | [`NeutralBranch.index`](code/lean/NeutralBranch.lean#L113) eliminates the two curve degrees, excludes proper covers and evaluates the incidence sum. | The tilt and restriction estimates, the map from a rank-one ideal or the finite-rank alternative, the two ideals on the support, the projective fibres, the comparison with the weighted incidence integral, the weighted point identity and vanishing at negative level. |
| Proposition 8.3, first two corrections | [`Incidence`](code/lean/Incidence.lean#L49) combines the Euler contributions to the two correction terms. | The strata and their local index weights, including assumptions L and T. Agreement of total indices alone cannot determine separate local weights. |
| Theorem 8.4, fixed flux $d>0$, $r\ge 3d+11$ | [`ChargedGeometry.alternatives`](code/lean/ChargedGeometry.lean#L28) gives the degree alternatives. In the strict range $i<r-d-2$, [`Main84.strict`](code/lean/Main84.lean#L19) sums local lengths, glues compatible quotient maps uniquely on the supplied cover and proves the slope bound. | The existence of the filtration and the two ideals, the section and restriction maps, compatible charts and local frames, generic multiplicities and the support divisors. At equality the global construction of a stable sheaf without a section is a separate geometric step. |

The strengthened inequalities in Lemmas E.1 and E.2 and the realization of these data for all relevant sheaves and families on $X_{10}$ are outside the formalization. The finite lists in Appendices A, B and E are computer-assisted enumerations in Python. Their geometric interpretation and the choice of local index weights require separate arguments. Neither the archived coefficients nor the conditional reconstructions are certified by the Lean build.

## Sources

[Worldsheet and wall-crossing references](data/GV%26PT/README.md#sources)

### CYCLOPS collaboration

Sergei Alexandrov, Soheyla Feyzbakhsh, Albrecht Klemm, Boris Pioline and Thorsten Schimannek, for the CYCLOPS collaboration. [*Pushing the boundaries: new MSW invariants for compact Calabi–Yau threefolds*](https://arxiv.org/abs/2612.02600) (2026), arXiv:2612.02600 [hep-th].

[Rank-3 X10 companion note](https://doi.org/10.5281/zenodo.24757092) · [One-parameter data release](https://github.com/cyclops-collab/cyclops-public/tree/ca6be4bfc01dac2c7a9b9cce2e2148d45732616a/data/one-parameter) ([CC BY 4.0](https://github.com/cyclops-collab/cyclops-public/blob/ca6be4bfc01dac2c7a9b9cce2e2148d45732616a/LICENSE)) · [Data selection and changes](data/GV%26PT/README.md#sources)
