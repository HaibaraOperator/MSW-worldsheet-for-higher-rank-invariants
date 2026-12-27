# MSW reconstruction on X5, X6 and X8

[Combined polar data through rank 10](COMBINED.md) · [Two orientations](DUAL.md) · [Rank 3 section tests and specialized forms](CUBIC_LIFTS.md) · [Surface restrictions](BOUNDARY.md) · [Optional GV inputs and differences](GV_RECURSION.md) · [Earlier polar coverage](COVERAGE.md) · [Rank 1–3 formulas](low/README.md) · [Rank 3 through grade 1,000](low/README.md#rank-three-through-grade-1000) · [Rank 4](FOUR.md) · [Rank 5](FIVE.md) · [Rank 6](SIX.md) · [Rank 7](SEVEN.md) · [Ranks 8 and 9 on X5, X6 and X8](EIGHT.md) · [Extra orders at ranks 4–6](CONTINUE.md) · [Additional geometry](INCIDENCE.md) · [Combined conditions](RESTRICTED.md) · [Lifted sections and remaining inputs](LIFT.md) · [Successive ranks](RESPONSE.md) · [Ranks 8–10](UPPER.md) · [Rank-ten pivot families](TEN.md) · [Higher-rank periods](PERIODS.md) · [Direct geometry](../fixed_msw/CALCULATION.md)

**Current tables.** Use [combined polar data](COMBINED.md) with the [high-degree extension](OUTER_AXES.md) and [negative-twist correction](TWIST.md). Four rank-seven entries use the [additional cubic matrix assumption](SEPTIC.md).

**Calculation history.** [Geometric results](DUAL.md) give 7,215 numerical polar positions, including two new [rank-three curve inputs](DUAL.md#two-rank-three-curve-inputs). Using the [extra quadric sections](QUADRIC_FRAMES.md), the separate GV specialization gives 11,171. Both leave 32, 12 and 10 directions at rank three. The [two-mark calculation on X5](QUINTIC_TWO.md) reduces X5 to 31 without GV. A [further optional calculation](FRAMED_THREE.md) reduces X6 and X8 to 11 and 9 with GV. The [degree-two equations](CUBIC_DEGREE_TWO.md) reduce them to 10 and 8 with GV. A [marked graph](GRAPH_MARK.md) and [line and conic quotients](OCTIC_QUOTIENTS.md) leave 6 on X8 with GV. The [middle-sector equation](OCTIC_MIDDLE.md) reduces X8 to 9 without GV or 5 with GV. The [degree-four equation](CUBIC_DEGREE_FOUR.md) and [degree-two equation](CUBIC_COMMUTING.md) reduce X5 to 29 with GV. The [marked pencil](PENCIL_POINT.md) and [alternating matrices](ALTERNATING.md) reduce this to 27 under additional hypotheses. The [degree-two frame calculation](TWO_CURVE_FRAMES.md) gives a further conditional reduction to 26. The [second marked pencil](TWO_POINTS.md) leaves 25 with GV. The [equal-width calculation](THIRD_EQUAL.md) leaves 24. The [neutral extension](NEUTRAL_FRAMES.md) gives 13 more numbers from geometry or 65 with GV, including the new neutral rank-ten grades on all three models with GV. With the [charged extensions](CHARGED.md), the [line lifts](LINE_AXES.md), the [positive quotient tests](FURTHER_AXES.md), the [restriction test](RESTRICTION_AXES.md), the [two-plane bound](NEAR_QUADRIC.md), the [residual line](QUADRIC_LINE.md), the [forced hyperplane cuts](FORCED_AXES.md), the [refined map bounds](FILTERED_AXES.md), [neutral slices](NEUTRAL_CUTS.md), [ordinary rank-two bounds](ORDINARY_AXES.md) and [hyperplane section tests](SECTION_AXES.md), the [combined tables](COMBINED.md) after the [two-source tests](PAIRED_AXES.md), [endpoint twists](ENDPOINT_AXES.md) and corrections give 7,250 numerical positions or 13,120 with the optional GV substitution, [short quadric count](QUADRIC_CUTS.md), [cubic boundary terms](CUBIC_CAP.md), [further restrictions](SPLIT_AXES.md) and [mixed cubic matrices](MIXED_CUBIC.md). The [partial GV recursion](GV_AFFINE.md) and its [extension](GV_UPPER.md) each remove 18 curve inputs. The new branch uses the fibre convention on X5. The [degree-six correction](SIX_CONTACT.md) changes [42 X5 positions](../../../data/X5/modular/dual_six_revisions.csv). The geometric and GV branches now agree on every common numerical position.

**Earlier optional GV branch.** The [separate tables](GV_RECURSION.md) use GV inputs for the curve factors. They give 3,073 additional conditional nonzero positions. The [X5 differences](../../../data/X5/modular/gv_differences.csv) include the degree-six discrepancy and two support signs.

**Review note for X5.** The [support sign comparison](SUPPORT_SIGN.md) lists nine entries at degrees 13 and 17 where the stored and direct fibre conventions differ. The main reconstruction uses the stored values. The original [degree-six calculation](QUINTIC_SIX.md) gives 29 earlier candidates at ranks 6–10, superseded by [the corrected calculation](SIX_CONTACT.md). The optional [degree-nine](NINE.md) and [degree-ten](QUINTIC_TEN.md) calculations each contribute four candidates at ranks 7–10.

The independent branch and the original modular files use the fixed-polynomial D4 calculation, additional local geometry and the MSW modular completion. They use **no GV or PT index data and no formula for a change of stability chamber**. The completion is additional theoretical input. No derivation of it from the compact worldsheet is assumed to have been proved here.

| Model | Polar positions through rank 10 | Counts | Exact expressions at ranks 1–3 | Expansions |
|---|---|---|---|---|
| X5 | [Polar CSV](../../../data/X5/modular/polar.csv) | [Rank](../../../data/X5/modular/summary.csv) · [Sector](../../../data/X5/modular/coverage.csv) | [Formula CSV](../../../data/X5/modular/modular_form_X5.csv) | [1](../../../data/X5/modular/X5_r1_j1000.csv) · [2](../../../data/X5/modular/X5_r2_j1000.csv) · [3](../../../data/X5/modular/X5_r3_j100.csv) |
| X6 | [Polar CSV](../../../data/X6/modular/polar.csv) | [Rank](../../../data/X6/modular/summary.csv) · [Sector](../../../data/X6/modular/coverage.csv) | [Formula CSV](../../../data/X6/modular/modular_form_X6.csv) | [1](../../../data/X6/modular/X6_r1_j1000.csv) · [2](../../../data/X6/modular/X6_r2_j1000.csv) · [3](../../../data/X6/modular/X6_r3_j100.csv) |
| X8 | [Polar CSV](../../../data/X8/modular/polar.csv) | [Rank](../../../data/X8/modular/summary.csv) · [Sector](../../../data/X8/modular/coverage.csv) | [Formula CSV](../../../data/X8/modular/modular_form_X8.csv) | [1](../../../data/X8/modular/X8_r1_j1000.csv) · [2](../../../data/X8/modular/X8_r2_j1000.csv) · [3](../../../data/X8/modular/X8_r3_j100.csv) |

| Current combined data · [assumptions](COMBINED.md) | Polar positions | Geometry | With GV | Nonzero with GV | Rank 3 inputs, geometry / GV | Inputs through rank 10, geometry / GV | Rank 10 pivot equations | Latest changes |
|---|---:|---:|---:|---:|---:|---:|---|---|
| [X5](../../../data/X5/modular/combined_gv_summary.csv) | 15,811 | [4,563](../../../data/X5/modular/combined_polar.csv) | [8,386](../../../data/X5/modular/combined_gv_polar.csv) | 5,414 | [23](../../../data/X5/modular/modular_form_r3_combined.csv) / [22](../../../data/X5/modular/modular_form_r3_combined_gv.csv) | 8,696 / 7,283 | [5](../../../data/X5/modular/r10_pivot_index.csv) | [Changes](../../../data/X5/modular/linked_mark_changes.csv) |
| [X6](../../../data/X6/modular/combined_gv_summary.csv) | 6,149 | [1,851](../../../data/X6/modular/combined_polar.csv) | [3,244](../../../data/X6/modular/combined_gv_polar.csv) | 2,160 | [10](../../../data/X6/modular/modular_form_r3_combined.csv) / [9](../../../data/X6/modular/modular_form_r3_combined_gv.csv) | 3,410 / 2,889 | [4](../../../data/X6/modular/r10_pivot_family.csv) | [Changes](../../../data/X6/modular/linked_boundary_changes.csv) |
| [X8](../../../data/X8/modular/combined_gv_summary.csv) | 3,182 | [1,101](../../../data/X8/modular/combined_polar.csv) | [1,552](../../../data/X8/modular/combined_gv_polar.csv) | 1,042 | [6](../../../data/X8/modular/modular_form_r3_combined.csv) / [5](../../../data/X8/modular/modular_form_r3_combined_gv.csv) | 1,835 / 1,616 | [3](../../../data/X8/modular/r10_pivot_family.csv) | [Changes](../../../data/X8/modular/linked_boundary_changes.csv) |
| **Total** | **25,142** | **7,515** | **13,182** | **8,616** | **39 / 36** | **13,941 / 11,788** | [Rank 10](TEN.md) | [Tests](LINKED_BOUNDARY.md) |

| [Nonnegative orders per sector](LONGER.md) | Rank 4 | Rank 5 | Rank 6 | Added formulas | [Inputs, geometry / GV](LONGER.md#all-order-formulas) |
|---|---:|---:|---:|---:|---|
| X5 | [60–61](../../../data/X5/modular/X5_r4_longer_ranges.csv) | [50–51](../../../data/X5/modular/X5_r5_longer_ranges.csv) | [45](../../../data/X5/modular/X5_r6_longer_ranges.csv) | 978 | [803](../../../data/X5/modular/modular_form_r6_combined.csv) / [671](../../../data/X5/modular/modular_form_r6_combined_gv.csv) through rank 6 |
| X6 | [62–63](../../../data/X6/modular/X6_r4_longer_ranges.csv) | [57–58](../../../data/X6/modular/X6_r5_longer_ranges.csv) | [46–47](../../../data/X6/modular/X6_r6_longer_ranges.csv) | 740 | [347](../../../data/X6/modular/modular_form_r6_combined.csv) / [310](../../../data/X6/modular/modular_form_r6_combined_gv.csv) through rank 6 |
| X8 | [61–62](../../../data/X8/modular/X8_r4_longer_ranges.csv) | [56–57](../../../data/X8/modular/X8_r5_longer_ranges.csv) | [44–45](../../../data/X8/modular/X8_r6_longer_ranges.csv) | 507 | [209](../../../data/X8/modular/modular_form_r6_combined.csv) / [204](../../../data/X8/modular/modular_form_r6_combined_gv.csv) through rank 6 |
| [Verification](longer_verify.py) | [Generator](longer_series.py) | [Bounds](LONGER.md#integer-recovery) | [Reader](read_combined.py) | **2,225** | [All-order families](LONGER.md#all-order-formulas) |

| [Modular families, geometry / GV](CUSP.md) | Ranks 1–6 | Rank 7 | Rank 8 | Rank 9 | Rank 10 | [Theta basis](CUSP.md#construction-of-the-basis) |
|---|---|---|---|---|---|---|
| [X5](../../../data/X5/modular/cusp_forms_check.csv) | [Geo](../../../data/X5/modular/cusp_low_combined.csv) / [GV](../../../data/X5/modular/cusp_low_combined_gv.csv) | [Geo](../../../data/X5/modular/modular_form_r7_combined.csv) / [GV](../../../data/X5/modular/modular_form_r7_combined_gv.csv) | [Geo](../../../data/X5/modular/modular_form_r8_combined.csv) / [GV](../../../data/X5/modular/modular_form_r8_combined_gv.csv) | [Geo](../../../data/X5/modular/modular_form_r9_combined.csv) / [GV](../../../data/X5/modular/modular_form_r9_combined_gv.csv) | [Geo](../../../data/X5/modular/modular_form_r10_combined.csv) / [GV](../../../data/X5/modular/modular_form_r10_combined_gv.csv) | [Basis and inverse](../../../data/X5/modular/cusp_basis.csv) |
| [X6](../../../data/X6/modular/cusp_forms_check.csv) | [Geo](../../../data/X6/modular/cusp_low_combined.csv) / [GV](../../../data/X6/modular/cusp_low_combined_gv.csv) | [Geo](../../../data/X6/modular/modular_form_r7_combined.csv) / [GV](../../../data/X6/modular/modular_form_r7_combined_gv.csv) | [Geo](../../../data/X6/modular/modular_form_r8_combined.csv) / [GV](../../../data/X6/modular/modular_form_r8_combined_gv.csv) | [Geo](../../../data/X6/modular/modular_form_r9_combined.csv) / [GV](../../../data/X6/modular/modular_form_r9_combined_gv.csv) | [Geo](../../../data/X6/modular/modular_form_r10_combined.csv) / [GV](../../../data/X6/modular/modular_form_r10_combined_gv.csv) | [Basis and inverse](../../../data/X6/modular/cusp_basis.csv) |
| [X8](../../../data/X8/modular/cusp_forms_check.csv) | [Geo](../../../data/X8/modular/cusp_low_combined.csv) / [GV](../../../data/X8/modular/cusp_low_combined_gv.csv) | [Geo](../../../data/X8/modular/modular_form_r7_combined.csv) / [GV](../../../data/X8/modular/modular_form_r7_combined_gv.csv) | [Geo](../../../data/X8/modular/modular_form_r8_combined.csv) / [GV](../../../data/X8/modular/modular_form_r8_combined_gv.csv) | [Geo](../../../data/X8/modular/modular_form_r9_combined.csv) / [GV](../../../data/X8/modular/modular_form_r9_combined_gv.csv) | [Geo](../../../data/X8/modular/modular_form_r10_combined.csv) / [GV](../../../data/X8/modular/modular_form_r10_combined_gv.csv) | [Basis and inverse](../../../data/X8/modular/cusp_basis.csv) |
| [Reader](read_cusp.py) | [Files](CUSP.md#files) | [Checks](CUSP.md#reproduction) | [Coefficients](cusp_series.py) | [Generator](cusp_forms.py) | [Periods](PERIODS.md) | [Construction](cusp_basis.py) |

| [Orders needed at fixed lower ranks](ORDER_RANK.md) | Rank 3 | Rank 4 | Rank 5 | Rank 6 | Rank 7 | Rank 8 | Rank 9 | Rank 10 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| [X5, geometry / GV](../../../data/X5/modular/order_curves.csv) | 3 / 3 | 10 / 10 | 18 / 14 | 29 / 23 | 45 / 34 | 67 / 55 | 96 / 80 | 135 / 117 |
| [X6, geometry / GV](../../../data/X6/modular/order_curves.csv) | 2 / 2 | 8 / 8 | 12 / 11 | 20 / 17 | 30 / 23 | 43 / 36 | 60 / 50 | 84 / 73 |
| [X8, geometry / GV](../../../data/X8/modular/order_curves.csv) | 2 / 2 | 7 / 7 | 11 / 11 | 16 / 15 | 24 / 21 | 34 / 29 | 47 / 40 | 62 / 55 |

| [Extended nonnegative orders](UPPER_SERIES.md) | Rank 7 | Rank 8 | Rank 9 | Extra coefficient polynomials |
|---|---:|---:|---:|---:|
| [X5](../../../data/X5/modular/X5_r7_longer_check.csv) | [12](../../../data/X5/modular/X5_r7_longer.csv) | 5 | 0 | 54 |
| [X6](../../../data/X6/modular/X6_r7_longer_check.csv) | [19](../../../data/X6/modular/X6_r7_longer.csv) | 3 | 0 | 132 |
| [X8](../../../data/X8/modular/X8_r7_longer_check.csv) | [20](../../../data/X8/modular/X8_r7_longer.csv) | [5](../../../data/X8/modular/X8_r8_longer.csv) | [2](../../../data/X8/modular/X8_r9_longer.csv) | 159 |

| [Change with ranks 1–6 fixed](UPPER_SHIFT.md) | Nonnegative positions, ranks 7–10 | Of which rank 10 | Example differences only |
|---|---:|---:|---|
| [X5](../../../data/X5/modular/upper_shift_check.csv) | 880 | 260 | [Geometry](../../../data/X5/modular/upper_shift_combined.csv) / [GV](../../../data/X5/modular/upper_shift_combined_gv.csv) |
| [X6](../../../data/X6/modular/upper_shift_check.csv) | 540 | 160 | [Geometry](../../../data/X6/modular/upper_shift_combined.csv) / [GV](../../../data/X6/modular/upper_shift_combined_gv.csv) |
| [X8](../../../data/X8/modular/upper_shift_check.csv) | 380 | 110 | [Geometry](../../../data/X8/modular/upper_shift_combined.csv) / [GV](../../../data/X8/modular/upper_shift_combined_gv.csv) |

An optional [two-mark calculation](CUBIC_TWO.md) fixes one further rank-three input on each of X6 and X8 under additional geometric hypotheses. The specialized [X6](../../../data/X6/modular/X6_r3_cubic_two.csv) and [X8](../../../data/X8/modular/X8_r3_cubic_two.csv) families have 14 and 10 inputs left respectively. The main files preserve the original parameter choices.

The first two ranks determine all orders under the assumptions below. The X5 rank-two result uses four conditional counts. The rank-three series are exact affine families. Each `u_d_j` is the integer index at the indicated missing grade. Multiply each parameter by the value in its column and add to the corresponding constant. **A constant term alone may depend on a choice of origin.** It gives the index only if every parameter coefficient in the row vanishes. Ranks one and two run through grade 1,000. For rank three the original files give grades 0–100 and the [X5](../../../data/X5/modular/X5_r3_extended.csv), [X6](../../../data/X6/modular/X6_r3_extended.csv) and [X8](../../../data/X8/modular/X8_r3_extended.csv) extensions give grades 101–200. The extension keeps every free column. [The independent interpolation check](continue3.py) recovers the changes in all coefficients from the homogeneous principal parts and checks every original column. The constants come from [the full lower-rank expansion](low/extend.py). See [the low-rank guide](low/README.md) for conventions and the original affine X5 family.

The [low-rank pencil calculation](LOW_PENCILS.md) adds five conditional values under flag `LP`. Each model gains one rank-three pole. X6 and X8 each gain one rank-four pole. The [X5](../../../data/X5/modular/low_pencils.csv), [X6](../../../data/X6/modular/low_pencils.csv) and [X8](../../../data/X8/modular/low_pencils.csv) term tables separate the ordinary and complementary contributions. The [marked cubic on X5](MARKED_CUBIC.md) adds one more conditional rank-three value under flag `MC`. Its [signed contributions](../../../data/X5/modular/marked_cubic.csv) include the repeated line. The specialized series and formulas use these values. To recover the larger family, rebuild in a fresh directory omitting `pencil_low.py` and `marked_cubic.py`.

The [rank-four calculation](FOUR.md) extends the affine construction to rank four. It uses the physical integrality assumption after multicover subtraction. The formula includes a Cauchy integral for the affine origin and explicit Jacobi products for the preceding-rank responses.

| Model | Rank 4 polar and first ten nonpolar coefficients per sector | All-order polynomial terms | Dependence on the preceding rank, through rank 10 |
|---|---|---|---|
| X5 | [351 rows](../../../data/X5/modular/X5_r4_first10.csv) | [CSV](../../../data/X5/modular/modular_form_r4.csv) | [Response](../../../data/X5/modular/response.csv) |
| X6 | [175 rows](../../../data/X6/modular/X6_r4_first10.csv) | [CSV](../../../data/X6/modular/modular_form_r4.csv) | [Response](../../../data/X6/modular/response.csv) |
| X8 | [115 rows](../../../data/X8/modular/X8_r4_first10.csv) | [CSV](../../../data/X8/modular/modular_form_r4.csv) | [Response](../../../data/X8/modular/response.csv) |

The [rank-five calculation](FIVE.md) eliminates the rank-four initial condition from the integral. It gives the complete dependence on all the remaining rank-three, four and five inputs under the same existence and integrality assumptions. In these series a parameter may be needed even for a polar entry. The parameter count includes earlier ranks.

| Model | Polar and first seven nonpolar coefficients per sector | All-order polynomial terms | Free inputs at ranks 3–5 | Dependence on the rank two steps below, through rank 10 |
|---|---|---|---:|---|
| X5 | [566 rows](../../../data/X5/modular/X5_r5_first7.csv) | [CSV](../../../data/X5/modular/modular_form_r5.csv) | 430 | [Response](../../../data/X5/modular/response_two.csv) |
| X6 | [253 rows](../../../data/X6/modular/X6_r5_first7.csv) | [CSV](../../../data/X6/modular/modular_form_r5.csv) | 185 | [Response](../../../data/X6/modular/response_two.csv) |
| X8 | [159 rows](../../../data/X8/modular/X8_r5_first7.csv) | [CSV](../../../data/X8/modular/modular_form_r5.csv) | 115 | [Response](../../../data/X8/modular/response_two.csv) |

The [extended tables](CONTINUE.md) give 45 nonpolar orders per charge at rank four, 25 at rank five, and 15 on X5 or 11 on X6 and X8 at rank six. They retain all free parameters.

The [rank-six family](SIX.md) is quadratic in the unknown integer indices. **Read the series, products and covers together.** The [reader](read_six.py) accepts integer assignments and distinguishes conditional fixed results from values that depend on the assignment. The formula uses a reduced polynomial at the origin and an explicit homogeneous interpolation for changes of the inputs. See [the charge blocks](BLOCKS.md) for the auxiliary choice and finite zero test.

| Model | Polar and first four nonnegative powers per sector | Additional terms | Reduced expression | Free inputs at ranks 3–6 |
|---|---|---|---|---:|
| X5 | [987 rows](../../../data/X5/modular/X5_r6_first4.csv) | [Products](../../../data/X5/modular/r6_products.csv) · [Covers](../../../data/X5/modular/r6_covers.csv) | [Polynomial](../../../data/X5/modular/modular_form_r6.csv) · [Operators](../../../data/X5/modular/r6_operators.csv) | 1,009 |
| X6 | [418 rows](../../../data/X6/modular/X6_r6_first4.csv) | [Products](../../../data/X6/modular/r6_products.csv) · [Covers](../../../data/X6/modular/r6_covers.csv) | [Polynomial](../../../data/X6/modular/modular_form_r6.csv) · [Operators](../../../data/X6/modular/r6_operators.csv) | 432 |
| X8 | [231 rows](../../../data/X8/modular/X8_r6_first4.csv) | [Products](../../../data/X8/modular/r6_products.csv) · [Covers](../../../data/X8/modular/r6_covers.csv) | [Polynomial](../../../data/X8/modular/modular_form_r6.csv) · [Operators](../../../data/X8/modular/r6_operators.csv) | 248 |

The [rank 8–10 files](UPPER.md) give every rational and integer polar index as a function of the remaining integer coordinates and the raw anomaly integrals. Use the [reader](read_upper.py) with the polynomial, dual and polar tables together. It checks the full principal part over the rationals, including zero rows and variable covers.

Under an additional hypothesis the [shared curve equations](SHARED.md) relate 982 free polar inputs across the three models. They eliminate 673 choices on X5 and 42 on X6. They also test divisibility on all three. These substitutions are optional and leave the main parameterization intact. The [stronger rank-zero hypothesis](RANK_ZERO.md) gives 46 numerical candidates on X6 and 39 on X8. Its equation sets include the shared substitutions. The optional [X8 marked degree-three calculation](OCTIC_THREE.md) gives 29 additional candidates at ranks 8–10, four within the original support range. The [degree-four conic calculation](OCTIC_FOUR.md) adds five more.

The [additional incidences](INCIDENCE.md) contribute 322 conditional values at ranks 5–10. Of these, 286 use the extra hypothesis for pairs. Each summary reports counts both with and without those 286. The [response calculation](RESPONSE.md) gives the exact dependence of each pivot on the preceding rank, holding all earlier ranks fixed. The [three-charge calculation](TRIPLE.md) gives the effect of changing inputs two ranks below. The [three-step tables](BLOCKS.md#response-tables-through-rank-ten) cover all dependent poles at ranks 7–10, including the mixed dependence on rank three. Ranks 7–10 have a [recursive period representation](PERIODS.md) and rational interpolation matrices. The coefficients of a unique physical series remain unknown. The number of free coordinates at each rank holds the lower ranks fixed and counts dimensions over the rationals for the supplied constraints.

On X5, [degree-five geometry](QUINTIC_FIVE.md) and [linear minors in degree fifteen](SCROLL.md) are optional refinements of the shared equations. The latter gives [one conditional rank-ten value](../../../data/X5/modular/scroll.csv) at grade 52. A [genus-one Euler integral](ELLIPTIC.md) supplies the missing elliptic coordinate under further assumptions and gives [146 candidate indices](../../../data/X5/modular/elliptic_candidates.csv). These options leave the primary polar status unchanged.

## Quintic at rank two

The new [four poles](../../../data/X5/modular/quintic_poles.csv) and [signed contributions](../../../data/X5/modular/quintic_terms.csv) are evaluated by [quintic.py](quintic.py). They use geometric classification and local weight assumptions, including extension and stack weights. They are research calculations requiring independent review. There is no assertion of machine verification.

| Degree | Grade | Rational index | Integer index | Argument |
|---:|---:|---:|---:|---|
| 0 | 5 | −33,337,210,300 | −33,337,210,300 | [Neutral](QUINTIC_NEUTRAL.md) |
| 1 | 5 | 43,202,895,250 | 43,202,895,250 | [Line](QUINTIC_LINE.md) |
| 4 | 5 | −6,018,459,251,750 | −6,018,459,251,750 | [Residual quartic](QUINTIC_QUARTIC.md) |
| 5 | 5 | −439,524,971,175 | −439,524,985,800 | [Middle square](QUINTIC_SQUARE.md) |

Writing $b_d=\bar\Omega_{2,d}[5]$, the four evaluations satisfy $25b_0-34b_1-b_4+10b_5=-679119156000$. This check helped identify a sign issue in the proper-section term of the middle square during development. It is therefore a consistency check with a known equation. The final computation evaluates all four expressions before testing that equation. Omitting these new assumptions restores three free coordinates at rank two and their effect on rank three.

## Reading the tables

- `polar.csv` contains every admissible negative exponent. The key is `r,d,j`. The actual exponent is `q_power`. Read integers and rational numbers using exact arithmetic. `mu` is the residue of $-d$ modulo $kr$. The two signs label conjugate sectors.
- `fixed` means imported from the original direct table and retains its flags and assumptions. `conditional` records additional geometric input. `modular` denotes a solved coefficient on X6 or X8. `dependent` identifies an equation pivot still depending on open data. `free` identifies an independent input. Empty index fields mean unresolved. An explicit zero is a value.
- `covers.csv` has one line per charge division with an allowed lower grade. Sum the lower integer indices divided by `divisor` squared to get `multicover`. Add it to `Omega` to obtain `bar_Omega`. A cover with an unknown lower index can leave this correction blank.
- `summary.csv` counts independent charge sectors, theta monomials, auxiliary zeros, physical polar slots, homogeneous dimension, modular equations and the five data statuses. `coverage.csv` splits these counts by degree. `known_Omega_zero` counts integer-index zeros.
- `theta.csv` specifies the basis for all ranks. `weights.csv` and `moments.csv` give the two sides of each [period equation](PERIODS.md#finite-equations-and-arbitrary-continuation). Join them to `pivots.csv` by rank and column number. `known_other_terms` excludes the pivot. The rank-two pivot is already resolved. The rank-four and rank-five right sides are in `r4_anomaly.csv` and `r5_anomaly.csv` with their parameter dependence. Higher-rank periods require lower-rank functions.
- `modular_form_X*.csv` and `X*_polar_map.csv` use the separate [low-rank basis](low/README.md). Here `dependent` labels a pivot of the low-rank calculation even if later evaluated. The map also records auxiliary zeros and particular solutions. The published X5 formulas incorporate the four values above.

## Reproduce

Use Python 3.12 with `python-flint` 0.9.0 and assertions enabled. From this directory run the following commands. The first command selects only the three direct tables. The low-rank generator has an independent, checked subset of those rows in [direct_inputs.csv](low/direct_inputs.csv).

```sh
python import_fixed.py ../../../data
python low/run_set.py
python low/run_set.py --check --previous ../../../data
python quintic.py
python pencil_low.py
python marked_cubic.py
python specialize.py
python low/readback.py
python principal.py
python incidence.py
python export.py
python verify.py
python check_period.py
python jacobi.py
python response.py
python low/extend.py
python four.py
python four.py --opts 200 280 256 140 940 1
python four_export.py
python unequal.py
python fifth_bounds.py
python fifth.py --opts 170 112 60 105 620 1
python fifth.py --opts 200 300 256 160 980 1
python fifth_export.py
python shift_check.py
```

To reproduce the larger two-rank responses, compile the local integer summation routine as a shared library. For example, on Linux run

```sh
cc -O3 -fPIC -shared -o bands.so bands.c
python stream.py ./bands.so
python wide.py --lib ./bands.so --check
python verify_response.py
```

On Windows, `zig cc -O3 -shared -o bands.dll bands.c` and the path `./bands.dll` work as well. The shared library is optional for computing the rank-five family itself.

The rank-six calculation uses both summation libraries. Use a compiler supporting signed 128-bit integers. For the two larger integrations, running one model at a time reduces peak memory. The commands below use the directory of the earlier runs.

```sh
cc -O3 -fPIC -shared -o trace4.so trace4.c
python direct4.py ./trace4.so
python cancellation.py --lib ./trace4.so
python block_test.py ./trace4.so
python four.py --k 5 --depth 12 --opts 168 130 76 119 730 1
python four.py --k 5 --depth 12 --opts 200 296 256 140 940 1
python extend_four.py
python generate.py --r 6 --depth 4 --lib ./trace4.so --bands ./bands.so
python third_response.py 2 3 5
for k in 2 3 5
do
  python wide3.py "$k" 6 ./bands.so
done
python sixth.py --k 2 3 --lib ./bands.so --threads 1
python sixth.py --k 5 --lib ./bands.so --opts 172 144 76 122 820 150 8
python sixth.py --k 2 3 --lib ./bands.so --threads 1 --opts 200 360 288 190 1180 252 9
python sixth.py --k 5 --lib ./bands.so --opts 200 328 256 172 1010 252 8
python sixth_bounds.py ./bands.so
python sixth_export.py
python shift_six.py ./bands.so
python verify_six.py
```

Intermediate files appear under `inputs/`, `low/data/` and `basis/`. The published files are in `data/X*/modular/`. The unnormalized `relations.csv` and preliminary `dimensions.csv` are scratch outputs. The specialized readback expands the saved formulas independently. The low-rank tests change both the kernel representative and the auxiliary vectors. The higher-rank tests check every polar position, the normalized equations and the change of basis. The low-rank diagnostic in `check_period.py` is separate from all index assignments. The integrations at ranks four, five and six each use two precisions. The compilers require agreement of the recovered integers. The analytic error estimates are in [FOUR.md](FOUR.md#a-bound-on-the-period-calculation), [FIVE.md](FIVE.md#bounds-for-the-second-run) and [SIX.md](SIX.md#checks-on-integer-recovery).
