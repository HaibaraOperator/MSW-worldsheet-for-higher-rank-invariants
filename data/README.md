# D4 indices and coverage

[Repository overview](../README.md) · [X5](X5) · [X6](X6) · [X8](X8) · [X10](X10) · [GV and PT data](GV%26PT/README.md)

**The direct D4 tables use neither GV data nor wall crossing.** The separate X10 rank-3 reconstruction uses wall crossing to recover missing polar terms. In the curve comparison, wall crossing converts a primitive MSW index to a D6-framed PT index. The PT/GV correspondence then gives the GV invariant.

Each coverage file lists the computed interval and first open grade for every charge sector. The X10 polar table includes explicitly marked conditional predictions.

## Reading the indices

- `(X, r, d, j)` identifies a row. The rank `r` counts D4-branes. Each conjugate pair has one representative $0\le d\le\lfloor\kappa r/2\rfloor$ with $\mu=-d\bmod(\kappa r)$.
- The absolute grade `j` runs from 0 to `last_j`. **`cell=Z` means a computed zero. Missing polar grades are open.** In the coverage files, `first_E` is the support threshold and a blank `first_uncomputed_j` indicates complete polar coverage.
- `Omega` is integral, `bar_Omega = Omega + multicover` is rational and `q_power = -qhat0`. Use arbitrary-precision integers and exact fractions throughout the repository. The largest coefficients have hundreds of digits.

## Calculation flags for X5, X6 and X8

For X5, X6 and X8 the `cell` column records the calculation used. The [rank and degree report](../code/python/fixed_msw/COVERAGE.md) maps each sector to its range of Fourier grades.

| Flags | Method |
|---|---|
| `D`, `S`, `L` | Original direct geometry, matrix stack and local charts |
| `F` | Fixed-stability extension, including [neutral grades on the covers](../code/python/fixed_msw/CUBIC.md#further-neutral-grades-on-the-covers) |
| `I` | [Small curve ideals](../code/python/fixed_msw/CALCULATION.md#small-curve-ideals-flag-i) and [longer point configurations on X8](../code/python/fixed_msw/CALCULATION.md#octic-degree-two-with-six-to-ten-points-flag-i) |
| `Q`, `H` | Marked incidences, including the [pencil integrals](../code/python/fixed_msw/CALCULATION.md#three-marks-on-a-linear-pencil-flag-q), [four marks on X5](../code/python/fixed_msw/CALCULATION.md#four-marks-on-the-quintic-pencil-flag-q), [higher-degree bounds](../code/python/fixed_msw/CALCULATION.md#stronger-bounds-for-a-minimal-equation), [quintic degree 23](../code/python/fixed_msw/TWO.md) and the [X8 branch calculation](../code/python/fixed_msw/CALCULATION.md#degree-two-on-x8-through-loss-five-flag-q) |
| `J` | [Neutral cubics](../code/python/fixed_msw/CUBIC.md), [neutral quartics](../code/python/fixed_msw/QUARTIC.md), [neutral pencil pairs on X8](../code/python/fixed_msw/OCTIC_PENCILS.md), missed evaluations for [one](../code/python/fixed_msw/CALCULATION.md#a-single-missed-evaluation-on-a-graph-flag-j), [two or three](../code/python/fixed_msw/CALCULATION.md#a-divisor-of-two-or-three-points-on-the-graph-flag-j) points on a graph, [elliptic and double-fibre pairs](../code/python/fixed_msw/CALCULATION.md#two-further-pair-calculations-flag-j), [two marks on a graph pencil](../code/python/fixed_msw/CALCULATION.md#two-marks-on-a-graph-pencil-flag-j) and [generated pencil quotients](../code/python/fixed_msw/CALCULATION.md#generated-pencil-quotients-at-loss-two-flag-j) |
| `J` | [Two marks on a graph quadric](../code/python/fixed_msw/CALCULATION.md#two-marks-on-a-graph-quadric-flag-j), [residual lines, cubics and quartics on X5](../code/python/fixed_msw/QUINTIC_FLAGS.md), [sextic degree 11](../code/python/fixed_msw/LONGER_GRAPHS.md#first-sextic-residuals-at-degree-11), [octic degree five](../code/python/fixed_msw/CALCULATION.md#degree-five-on-the-double-octic-flags-j-and-g), [quintic degree seven](../code/python/fixed_msw/CALCULATION.md#quintic-degree-seven-at-the-second-loss-flag-j) and [degree twelve](../code/python/fixed_msw/CALCULATION.md#degree-twelve-on-the-quintic-flag-j), [X6 triple fibres](../code/python/fixed_msw/CALCULATION.md#sextic-degrees-six-and-nine-flag-j), [the rank-two quintic at grade four](../code/python/fixed_msw/QUADRIC.md), [neutral alternating nets](../code/python/fixed_msw/CALCULATION.md#rank-two-neutral-three-point-terms-flag-j) and the [first charged X8 mark](../code/python/fixed_msw/CALCULATION.md#rank-two-on-the-octic-with-one-charged-mark-flag-j) |
| `G` | [Two generated sections in rank two](../code/python/fixed_msw/CALCULATION.md#rank-two-with-two-generated-sections-flag-g), [marked residual lines](../code/python/fixed_msw/CALCULATION.md#rank-two-residual-lines-with-two-marks-flag-g), [the marked X5 cubic](../code/python/fixed_msw/CALCULATION.md#the-marked-rank-two-cubic-on-x5-flag-g), [first complementary graph matrices](../code/python/fixed_msw/CALCULATION.md#first-complementary-graph-matrices-flag-g), [three or four points on the complementary graph](../code/python/fixed_msw/LONGER_GRAPHS.md), [the rank-ten octic graph](../code/python/fixed_msw/GRAPH_POINT.md#degree-nine-on-x8-in-rank-ten), [elliptic matrices on X6](../code/python/fixed_msw/CALCULATION.md#elliptic-matrices-on-x6-flag-g), [rank-three pencils](../code/python/fixed_msw/CALCULATION.md#complementary-pencils-in-rank-three-flag-g), [ordered line pairs on X5](../code/python/fixed_msw/QUINTIC_FLAGS.md#complementary-ordered-lines-in-ranks-six-and-eight), [degree-twelve complements](../code/python/fixed_msw/CALCULATION.md#degree-twelve-as-the-complement-on-x5-flag-g), [marked graph matrices](../code/python/fixed_msw/CALCULATION.md#marked-matrices-on-x5-and-x6-flag-g), [even complements on X8](../code/python/fixed_msw/CALCULATION.md#even-complements-on-the-double-octic-flag-g) as well as the octic cubics in [degree one](../code/python/fixed_msw/CALCULATION.md#marked-cubic-on-the-double-octic-flag-g) and [degree three](../code/python/fixed_msw/CALCULATION.md#the-first-middle-cubic-on-x8-flag-g) and the [rank-five middle sector](../code/python/fixed_msw/CALCULATION.md#the-middle-quintic-on-x8-flag-g) |
| `Y` | [First pair of nonzero curve degrees](../code/python/fixed_msw/CALCULATION.md#first-pair-of-nonzero-curve-degrees-flag-y), [low-rank cases](../code/python/fixed_msw/CALCULATION.md#low-rank-reduction-for-the-first-pair), [neutral terms at grade r + 3](../code/python/fixed_msw/NEUTRAL.md), [longer neutral series](../code/python/fixed_msw/PAIR_PROJECTION.md), [degree-two pairs at zero charge](../code/python/fixed_msw/TWO_PAIRS.md), [longer degree-one series](../code/python/fixed_msw/CHARGED_PAIRS.md), [degree-two ribbons](../code/python/fixed_msw/RIBBON_PAIRS.md), [further X5 terms in degrees 1–3](../code/python/fixed_msw/QUINTIC_PAIRS.md), [elliptic and pencil pairs on X6](../code/python/fixed_msw/SEXTIC_PAIRS.md), [rank-ten graph poles on X8](../code/python/fixed_msw/OCTIC_PAIRS.md), [marked pencil poles on both covers](../code/python/fixed_msw/MARKED_POLES.md), [skew lines on X5](../code/python/fixed_msw/SKEW_PAIRS.md), [the sextic ribbon pole](../code/python/fixed_msw/SEXTIC_RIBBON.md), [longer octic pencil poles](../code/python/fixed_msw/OCTIC_POLES.md), [the rank-seven contact on X8](../code/python/fixed_msw/OCTIC_SEVEN.md), [one more mark on X5](../code/python/fixed_msw/CALCULATION.md#one-more-mark-on-a-pair-of-curve-ideals-flag-y), [moving X5 quartics](../code/python/fixed_msw/CALCULATION.md#a-marked-line-and-a-moving-quartic-on-x5-flag-y), [moving pencils on X6 and X8](../code/python/fixed_msw/RESIDUAL.md) and [the four elliptic contacts on X6](../code/python/fixed_msw/CALCULATION.md#a-marked-line-and-an-elliptic-residual-on-x6-flag-y) |
| `H` | [Six modifications in the middle sector of rank ten on X5 and X6](../code/python/fixed_msw/SIX.md) and [loss five in degree 12 on X6](../code/python/fixed_msw/SIX.md#three-more-coefficients-at-loss-five-on-x6) |
| `S2` | [Two marks on the rank-two middle square](../code/python/fixed_msw/CALCULATION.md#marked-square-flag-s2) and the extension count at one polynomial |
| `S3` | [Three marks on the rank-two middle square and the isolated primitive residual](../code/python/fixed_msw/THREE.md) |
| `S4` | [Equal-slope quartic and two extension orders](../code/python/fixed_msw/CALCULATION.md#weights-of-the-middle-quartic-on-x8-flag-s4) |
| `V` | [Two marks in degree three on X8](../code/python/fixed_msw/OCTIC.md), including two independent counts and the local signs at ranks 3 and 4 |

## X10 flags

The [X10 report for ranks 11–50](X10/X10-coverage.md) gives the precise grade intervals, assumptions and revisions for all 640 series in the extension. See the [X10 modular forms guide](X10/README.md) for the separate reconstruction.

For the first ten X10 ranks, `D` denotes direct geometry, `S` a rational matrix-stack calculation, `L` a local chart or branch argument, `A` additional incidence assumptions and `T` conditional neutral entries.

For X10 at ranks 11–50, the 24,261 nonzero entries fall into three groups. Here $i=j-\lfloor(r-1)d(r-d)/(2r)\rfloor$.

| Rows | Flags | Basis |
|---:|---|---|
| 2,300 | `D` | Direct formula |
| 5,050 | `A`, `Q`, `L`, `E`, `T`, plus `R` only at $i=2$ | Deformation arguments requiring review |
| 16,911 | All remaining nonzero entries | Conditional on intersection weights. Of these, 4,546 (`S` or `T7`–`T50`) also require a rank-two boundary assumption. |

## X5, X6 and X8 through rank 10

**All 300 sectors have at least three consecutive nonzero coefficients.** [Read the first three terms](../code/python/fixed_msw/FIRST_TERMS.md) by rank and degree, with the exact leading power of $q$ and the [ten multicover adjustments](../code/python/fixed_msw/FIRST_TERMS.md#multicover-adjustments) among those 900 entries. The extension retains all 866 original polar rows. The [rank and degree report](../code/python/fixed_msw/COVERAGE.md) gives the grade intervals and summarizes the [first open calculation](../code/python/fixed_msw/COVERAGE.md#first-open-polar-grade) in each unfinished sector. The new local calculations are research arguments that still need independent mathematical review.

The revision tables list previous and updated values for [sixteen X5 coefficients](../code/python/fixed_msw/CALCULATION.md#revision-of-sixteen-x5-values) and [eight X6 coefficients](../code/python/fixed_msw/CALCULATION.md#revision-of-eight-x6-values) at ranks 3–10. They include the repeated-line contributions. A [further X5 correction](../code/python/fixed_msw/CALCULATION.md#revision-of-x5-rank-four-degree-eight) at rank 4, degree 8, grade 11 removes unstable extensions.

The [primitive tables](../README.md#x5-x6-and-x8-through-rank-10) expand only the rank-one series through grade 1,000. Their 7,007 rows include the rank-one polar entries already in the main tables. The [independent worldsheet trace check](../code/python/fixed_msw/free_field.py) reproduces all 7,007 entries directly from the chosen lattice actions and oscillators.

The target counts nonzero rational coefficients `bar_Omega` in each independent series. A short series would have `three_terms=short`. All three coverage tables now have empty `qualified_grades` and every sector passes `three_without_extra_assumptions`. The higher-rank tables remain partial. Their 18,885 open polar grades are omitted.

### Rank-two modular test

The [rank-two modular test](../code/python/fixed_msw/RANK_TWO.md) uses the MSW modular anomaly as an additional assumption. It predicts the last neutral polar coefficient on [X6](X6/X6_rank2_constraint.csv) and [X8](X8/X8_rank2_constraint.csv) and gives one relation among the four open [X5](X5/X5_rank2_constraint.csv) entries. These conditional results are excluded from the direct coverage totals. No GV, PT or wall-crossing calculation enters this test.

### Reproducing the direct tables

The [calculation notes](../code/python/fixed_msw/CALCULATION.md) give the geometric inputs, rank-one modular basis and boundary assumptions. The [local calculation of extension weights](../code/python/fixed_msw/PAIR_PROJECTION.md#local-weights-at-fixed-charge) uses an identity that also occurs in wall-crossing proofs. It compares local Milnor fibres at fixed charge, with no stability change or index from another chamber. The [Python generator](../code/python/fixed_msw/build.py) reads no reference tables. The [verifier](../code/python/fixed_msw/verify.py) checks lattice and multicover sums, tests tangent signs for 17,725,037 pairs of [fixed ideals](../code/python/fixed_msw/line_ideals.py), recovers curve factors from the coefficients, compares them across ranks, [checks the tabulated values](../code/python/fixed_msw/check_tables.py) and rebuilds the files in a temporary directory. Run from the repository root with Python 3.10 or newer.

```sh
python code/python/fixed_msw/build.py --output new-data
python code/python/fixed_msw/verify.py --data data
python code/python/fixed_msw/coverage_report.py --data new-data --output code/python/fixed_msw/COVERAGE.md --terms code/python/fixed_msw/FIRST_TERMS.md
```
