# MSW worldsheets and higher-rank invariants

**Contents** · [D4 indices](#higher-rank-d4-indices) · [X5, X6 and X8](#x5-x6-and-x8-through-rank-10) · [X10 modular forms](#x10-modular-forms) · [GV and PT data](#gv-and-pt-data) · [Worldsheet comparison](#worldsheet-comparison) · [Lean code](#lean-code) · [Sources](#sources)

This repository contains Maldacena–Strominger–Witten (MSW) indices for D4–D2–D0 states on Calabi–Yau threefolds, Gopakumar–Vafa (GV) and Pandharipande–Thomas (PT) invariants, and a comparison with MSW worldsheet predictions.

**The direct D4 tables use neither GV data nor wall crossing.** The separate X10 rank-3 reconstruction uses wall crossing to recover missing polar terms. In the curve comparison, wall crossing converts a primitive MSW index to a D6-framed PT index. The PT/GV correspondence then gives the GV invariant.

## Higher-rank D4 indices

Each coverage file lists the computed interval and first open grade for every charge sector. The X10 polar table includes explicitly marked conditional predictions.

| Hypersurface (CSV) | κ | Ranks | Series | Computed | Zeros | Nonzero | Open | Coverage |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| [X5 · quintic](data/X5/X5.csv) | 5 | 1–10 | 145 | 3,826 | 2,972 | 854 | 11,985 | [CSV](data/X5/X5_coverage.csv) |
| [X6 · sextic](data/X6/X6.csv) | 3 | 1–10 | 90 | 1,582 | 1,084 | 498 | 4,567 | [CSV](data/X6/X6_coverage.csv) |
| [X8 · octic](data/X8/X8.csv) | 2 | 1–10 | 65 | 849 | 510 | 339 | 2,333 | [CSV](data/X8/X8_coverage.csv) |
| [X10 · decantic](data/X10/X10.csv) | 1 | 1–50 | 675 | 91,345 | 66,973 | 24,372 | 1,360,021 | [CSV](data/X10/X10_coverage.csv) |

The [X10 report for ranks 11–50](data/X10/X10-coverage.md) gives the precise grade intervals, assumptions and revisions for all 640 series in the extension.

### Reading the indices

- `(X, r, d, j)` identifies a row. The rank `r` counts D4-branes. Each conjugate pair has one representative $0\le d\le\lfloor\kappa r/2\rfloor$ with $\mu=-d\bmod(\kappa r)$.
- The absolute grade `j` runs from 0 to `last_j`. **`cell=Z` means a computed zero. Missing polar grades are open.** In the coverage files, `first_E` is the support threshold and a blank `first_uncomputed_j` indicates complete polar coverage.
- `Omega` is integral, `bar_Omega = Omega + multicover` is rational and `q_power = -qhat0`. Use arbitrary-precision integers and exact fractions throughout the repository. The largest coefficients have hundreds of digits.

<details>
<summary>Calculation flags and conditional entries</summary>

For X5, X6 and X8 the `cell` column records the calculation used. The [rank and degree report](code/python/fixed_msw/COVERAGE.md) maps each sector to its range of Fourier grades.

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

For the first ten X10 ranks, `D` denotes direct geometry, `S` a rational matrix-stack calculation, `L` a local chart or branch argument, `A` additional incidence assumptions and `T` conditional neutral entries.

For X10 at ranks 11–50, the 24,261 nonzero entries fall into three groups. Here $i=j-\lfloor(r-1)d(r-d)/(2r)\rfloor$.

| Rows | Flags | Basis |
|---:|---|---|
| 2,300 | `D` | Direct formula |
| 5,050 | `A`, `Q`, `L`, `E`, `T`, plus `R` only at $i=2$ | Deformation arguments requiring review |
| 16,911 | All remaining nonzero entries | Conditional on intersection weights. Of these, 4,546 (`S` or `T7`–`T50`) also require a rank-two boundary assumption. |

</details>

### X5, X6 and X8 through rank 10

**All 300 sectors have at least three consecutive nonzero coefficients.** [Read the first three terms](code/python/fixed_msw/FIRST_TERMS.md) by rank and degree, with the exact leading power of $q$ and the [ten multicover adjustments](code/python/fixed_msw/FIRST_TERMS.md#multicover-adjustments) among those 900 entries. The extension retains all 866 original polar rows. The [rank and degree report](code/python/fixed_msw/COVERAGE.md) gives the grade intervals and summarizes the [first open calculation](code/python/fixed_msw/COVERAGE.md#first-open-polar-grade) in each unfinished sector. The new local calculations are research arguments that still need independent mathematical review.

| Model | Primitive coefficients through grade 1,000 | Sectors with at least three terms | Short sectors | Fourier grades |
|---|---|---:|---:|---|
| X5 | [3 series](data/X5/X5_primitive_j1000.csv) | 145/145 | 0 | [By rank and degree](code/python/fixed_msw/COVERAGE.md#x5-fourier-grades-by-rank-and-degree) |
| X6 | [2 series](data/X6/X6_primitive_j1000.csv) | 90/90 | 0 | [By rank and degree](code/python/fixed_msw/COVERAGE.md#x6-fourier-grades-by-rank-and-degree) |
| X8 | [2 series](data/X8/X8_primitive_j1000.csv) | 65/65 | 0 | [By rank and degree](code/python/fixed_msw/COVERAGE.md#x8-fourier-grades-by-rank-and-degree) |

The revision tables list previous and updated values for [sixteen X5 coefficients](code/python/fixed_msw/CALCULATION.md#revision-of-sixteen-x5-values) and [eight X6 coefficients](code/python/fixed_msw/CALCULATION.md#revision-of-eight-x6-values) at ranks 3–10. They include the repeated-line contributions. A [further X5 correction](code/python/fixed_msw/CALCULATION.md#revision-of-x5-rank-four-degree-eight) at rank 4, degree 8, grade 11 removes unstable extensions.

Only the rank-one series are expanded through grade 1,000 here. Their 7,007 rows include the rank-one polar entries already in the main tables. The [independent worldsheet trace check](code/python/fixed_msw/free_field.py) reproduces all 7,007 entries directly from the chosen lattice actions and oscillators.

The target counts nonzero rational coefficients `bar_Omega` in each independent series. A short series would have `three_terms=short`. All three coverage tables now have empty `qualified_grades` and every sector passes `three_without_extra_assumptions`. The higher-rank tables remain partial. Their 18,885 open polar grades are omitted.

**A separate [rank-two modular test](code/python/fixed_msw/RANK_TWO.md)** uses the MSW modular anomaly as an additional assumption. It predicts the last neutral polar coefficient on [X6](data/X6/X6_rank2_constraint.csv) and [X8](data/X8/X8_rank2_constraint.csv) and gives one relation among the four open [X5](data/X5/X5_rank2_constraint.csv) entries. These conditional results are excluded from the direct coverage totals. No GV, PT or wall-crossing calculation enters this test.

The [calculation notes](code/python/fixed_msw/CALCULATION.md) give the geometric inputs, rank-one modular basis and boundary assumptions. The [local calculation of extension weights](code/python/fixed_msw/PAIR_PROJECTION.md#local-weights-at-fixed-charge) uses an identity that also occurs in wall-crossing proofs. It compares local Milnor fibres at fixed charge, with no stability change or index from another chamber. The [Python generator](code/python/fixed_msw/build.py) reads no reference tables. The [verifier](code/python/fixed_msw/verify.py) checks lattice and multicover sums, tests tangent signs for 17,725,037 pairs of [fixed ideals](code/python/fixed_msw/line_ideals.py), recovers curve factors from the coefficients, compares them across ranks, [checks the tabulated values](code/python/fixed_msw/check_tables.py) and rebuilds the files in a temporary directory. Run from the repository root with Python 3.10 or newer.

```sh
python code/python/fixed_msw/build.py --output new-data
python code/python/fixed_msw/verify.py --data data
python code/python/fixed_msw/coverage_report.py --data new-data --output code/python/fixed_msw/COVERAGE.md --terms code/python/fixed_msw/FIRST_TERMS.md
```

### X10 modular forms

[`modular_form_X10.csv`](data/X10/modular_form_X10.csv) gives **five independent series at ranks 1–3**. Their expressions determine every grade under the MSW modular anomaly and the stated geometric assumptions. The two preview arrays use grades 0–16, with exponent `q_lead + j`. The direct coverage counts above remain unchanged.

- [Rank 1](https://arxiv.org/pdf/2301.08066#page=35) uses the two primitive coefficients $3,-575$.
- Rank 2 uses the [Hurwitz class number formula](https://arxiv.org/pdf/2312.12629#page=17). Our fixed-stability incidence calculations supply the three polar terms absent from `X10.csv`, subject to local sign assumptions.
- The [rank-3 reconstruction](https://arxiv.org/pdf/2612.02600#page=17) uses four direct entries and seven more polar terms obtained by [wall crossing](https://doi.org/10.5281/zenodo.24757092) from the [X10 PT file](data/GV%26PT/X10/PT_X10.json). The last neutral pole is 248,116,927,923 from `PT(21,-100)`. Subsequent coefficients require no additional curve data.

[Download the 5,005 coefficients](data/X10/X10_coefficients_j1000.csv) through **Fourier grade 1,000**. Each series has 1,001 rows including grade zero. The grade `j` counts powers above that sector’s prefactor. The curve degree `d` stays fixed. To reproduce the table from the repository root, run the [Python generator](data/X10/modular_form_X10.py) with Python 3.10 or newer. It uses the standard library and the adjacent modular form CSV.

```sh
python data/X10/modular_form_X10.py --grade 1000 --output X10_coefficients_j1000.csv
```

Use `--max-rank 2` to omit the rank-3 reconstruction. The generator checks both preview arrays at the requested grades up to 16.

<details>
<summary>Formula conventions and remaining boundary conditions</summary>

The row key `(r,d)` uses charge conjugation, so `(3,1)` covers both nonzero residues. `h` generates `bar_Omega` and `Omega_series` removes multicovers. `M(r,d)` is the weakly holomorphic part in that row. The columns `A` and `B` use $\Delta=\eta^{24}$ and `D_theta` is the Serre derivative. The mock terms use Hurwitz class numbers and the [rank-three Vafa–Witten series](https://arxiv.org/pdf/1709.10098#page=45). The weight is $-3/2$ and the mock depth is $r-1$.

Even with lower ranks fixed, the [modular constraints](https://arxiv.org/pdf/2204.02207#page=28) leave the following freedom. Grade ranges list all missing direct polar entries, including those related by a constraint.

| Rank | Polar entries | Direct entries | Modular constraints | Independent inputs still needed | Missing grades by degree |
|---:|---:|---:|---:|---:|---|
| 4 | 26 | 10 | 1 | 15 | `d=0` 4–8, `d=1` 3–8, `d=2` 3–7 |
| 5 | 37 | 13 | 0 | 24 | `d=0` 5–12, `d=1,2` 4–11 |
| 6 | 71 | 21 | 1 | 49 | `d=0` 6–17, `d=1,2` 5–17, `d=3` 5–16 |

At ranks 4 and 6 the single constraint can fix the last neutral pole once the other missing poles and the lower ranks are known. For example, at rank 4 the allowed addition $E_4^{11}E_6\,\eta^{-104}\sum_{k\in\mathbb Z}q^{(4k+\mu)^2/8}$ preserves the ten direct entries and changes the neutral coefficient at grade 4.

</details>

## GV and PT data

The PT files cover all genera in the listed positive degrees and include the normalization $P_0(x)=1$. X5, X6 and X10 also include GV values through degree 44 up to the archive genus limits.

| Model | GV rows (CSV) | PT degree (JSON) | Wall terms (CSV) | Integration archive (JSON.gz) |
|---|---:|---:|---:|---|
| X5 | [3,931](data/GV%26PT/X5/GV_X5.csv) | [1–33](data/GV%26PT/X5/PT_X5.json) | [269](data/GV%26PT/X5/boundary_X5.csv) | [Genus 0–85](data/GV%26PT/X5/integrated_X5.json.gz) |
| X6 | [3,917](data/GV%26PT/X6/GV_X6.csv) | [1–27](data/GV%26PT/X6/PT_X6.json) | [311](data/GV%26PT/X6/boundary_X6.csv) | [Genus 0–84](data/GV%26PT/X6/integrated_X6.json.gz) |
| X8 | [3,505](data/GV%26PT/X8/GV_X8.csv) | [1–28](data/GV%26PT/X8/PT_X8.json) | [453](data/GV%26PT/X8/boundary_X8.csv) | CYCLOPS input, genus 0–108 |
| X10 | [5,440](data/GV%26PT/X10/GV_X10.csv) | [1–22](data/GV%26PT/X10/PT_X10.json) | [834](data/GV%26PT/X10/boundary_X10.csv) | [Genus 0–109](data/GV%26PT/X10/integrated_X10.json.gz) |

Look up GV integers by `(degree, genus)`. Only explicit zeros count as vanishings. The `method` field identifies `periods`, `integration`, `bound`, `wall` or `CYCLOPS`. Wall terms also fix integration boundary conditions. X8 combines 3,052 CYCLOPS inputs with 453 wall calculations.

<details>
<summary>Extracting PT coefficients and reading wall terms</summary>

In a PT file, `numerators[str(d)]` gives $P_d(x)$ in ascending powers and `kappa` gives $\kappa$. For any Euler characteristic $m$, including negative values, use

$$
C(d)=\left\lfloor\min\left(\frac{d(d+\kappa)}{2\kappa},\frac{d(2d+\kappa)}{3\kappa}\right)\right\rfloor.
$$

$$
\mathrm{PT}(d,m)=(-1)^m[x^{m+C(d)}]\frac{P_d(x)}{\prod_{i=1}^{d}(1-x^i)^2}.
$$

At `m = 1 − genus`, each wall row satisfies `PT = GV + other_terms = P1 + P2 + P3 + E_or_p_ge_3`. These four terms count one rank-one emission, two rank-one emissions, one rank-two emission and exceptional or higher-charge contributions, respectively. Individual terms can be rational.

The compressed JSON archives contain `gv[genus][degree]` and the ambiguity coefficients `amb[genus]`. JSON object keys are strings.

</details>

## Worldsheet comparison

In the one-wall range, `PT = signed_pairing × MSW` and `GV = PT − higher_genera_term`.

| File | Contents |
|---|---|
| [Primitive MSW coefficients](data/GV%26PT/worldsheet/primitive.csv) | 1,813 coefficients through grade 36. We expanded four hypersurface traces directly and reconstructed ten other models by modularity. Polar data guided the choice of traces and supplied the reconstruction inputs. |
| [PT and GV pairs](data/GV%26PT/worldsheet/curves.csv) | 27,153 pairs satisfying the strict one-wall inequalities, with degree ≤ 120 and grade ≤ 36. Join to the primitive table on `(model, mu, grade)`. |
| [X10 examples](data/GV%26PT/worldsheet/high_genus.csv) | 63 of those pairs at degrees 3–15, including the primitive coefficient `H_j`. |
| [GV comparison](data/GV%26PT/worldsheet/gv_comparison.csv) · [Reference values](data/GV%26PT/worldsheet/gv_reference.csv) | 290 CYCLOPS checks through genus 111 cover 59 MSW coefficients. Of these checks, 175 use a nonpolar coefficient. |

The 27,153 pairs also appear in four files covering [four hypersurfaces and YS](data/GV%26PT/worldsheet/by-model/band.csv), [seven neighboring models](data/GV%26PT/worldsheet/by-model/neighbor_band.csv), [X322](data/GV%26PT/worldsheet/by-model/x322_band.csv) and [X2222](data/GV%26PT/worldsheet/by-model/x2222_band.csv). Their `m` column corresponds to `n = 1 − genus` in the combined table.

**All 570 pairs shared with the hypersurface files agree in both PT and GV.** The 290 CYCLOPS checks cover a subset of these pairs and also agree. The calculation reads the references only after computing the curves. The calculations share some polar inputs and wall-crossing assumptions. The X8 table uses CYCLOPS for 83 of the compared values.

## Lean code

The [Lean 4 project guide](code/lean/README.md) covers the partial formalizations of [Theorem 8.1](code/lean/NeutralBranch.lean#L113) and [Theorem 8.4](code/lean/ChargedGeometry.lean#L176), their geometric hypotheses and the build and audit commands.

In the strict range $d>0$, $r\ge 3d+11$ and $i<r-d-2$, the Theorem 8.4 extension [`Main84.strict`](code/lean/Main84.lean#L19) derives three results from more basic geometric hypotheses.

1. The sum of the local quotient lengths equals the global point count.
2. Compatible local quotient isomorphisms glue uniquely on the given cover, with the glued map commuting with the quotient projections.
3. Generic multiplicities and the decomposition of the support give the strict stability slope bound for subobjects of degree $0<k<r$.

The weighted decantic $X_{10}$ example tests all three results together in an algebraic model with $(r,d,i)=(14,1,3)$. The local quotient has length one, and the slope difference is $-700$, below the bound $-672$. One auxiliary projection fails to be linear over the chart ring. A full geometric proof still requires constructing the restriction maps and the other inputs for sheaves and families on $X_{10}$.

The [verification report in Chinese](code/lean/验收说明.md) records successful compilation under Lean 4.24.0 with no `sorry` or additional axioms. It includes a positive example and two deliberately broken variants that failed as expected. The report’s internal links refer to the unpacked extension.

Download the [verification archive](code/lean/MSW-Lean-verification-b149eaf.zip) and the [Theorem 8.4 extension](code/lean/MSW-8.4-P0-b149eaf.zip) for revision [`b149eaf`](https://github.com/HaibaraOperator/MSW-worldsheet-for-higher-rank-invariants/tree/b149eaf88481b05e803a14c84c7ce9a8ec5a21b3/code/lean). The default Lake build covers the original project. The extension has a separate verification procedure described in the report.

## Sources

The one-wall range follows Proposition 3.1 of *Worldsheet constructions and multiplet splitting in MSW theory*. The comparison assumes the stated geometry and stability conditions and identifies the protected trace with the MSW index. Wall conventions follow [Quantum geometry, stability and modularity](https://arxiv.org/abs/2301.08066).

### CYCLOPS collaboration

Sergei Alexandrov, Soheyla Feyzbakhsh, Albrecht Klemm, Boris Pioline and Thorsten Schimannek, for the CYCLOPS collaboration. [*Pushing the boundaries: new MSW invariants for compact Calabi–Yau threefolds*](https://arxiv.org/abs/2612.02600) (2026), arXiv:2612.02600 [hep-th].

For the [rank-3 reconstruction on X10](#x10-modular-forms), see also the [companion note by Alexandrov, Klemm and Pioline](https://doi.org/10.5281/zenodo.24757092).

The [CYCLOPS data release (2026)](https://github.com/cyclops-collab/cyclops-public/tree/ca6be4bfc01dac2c7a9b9cce2e2148d45732616a/data/one-parameter) supplies the X8 inputs and comparison references under [CC BY 4.0](https://github.com/cyclops-collab/cyclops-public/blob/ca6be4bfc01dac2c7a9b9cce2e2148d45732616a/LICENSE). We selected entries from the four hypersurfaces’ `GVTab` arrays, converted them to CSV and added method or comparison columns.
