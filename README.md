# MSW worldsheets and higher-rank invariants

**Contents** · [D4 indices](#higher-rank-d4-indices) · [GV and PT data](#gv-and-pt-data) · [Worldsheet comparison](#worldsheet-comparison) · [Lean code](#lean-code) · [Sources](#sources)

This repository contains Maldacena–Strominger–Witten (MSW) indices for D4–D2–D0 states on Calabi–Yau threefolds, Gopakumar–Vafa (GV) and Pandharipande–Thomas (PT) invariants, and a comparison with MSW worldsheet predictions.

**The higher-rank D4 calculation uses neither GV data nor wall crossing.** In the curve comparison, wall crossing converts a primitive MSW index to a D6-framed PT index. The PT/GV correspondence then gives the GV invariant.

## Higher-rank D4 indices

The first column links to polar coefficients for smooth generic hypersurfaces. The last gives coverage by rank and degree.

| Hypersurface (CSV) | κ | Ranks | Series | Computed | Zeros | Nonzero | Open | Coverage |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| [X5 · quintic](data/X5/X5.csv) | 5 | 1–6 | 57 | 518 | 442 | 76 | 1,260 | [CSV](data/X5/X5_coverage.csv) |
| [X6 · sextic](data/X6/X6.csv) | 3 | 1–6 | 36 | 218 | 163 | 55 | 529 | [CSV](data/X6/X6_coverage.csv) |
| [X8 · octic](data/X8/X8.csv) | 2 | 1–6 | 27 | 130 | 79 | 51 | 305 | [CSV](data/X8/X8_coverage.csv) |
| [X10 · decantic](data/X10/X10.csv) | 1 | 1–50 | 675 | 91,345 | 66,973 | 24,372 | 1,360,021 | [CSV](data/X10/X10_coverage.csv) |

The [X10 report for ranks 11–50](data/X10/X10-coverage.md) gives the precise grade intervals, assumptions and revisions for all 640 series in the extension.

### Reading the indices

- `(X, r, d, j)` identifies a row. The rank `r` counts D4-branes. Each conjugate pair has one representative $0\le d\le\lfloor\kappa r/2\rfloor$ with $\mu=-d\bmod(\kappa r)$.
- The absolute grade `j` runs from 0 to `last_j`. **`cell=Z` means a computed zero. Missing polar grades are open.** In the coverage files, `first_E` is the support threshold and a blank `first_uncomputed_j` indicates complete polar coverage.
- `Omega` is integral, `bar_Omega = Omega + multicover` is rational and `q_power = -qhat0`. Use arbitrary-precision integers and exact fractions throughout the repository. Some values have 113 digits.

<details>
<summary>Calculation flags and conditional entries</summary>

For all X5, X6 and X8 rows and the first ten X10 ranks, `D` denotes direct geometry, `S` a rational matrix-stack calculation, `L` a local chart or branch argument, `A` additional incidence assumptions and `T` conditional neutral entries.

For X10 at ranks 11–50, the 24,261 nonzero entries fall into three groups. Here $i=j-\lfloor(r-1)d(r-d)/(2r)\rfloor$.

| Rows | Flags | Basis |
|---:|---|---|
| 2,300 | `D` | Direct formula |
| 5,050 | `A`, `Q`, `L`, `E`, `T`, plus `R` only at $i=2$ | Deformation arguments requiring review |
| 16,911 | All remaining nonzero entries | Conditional on intersection weights. Of these, 4,546 (`S` or `T7`–`T50`) also require a rank-two boundary assumption. |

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

Lean formalizations are planned. This section will link each file to the result it formalizes.

## Sources

The one-wall range follows Proposition 3.1 of *Worldsheet constructions and multiplet splitting in MSW theory*. The comparison assumes the stated geometry and stability conditions and identifies the protected trace with the MSW index. Wall conventions follow [Quantum geometry, stability and modularity](https://arxiv.org/abs/2301.08066).

The [CYCLOPS collaboration (2026)](https://github.com/cyclops-collab/cyclops-public/tree/ca6be4bfc01dac2c7a9b9cce2e2148d45732616a/data/one-parameter) supplies the X8 inputs and comparison references under [CC BY 4.0](https://github.com/cyclops-collab/cyclops-public/blob/ca6be4bfc01dac2c7a9b9cce2e2148d45732616a/LICENSE). We selected entries from the four hypersurfaces’ `GVTab` arrays, converted them to CSV and added method or comparison columns.
