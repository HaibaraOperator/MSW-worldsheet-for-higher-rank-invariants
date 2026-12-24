# GV and PT data

[Repository overview](../../README.md#gv-and-pt-data) · [X5](X5) · [X6](X6) · [X8](X8) · [X10](X10) · [Worldsheet files](worldsheet)

The [coverage table](../../README.md#gv-and-pt-data) links to each model's Gopakumar–Vafa (GV) and Pandharipande–Thomas (PT) data. The PT files cover all genera in the listed positive degrees and include the normalization $P_0(x)=1$. X5, X6 and X10 also include GV values through degree 44 up to the archive genus limits.

Look up GV integers by `(degree, genus)`. Only explicit zeros count as vanishings. The `method` field identifies `periods`, `integration`, `bound`, `wall` or `CYCLOPS`. Wall terms also fix integration boundary conditions. X8 combines 3,052 CYCLOPS inputs with 453 wall calculations.

## Extracting PT coefficients and reading wall terms

In a PT file, `numerators[str(d)]` gives $P_d(x)$ in ascending powers and `kappa` gives $\kappa$. For any Euler characteristic $m$, including negative values, use

$$
C(d)=\left\lfloor\min\left(\frac{d(d+\kappa)}{2\kappa},\frac{d(2d+\kappa)}{3\kappa}\right)\right\rfloor.
$$

$$
\mathrm{PT}(d,m)=(-1)^m[x^{m+C(d)}]\frac{P_d(x)}{\prod_{i=1}^{d}(1-x^i)^2}.
$$

At `m = 1 − genus`, each wall row satisfies `PT = GV + other_terms = P1 + P2 + P3 + E_or_p_ge_3`. These four terms count one rank-one emission, two rank-one emissions, one rank-two emission and exceptional or higher-charge contributions, respectively. Individual terms can be rational.

The compressed JSON archives contain `gv[genus][degree]` and the ambiguity coefficients `amb[genus]`. JSON object keys are strings.

## Worldsheet comparison

In the one-wall range, `PT = signed_pairing × MSW` and `GV = PT − higher_genera_term`.

| File | Contents |
|---|---|
| [Primitive MSW coefficients](worldsheet/primitive.csv) | 1,813 coefficients through grade 36. We expanded four hypersurface traces directly and reconstructed ten other models by modularity. Polar data guided the choice of traces and supplied the reconstruction inputs. |
| [PT and GV pairs](worldsheet/curves.csv) | 27,153 pairs satisfying the strict one-wall inequalities, with degree ≤ 120 and grade ≤ 36. Join to the primitive table on `(model, mu, grade)`. |
| [X10 examples](worldsheet/high_genus.csv) | 63 of those pairs at degrees 3–15, including the primitive coefficient `H_j`. |
| [GV comparison](worldsheet/gv_comparison.csv) · [Reference values](worldsheet/gv_reference.csv) | 290 CYCLOPS checks through genus 111 cover 59 MSW coefficients. Of these checks, 175 use a nonpolar coefficient. |

The 27,153 pairs also appear in four files covering [four hypersurfaces and YS](worldsheet/by-model/band.csv), [seven neighboring models](worldsheet/by-model/neighbor_band.csv), [X322](worldsheet/by-model/x322_band.csv) and [X2222](worldsheet/by-model/x2222_band.csv). Their `m` column corresponds to `n = 1 − genus` in the combined table.

**All 570 pairs shared with the hypersurface files agree in both PT and GV.** The 290 CYCLOPS checks cover a subset of these pairs and also agree. The calculation reads the references only after computing the curves. The calculations share some polar inputs and wall-crossing assumptions. The X8 table uses CYCLOPS for 83 of the compared values.

## Sources

The one-wall range follows Proposition 3.1 of *Worldsheet constructions and multiplet splitting in MSW theory*. The comparison assumes the stated geometry and stability conditions and identifies the protected trace with the MSW index. Wall conventions follow [Quantum geometry, stability and modularity](https://arxiv.org/abs/2301.08066).

[The CYCLOPS paper and companion note](../../README.md#cyclops-collaboration) describe the collaboration's results. The [CYCLOPS data release (2026)](https://github.com/cyclops-collab/cyclops-public/tree/ca6be4bfc01dac2c7a9b9cce2e2148d45732616a/data/one-parameter) supplies the X8 inputs and comparison references under [CC BY 4.0](https://github.com/cyclops-collab/cyclops-public/blob/ca6be4bfc01dac2c7a9b9cce2e2148d45732616a/LICENSE). We selected entries from the four hypersurfaces’ `GVTab` arrays, converted them to CSV and added method or comparison columns.
