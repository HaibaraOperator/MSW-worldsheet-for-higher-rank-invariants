# GV and PT data and the MSW worldsheet comparison

Start with [the 290 reference comparisons](worldsheet/gv_comparison.csv) to see how individual worldsheet coefficients enter the calculation. For the larger set of curve counts, use [the 27,153 PT/GV pairs](worldsheet/curves.csv). The tables for individual hypersurfaces below cover a different range and include PT generating functions.

**Where wall crossing enters.** The primitive MSW trace supplies a D4–D2–D0 index. A Pandharipande–Thomas (PT) stable pair includes a D6 framing. The comparison uses a wall-crossing formula to obtain the framed PT index, followed by the PT/Gopakumar–Vafa (GV) correspondence. The [separate higher-rank D4 tables](../README.md) were evaluated without these GV tables or wall-crossing formulas.

## Hypersurface data

| Target | GV records | Complete through degree | PT numerators | Wall contributions | Integration archive |
|---|---:|---:|---|---|---|
| X5 · quintic | [3,931](X5/GV_X5.csv) | 33 | [PT_X5.json](X5/PT_X5.json) | [269 rows](X5/boundary_X5.csv) | [Through genus 85](X5/integrated_X5.json.gz) |
| X6 · sextic | [3,917](X6/GV_X6.csv) | 27 | [PT_X6.json](X6/PT_X6.json) | [311 rows](X6/boundary_X6.csv) | [Through genus 84](X6/integrated_X6.json.gz) |
| X8 · octic | [3,505](X8/GV_X8.csv) | 28 | [PT_X8.json](X8/PT_X8.json) | [453 rows](X8/boundary_X8.csv) | CYCLOPS input through genus 108 |
| X10 · decantic | [5,440](X10/GV_X10.csv) | 22 | [PT_X10.json](X10/PT_X10.json) | [834 rows](X10/boundary_X10.csv) | [Through genus 109](X10/integrated_X10.json.gz) |

The cutoff is the last degree for which these files cover all genera and give a complete PT function. For X5, X6 and X10, the GV files also contain degrees through 44 up to the genus limits in the last column. A missing row is uncomputed. An explicit zero is a value.

* **GV** — Each row gives the integer at `(degree, genus)`. The `method` field identifies period calculations (`periods`), direct integration (`integration`), genus-bound zeros (`bound`), wall calculations (`wall`) or published input (`CYCLOPS`). Wall calculations also supply boundary conditions for the integrations.
* **Wall contributions** — At Euler characteristic `m = 1 − genus`, each row satisfies `PT = GV + other_terms = P1 + P2 + P3 + E_or_p_ge_3`. The contributions come from a single rank-one emission, a pair of rank-one emissions, a rank-two emission, and exceptional or higher-charge terms, respectively. Individual terms can be fractions.
* **Integration archives** — Each gzip file contains JSON with the model, degree and genus limits, `gv[genus][degree]` and the ambiguity coefficients `amb[genus]`. JSON object keys are strings. For X8 the 3,052 entries at genera 0–108 and degrees 1–28 are imported from CYCLOPS. The remaining 453 entries use the wall calculation.

### Recovering a PT coefficient

In each PT file, `numerators[str(d)]` lists the coefficients of `P_d(x)` in ascending powers, including zeros. Use the intersection number `kappa` in the same file. The signed expansion is

```text
C(d) = floor(min(d(d + kappa)/(2 kappa), d(2d + kappa)/(3 kappa)))
sum_m PT(d,m) (-x)^m = P_d(x) / (x^C(d) product_{i=1}^d (1 - x^i)^2)
```

To extract `PT(d,m)`, divide the polynomial by the product, take the coefficient at power `m + C(d)`, and multiply by `(-1)^m`. The index `m` can be negative. Use arbitrary-precision integers and exact fractions. Some GV values have 113 digits.

## Worldsheet calculation

[Primitive MSW coefficients](worldsheet/primitive.csv) give 1,813 rows across 14 models through grade 36. For X5, X6, X8 and X10, the calculation expands the chosen worldsheet traces directly. Polar data informed the choice of actions and insertions. The other ten models use modular reconstruction with specified polar inputs.

[Curve counts](worldsheet/curves.csv) cover the range of Proposition 3.1 of *Worldsheet constructions and multiplet splitting in MSW theory*, with degree at most 120 and grade at most 36. The strict one-wall inequalities select which pairs occur. Join to the primitive table on `(model, mu, grade)`. The column `n` is the PT Euler characteristic, equal to `1 − genus` here.

The original partitions are available for [the four hypersurfaces and YS](worldsheet/by-model/band.csv), [seven neighboring models](worldsheet/by-model/neighbor_band.csv), [X322](worldsheet/by-model/x322_band.csv) and [X2222](worldsheet/by-model/x2222_band.csv). Their `m` column corresponds to `n` in the combined table. Together they contain exactly the same rows. The [63 X10 examples](worldsheet/high_genus.csv) are a subset at degrees 3–15 with the primitive coefficient `H_j` included.

### Two checks with different reference sets

| Check | X5 | X6 | X8 | X10 | Total | Differences |
|---|---:|---:|---:|---:|---:|---:|
| PT and GV pairs shared with the hypersurface files above | 80 | 102 | 178 | 210 | 570 | 0 |
| GV values shared with the [CYCLOPS reference extract](worldsheet/gv_reference.csv) | 57 | 70 | 86 | 77 | 290 | 0 |

The [comparison table](worldsheet/gv_comparison.csv) shows the second check. For X10 at degree 5 and grade 1, the signed wall pairing gives `PT = (−12) × (−575) = 6,900`. Subtracting the higher-genus term gives `GV = 6,900 − 1,170 = 5,730` at genus 15. The reference value is 5,730.

The worldsheet calculation reads the reference extract after computing the curve counts. The 290 comparisons cover 59 distinct MSW coefficients and reach genus 111. Of the 290 rows, 175 use a nonpolar coefficient at the wall step. All 290 external comparison keys also occur among the 570 shared pairs. In the hypersurface files, 83 of those X8 values are themselves CYCLOPS inputs. The calculations can also share polar data and wall-crossing assumptions. Agreement tests numerical consistency under those assumptions.

## Sources and attribution

The wall calculation uses the conventions of [Quantum geometry, stability and modularity](https://arxiv.org/abs/2301.08066). The worldsheet and higher-genus tables assume the stated geometric and stability hypotheses and the identification of the protected trace with the MSW index.

The [CYCLOPS collaboration, 2026](https://github.com/cyclops-collab/cyclops-public/tree/ca6be4bfc01dac2c7a9b9cce2e2148d45732616a/data/one-parameter) provides the external data under [CC BY 4.0](https://github.com/cyclops-collab/cyclops-public/blob/ca6be4bfc01dac2c7a9b9cce2e2148d45732616a/LICENSE). We selected entries from the `GVTab` arrays of `GVTables_X5.m`, `GVTables_X6.m`, `GVTables_X8.m` and `GVTables_X10.m` at revision `ca6be4bfc01d`, converted them to CSV, and added method or comparison columns. This credit covers the X8 input rows and the reference values in both comparison files.
