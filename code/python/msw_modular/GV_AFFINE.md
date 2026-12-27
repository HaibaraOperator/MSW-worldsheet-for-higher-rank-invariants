# GV recursion with missing genera

The [later expansion](GV_UPPER.md) reaches degree 44 on X5, degree 30 on X6 and degree 20 on X8. This file describes the preceding truncation.

[Combined coverage](COMBINED.md) · [Earlier curve recursion](GV_RECURSION.md) · [Program](gv_affine.py) · [Section equations](SECTION_AXES.md)

This optional calculation removes **18 independent curve inputs** from the previous system, 16 on X5 and two on X6. It supplies exact relations among coefficients that were previously left unrelated. It gives no further numerical polar index by itself. X8 has no remaining curve coordinate in the GV-assisted system.

| Model | Curve degree | Available GV genera from zero | Missing genera retained explicitly | First unknown losses | Solved losses in the file |
|---|---:|---:|---|---|---|
| [X5](../../../data/X5/modular/gv_affine_terms.csv) | 34 | 0–85 | 86 | 46 | 47–132 |
| X5 | 35 | 0–85 | 86–91 | 50–55 | 56–141 |
| [X6](../../../data/X6/modular/gv_affine_terms.csv) | 27 | 0–81 | 82 | 54 | 55–136 |

The missing genera here are the gaps *after* using higher-genus coefficients implied by existing section counts. The optional substitution inherits the hypotheses in those counts. The [X5 sources](../../../data/X5/modular/gv_affine_sources.csv) and [X6 sources](../../../data/X6/modular/gv_affine_sources.csv) count the archive entries used, entries skipped and higher-genus values inferred or left variable. The code skips rows tagged `wall` before parsing the numerical field. No PT or D4 table is used as an external input. The archive labels are the provenance check on imported GV entries.

## The triangular step

Use the [connected kernel](gv_series.py) and the identity $Q\partial_Q Z=Z\,Q\partial_Q\log Z$. With $P_d$ the genus-minus-one ceiling, loss $j$ starts the connected contribution from genus $g=P_d+1-j$. Its leading multiplier is a unit. If the GV coefficient is missing, determine it from a previously established curve coefficient when available. If both are unknown, keep $B_d(j)$ as an independent integer. Each later known genus then fixes a linear combination of the higher-genus contributions.

The smallest degree carrying an unknown is greater than half the largest degree considered in either calculation. Therefore the truncated series has no product of two unknown contributions or higher cover of an unknown. A unit displacement of a missing input gives its exact affine coefficient. The constant term is the intercept of that expression. None of the intercepts is assumed to be the physical value.

On X6 put $b=B_{27}(54)$. The coefficients of $b$ in $B_{27}(55)$ and $B_{27}(56)$ are $-162$ and $13041$ from $(1-t)^{162}$. The corresponding [rank-ten equations](../../../data/X6/modular/combined_gv_extra_terms.csv) now read

| $(d,j)$ | Constant term of $\Omega_{10,d}[j]$ | Multiplier of $b$ |
|---|---:|---:|
| $(3,66)$ | 6423821328623994103142454337536260897930295236920430740356 | −346 |
| $(3,67)$ | 66845842924321668498950121997267187006006943303710262452172 | 126270 |
| $(3,68)$ | −11383384058662508855361697240815264051568775111152240355621652 | −22837128 |

On X5 the first unknown at degree 34 also enters degree 35. In particular $B_{35}(56)$ has multiplier $2875$ on $B_{34}(46)$. This term comes from the disconnected product with degree one. Retaining the complete exponential is necessary even when the unknown terms enter linearly.

## Files and checks

* The `gv_affine_seeds.csv` files list the [seven X5](../../../data/X5/modular/gv_affine_seeds.csv) and [one X6](../../../data/X6/modular/gv_affine_seeds.csv) inputs for these three degrees.
* For a curve factor sum the `gv_affine_terms.csv` rows with the same degree and loss, multiplying each nonblank `factor` by its assigned value. For connected GV data use the same rule with degree and genus in the [X5](../../../data/X5/modular/gv_affine_connected.csv) or [X6](../../../data/X6/modular/gv_affine_connected.csv) connected file. These rows are inferences under the specified hypotheses.
* The program checks the differential recursion by a distinct binomial product at the origin and two assignments with positive and negative inputs. It checks all 5,112 curve coefficients on X5 and 3,836 on X6 in the computational rectangles, the inferred connected coefficients, and all previously supplied curve values within range. It also checks the binomial response at the first unknown degree.
* The [combined reader](read_combined.py) uses the smaller basis directly. The last command below recovers the preceding equations. Neither the geometric branch nor the rank-three parameter counts change in this step.

```sh
python -B gv_affine.py
python -B combined.py --gv --verify
python -B combined.py --gv --verify --without-gv-affine --dest earlier
```
