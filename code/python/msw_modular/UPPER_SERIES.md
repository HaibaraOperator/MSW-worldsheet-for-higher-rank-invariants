# More nonnegative orders at ranks seven to nine

[Combined coordinates](COMBINED.md) · [Normalized modular forms](CUSP.md) · [Earlier orders at ranks four through six](LONGER.md) · [Evaluator](read_combined.py)

The extension adds 345 coefficient polynomials. An order here means one exponent in each folded sector, starting at its first nonnegative exponent. For $q^{\alpha_d+j}$ the first such index is $j=\lceil-\alpha_d\rceil$. In particular, two orders on X8 at rank nine give 20 coefficients. These are functions of the same unknown polar inputs. Extending them leaves the number of independent equations on the physical inputs unchanged.

| Model and rank | Orders before → after | New rows | Nonlinear terms | Checks |
|---|---:|---:|---|---|
| X5, 7 | 9 → 12 | [54](../../../data/X5/modular/X5_r7_longer.csv) | [281,718](../../../data/X5/modular/X5_r7_longer_products.csv) | [Grid](../../../data/X5/modular/X5_r7_longer_check.csv) and [54 origin corrections](../../../data/X5/modular/X5_r7_longer_delta.csv) |
| X6, 7 | 7 → 19 | [132](../../../data/X6/modular/X6_r7_longer.csv) | [122,760](../../../data/X6/modular/X6_r7_longer_products.csv) | [Grid](../../../data/X6/modular/X6_r7_longer_check.csv) |
| X8, 7 | 6 → 20 | [112](../../../data/X8/modular/X8_r7_longer.csv) | [48,048](../../../data/X8/modular/X8_r7_longer_products.csv) | [Grid](../../../data/X8/modular/X8_r7_longer_check.csv) |
| X8, 8 | 2 → 5 | [27](../../../data/X8/modular/X8_r8_longer.csv) | [47,817](../../../data/X8/modular/X8_r8_longer_products.csv) | [Origin](../../../data/X8/modular/X8_r8_longer_check.csv), [derivatives](../../../data/X8/modular/X8_r8_longer_derivatives.csv), [319 multicover terms](../../../data/X8/modular/X8_r8_longer_covers.csv) |
| X8, 9 | 0 → 2 | [20](../../../data/X8/modular/X8_r9_longer.csv) | 111,539 quadratic and 5,720 cubic | [Origin](../../../data/X8/modular/r9_origin_check.csv) and [derivatives](../../../data/X8/modular/X8_r9_longer_derivatives.csv) |

## Evaluating the tables

Use `read_combined.py` to substitute either the geometric coordinates or the optional GV coordinates. It handles the change of origin on X5 and the proper-divisor contributions. In particular, direct evaluation of just the wide linear CSV leaves out the product terms. Rank nine uses a sparse binomial basis including 28,900 linear terms. A parameter occurring twice in a monomial contributes $\binom{x}{2}$, and one occurring three times contributes $\binom{x}{3}$. The recorded indices are primitive. Add the multicover only when forming the rational series. The example assignments below are synthetic.

```sh
python -B read_combined.py X8 10 --sample --longer --output trial.csv
python -B read_combined.py X5 10 --gv --sample --longer --output trial_gv.csv
python -B read_cusp.py X8 9 --sample --check
```

## Reconstruction and precision

[Rank seven](longer_seven.py) uses the two saved operator choices, including the $(3,3,1)$ term, and the lower-rank responses. The rational polynomial calculation agrees in both choices. The overlap includes the last old row in each sector. The two saved circle sums give compatible primitive constants after subtracting proper covers. The following entries are upper bounds on the observed distances to the selected integers, rounded up.

| Quantity | First grid | Second grid |
|---|---:|---:|
| X5, rank 7 constants | 5.24e−37 | 5.01e−73 |
| X6, rank 7 constants | 2.92e−16 | 1.46e−61 |
| X8, rank 7 constants | 5.61e−15 | 8.13e−60 |
| X8, rank 8 origins | 7.98e−60 | 1.39e−93 |
| X8, rank 8 linear terms | 2.16e−34 | 4.30e−65 |
| X8, rank 9 origins | 7.47e−44 | 5.18e−81 |
| X8, rank 9 linear terms | 1.94e−28 | 6.36e−35 |

[The octic calculation](longer_octic.py) projects onto the old pivots and all requested orders. The nonlinear terms and the higher-rank linear terms agree exactly between the two operator choices. For a lower-rank linear term, add the stored grid correction to the indicated rational partial result before rounding. The checks include 2,112 such terms at rank eight and 2,645 at rank nine. Tests recover all 21 previous rows at rank eight and the three previous pivot polynomials at rank nine.

The archived `r7_longer_*` files contain kernels, traces and grid samples. The octic `r8_longer_*` and `r9_longer_*` files also contain the required arc and slope inputs. Rank nine stores the finite nonlinear contributions for each operator choice. The commands below rebuild the 17 output files from these inputs. The two-grid tests measure numerical agreement. They provide no rigorous bound on the complete quadrature and truncation error. Integer recovery and the hypotheses of the original [period calculation](PERIODS.md) remain conditional. Neither branch uses a wall-crossing formula.

```sh
python -B longer_seven.py 5 --dest check
python -B longer_seven.py 3 --dest check
python -B longer_seven.py 2 --dest check
python -B longer_octic.py 8 9 --dest check
```
