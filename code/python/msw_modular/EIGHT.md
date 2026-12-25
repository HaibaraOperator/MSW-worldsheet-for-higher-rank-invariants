# Rank eight on X6 and X8

[Guide](README.md) · [Previous rank](SEVEN.md) · [General prescription](UPPER.md) · [Reader](read_moments.py)

The series here give integer indices as quadratic polynomials in independent polar inputs. They use the same assumptions and variables as [rank seven](SEVEN.md), without GV/PT indices or wall crossing. Setting the independent variables to zero defines the reference assignment. Its constants are conditional and need not be physical values.

| Model | Polar positions | Nonnegative orders per sector | All rows | Dependent polar positions | Raw moments |
|---|---:|---:|---:|---:|---|
| X6 | 1,014 | 3 | [1,053](../../../data/X6/modular/X6_r8_first3.csv) | 0 | [10](../../../data/X6/modular/r8_raw_moments.csv) |
| X8 | 519 | 2 | [537](../../../data/X8/modular/X8_r8_first2.csv) | 3 | [10](../../../data/X8/modular/r8_raw_moments.csv) |

For each `(d,j)`, use the constant and linear columns of the series file and the corresponding terms of `r8_products.csv`. Repeated inputs mean $\binom{x}{2}$. The rational index adds the displayed multicover constant and the linear correction in `r8_covers.csv`. See [the evaluation conventions](SIX.md). The `r8_anomaly.csv` file records the reference assignment at dependent poles and at the displayed nonnegative orders.

The raw moments encode the finite part of the period computation needed for these orders. For a chosen assignment the reader recovers the polynomial in $J$, checks the moments, checks the obstructions and expands the polynomial back to the tabulated orders. Use the full [period prescription](PERIODS.md) beyond the listed range.

```sh
python read_moments.py 3 8 --sample
python read_moments.py 2 8 --sample
python verify_steps.py --k 2 3 --r 8
python verify_extensions.py --k 2 3 --stop 8
```

Omit `--sample` for the reference assignment. Use `--set u_0_4=2` on X8 to supply an individual input, with unspecified inputs zero. Add `--output result.csv` to save the recovered polynomial in a new file.

These checks use exact arithmetic on the exported coefficients. Identification of integers from numerical period integrals is conditional. Independent resolutions of the integration agree, without a rigorous bound on the full truncation error. The readers validate the release without repeating the numerical integrations. The X5 data at this rank are still given by [the general prescription](UPPER.md).
