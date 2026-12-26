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

## Rank nine on X8

All three modularly dependent negative powers are now expressed directly in the original integer inputs. Their coordinates are $(d,j)=(0,77),(2,77),(5,77)$, with powers $-1/4,-5/36,-1/18$, respectively. Each has zero multicover correction. The other polar positions are listed as fixed or independent in [polar.csv](../../../data/X8/modular/polar.csv).

For each row of [the cubic family](../../../data/X8/modular/r9_pivot_family.csv), group the nonempty entries of `first,second,third` by variable. If a variable occurs $m$ times, multiply the row coefficient by $\binom{x}{m}$, also for negative $x$. Sum by position. The three constants, 3,971 linear terms, 16,730 quadratic terms and 858 cubic terms are in this binomial basis.

Run `python read_nine.py --set u_0_4=-2` or `python read_nine.py --sample`. The [reader](read_nine.py) checks all 6,620 terms involving rank-six through rank-eight inputs against the existing [response tables](TRIPLE.md). It also checks all 345 low-rank linear entries against the [integration diagnostics](../../../data/X8/modular/r9_derivative_check.csv). Here `partial` is the rational contribution before the residual integral, and `linear` is the resulting integer in the binomial basis. The two distances measure the deviations of the combined values from that integer. The maximum was below $5.0\times10^{-33}$ in the first run and $1.1\times10^{-39}$ in the second. The numerical qualification above also applies here.

This removes the unevaluated period variables from the **polar** table at rank nine on X8. Independent polar inputs still have to be determined to obtain a unique physical series.

## Rank nine on X6

The [X6 pivot family](../../../data/X6/modular/r9_pivot_family.csv) uses the same binomial convention. It supplies all three dependent integer indices at $(d,j)=(3,106),(10,106),(13,106)$. The family has three constants, 8,013 linear terms, 42,371 quadratic terms and 2,040 cubic terms. Its variables use the original `polar.csv` basis through rank nine.

The reader cross-checks all 15,302 terms involving inputs of ranks six through eight against the exact response tables. For the remaining 555 low-rank linear terms the [two evaluations](../../../data/X6/modular/r9_derivative_check.csv) give the same integers. The largest distances to these integers were below $2.3\times10^{-27}$ and $4.7\times10^{-28}$. These are empirical convergence diagnostics. The calculation assumes the period expansion and the integrality of the coefficients in the binomial basis.

```sh
python read_nine.py X6 --rational
python read_nine.py X6 --set u_0_5=-1 --rational
python read_nine.py X8 --sample
```

The option `--rational` reports both indices. For the first X6 pivot add $\Omega_{3,1}[8]/9$ to the integer index. The reader computes this from the complete affine [rank-three row](../../../data/X6/modular/X6_r3_j100.csv). The correction at zero inputs is $-73\,293\,071\,674\,608$ and changes with the inputs. The other two X6 pivots and all three X8 pivots have zero correction.

The [X6](../../../data/X6/modular/r9_origin_check.csv) and [X8](../../../data/X8/modular/r9_origin_check.csv) check files compare two evaluations at **all original free inputs set to zero**. Each contains the dependent polar rows and the first two nonnegative orders of each sector. The integer and rational values agree between the two calculations. The polar rows also match the constant terms of the exported polynomials. This arbitrary assignment is only for testing. It does not determine the physical values, and can violate later geometric conditions.
