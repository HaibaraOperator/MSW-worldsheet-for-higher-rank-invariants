# Rank eight on X5, X6 and X8

[Guide](README.md) · [Previous rank](SEVEN.md) · [General prescription](UPPER.md) · [Reader](read_moments.py)

The series here give integer indices as quadratic polynomials in independent polar inputs. They use the same assumptions and variables as [rank seven](SEVEN.md), without GV/PT indices or wall crossing. Setting the independent variables to zero defines the reference assignment. Its constants are conditional and need not be physical values.

| Model | Polar positions | Nonnegative orders per sector | All rows | Dependent polar positions | Raw moments |
|---|---:|---:|---:|---:|---|
| X5 | 2,595 | 5 | [2,700](../../../data/X5/modular/X5_r8_first5.csv) | 6 | [44 functionals](../../../data/X5/modular/r8_raw_dual.csv) |
| X6 | 1,014 | 3 | [1,053](../../../data/X6/modular/X6_r8_first3.csv) | 0 | [10](../../../data/X6/modular/r8_raw_moments.csv) |
| X8 | 519 | 2 | [537](../../../data/X8/modular/X8_r8_first2.csv) | 3 | [10](../../../data/X8/modular/r8_raw_moments.csv) |

For each `(d,j)`, use the constant and linear columns of the series file and the corresponding product terms. X6 and X8 use `r8_products.csv`. For X5 combine the files for degrees [0–3](../../../data/X5/modular/r8_products_d00-03.csv), [4–7](../../../data/X5/modular/r8_products_d04-07.csv), [8–11](../../../data/X5/modular/r8_products_d08-11.csv), [12–15](../../../data/X5/modular/r8_products_d12-15.csv) and [16–20](../../../data/X5/modular/r8_products_d16-20.csv). Repeated inputs mean $\binom{x}{2}$. The rational index adds the displayed multicover constant and the linear correction in `r8_covers.csv`. See [the evaluation conventions](SIX.md). The `r8_anomaly.csv` file records the reference assignment at dependent poles and at the displayed nonnegative orders.

The raw moments encode the finite part of the period computation needed for these orders. For a chosen assignment the reader recovers the polynomial in $J$, checks the moments, checks the obstructions and expands the polynomial back to the tabulated orders. Use the full [period prescription](PERIODS.md) beyond the listed range.

```sh
python read_moments.py 5 8 --sample
python read_moments.py 3 8 --sample
python read_moments.py 2 8 --sample
python verify_steps.py --k 2 3 5 --r 8
python verify_extensions.py --k 2 3 5 --stop 8
```

Omit `--sample` for the reference assignment. Use `--set u_0_4=2` on X8 to supply an individual input, with unspecified inputs zero. Add `--output result.csv` to save the recovered polynomial in a new file.

These checks use exact arithmetic on the exported coefficients. Identification of integers from numerical period integrals is conditional. Independent resolutions of the integration agree, without a rigorous bound on the full truncation error. The readers validate the release without repeating the numerical integrations.

### Numerical checks on X5

The 2,595 negative powers comprise 2,589 independent polar positions before geometric constraints and six dependent positions. The 105 further entries are five orders in each of 21 folded sectors. Their 111 polynomials, including the six poles, have 2,524,908 nonzero quadratic terms. Two choices of auxiliary lattice give identical quadratic terms and the same linear responses to inputs of ranks five through seven. At the six dependent poles [the independent response check](verify_steps.py) tests 6,420, 3,474 and 61,788 terms at rank differences one, two and three respectively.

The [17,649 remaining linear coefficients](../../../data/X5/modular/r8_linear_check.csv) were reconstructed by adding the integrated response to the rational quantity in `partial`. Both grids select the same integers. The coarse grid (235 arc nodes, 89 vertical nodes per panel) had a largest distance of 0.016131, above the original $10^{-9}$ target. The finer grid (306 and 127 nodes) gave a largest distance below $1.66\times10^{-44}$. For the [reference constants](../../../data/X5/modular/r8_anomaly.csv), both estimates including finite arithmetic radii are within $7\times10^{-29}$, or $1.24\times10^{-44}$ at the poles. The midpoint deviations alone are below $5.2\times10^{-47}$. The reported distances do not bound the remaining quadrature error.

For X5 the reader evaluates the 44 linear functionals on the rational coefficients. The [combined reader](read_combined.py) also applies the fixed-pole changes and can restrict the independent inputs using the optional GV branch. For example, run `python read_combined.py X5 8 --sample --extended` with or without `--gv`.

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

## Rank nine on X5

The [six X5 pivot polynomials](../../../data/X5/modular/r9_pivot_family.csv) all have grade 170. Their folded degrees are $1,3,12,18,19,20$. All six have zero divisor correction. Use the binomial convention in the [X8 section](#rank-nine-on-x8) and the original free labels in [the polar basis](../../../data/X5/modular/polar.csv). The file contains 560,088 terms, including six constants, 41,870 linear terms, 463,379 quadratic terms and 54,833 cubic terms.

The [reader](read_nine.py) checks the 149,817 terms involving at least one variable of rank six through eight against the response files. For the [2,580 linear terms in ranks three through five](../../../data/X5/modular/r9_derivative_check.csv) the two period calculations selected identical integers. Both evaluations include the longer rank-six subtraction acting on rank-three variations. For that contribution the two angular grids had 166 and 225 nodes. The direct rank-three times rank-six integral was also recomputed at higher order. The largest distances to the selected integers were below $2.5\times10^{-12}$ and $1.1\times10^{-36}$.

The [reference checks](../../../data/X5/modular/r9_origin_check.csv) cover the six constants and two further grades per sector, 52 values in total. The worst discrepancies were below $1.9\times10^{-21}$ and $1.9\times10^{-42}$. The checks measure numerical agreement under the period and integrality assumptions. They do not provide rigorous truncation bounds. No extra physical input is fixed by the sample assignments.

Use the [combined reader](read_combined.py) to impose the updated geometry, including the [fixed-pole changes](FIXED_DELTA.md). It evaluates all 9,850 polar positions through rank nine given the remaining integer inputs. With ranks one to eight specified, rank nine still needs 2,309 independent coordinates from geometry alone or 2,072 after the optional GV substitution.

```sh
python -B read_nine.py X5 --sample --rational
python -B read_combined.py X5 9 --sample
python -B read_combined.py X5 9 --gv --sample
```
