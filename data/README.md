# Higher-rank MSW data

These tables give polar coefficients for smooth generic Calabi–Yau hypersurfaces. Rank `r` is the D4 multiplicity. Each row represents one member of a charge-conjugate pair.

| Target | Ranks | Series | Computed rows | Initial zeros | Nonzero | Open polar slots | Coverage |
|---|---:|---:|---:|---:|---:|---:|---|
| [X5 · quintic](X5/X5.csv) | 1–6 | 57 | 518 | 442 | 76 | 1,260 | [CSV](X5/X5_coverage.csv) |
| [X6 · sextic](X6/X6.csv) | 1–6 | 36 | 218 | 163 | 55 | 529 | [CSV](X6/X6_coverage.csv) |
| [X8 · octic](X8/X8.csv) | 1–6 | 27 | 130 | 79 | 51 | 305 | [CSV](X8/X8_coverage.csv) |
| [X10 · decantic](X10/X10.csv) | 1–50 | 675 | 91,345 | 66,973 | 24,372 | 1,360,021 | [CSV](X10/X10_coverage.csv) · [Ranks 11–50](X10/X10-coverage.md) |

For curve counts, see [GV and PT data and the MSW worldsheet comparison](GV%26PT/README.md). That calculation uses wall crossing to convert a primitive MSW index to a framed stable-pair index. The D4 tables above were evaluated separately.

## Reading the indices

The row key is `(X, r, d, j)`. The representative degree satisfies $0\le d\le\lfloor \kappa r/2\rfloor$, and $\mu=-d\bmod(\kappa r)$. For X5, X6, X8 and X10, $\kappa$ is 5, 3, 2 and 1 respectively.

* `j` is the absolute grade. Each series starts at zero and ends at `last_j`. **Missing grades are uncomputed.** A row with `cell=Z` records a calculated vanishing.
* `Omega` is the integral index. The rational index satisfies `bar_Omega = Omega + multicover`. The Fourier exponent is `q_power = -qhat0`.
* Each coverage CSV lists one row per rank and degree. `first_E` is the support threshold, which can exceed the last polar energy. For example, X5 at rank 1 and degree 2 has two calculated zeros. A blank `first_uncomputed_j` means the polar range is complete.
* Read numerical fields as strings before converting them to arbitrary-precision integers or exact fractions. X10 contains integers with up to 110 digits.

## Assumptions

For X5, X6, X8 and the first ten X10 ranks, `D` identifies direct geometric calculations, `S` a rational matrix-stack calculation, `L` local chart or branch arguments, `A` additional incidence assumptions and `T` conditional neutral entries.

The first 222 data rows of X10 preserve ranks 1–10. In the **X10 extension at ranks 11–50**, the 24,261 nonzero entries have three levels of support.

| Rows | Selection | Interpretation |
|---:|---|---|
| 2,300 | `D` | Direct formula |
| 5,050 | `A`, `Q`, `L`, `E`, `T`, and `R` at $i=2$ | Additional deformation arguments requiring review |
| 16,911 | Remaining nonzero entries | Conditional on intersection weights. Among these, 4,546 entries with `S` or `T7` through `T50` also use a rank-two boundary assumption. |

Here $i=j-\lfloor (r-1)d(r-d)/(2r)\rfloor$. The [coverage report](X10/X10-coverage.md) gives the computed and open intervals for each of the 640 extended series. Arithmetic checks do not establish the conditional assumptions.
