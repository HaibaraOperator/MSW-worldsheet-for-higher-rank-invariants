# Rank-ten polar equations

[Reader](read_ten.py) · [Combined assignments](read_combined.py) · [Rank nine](EIGHT.md) · [All-order expression with periods](UPPER.md) · [Geometric and optional GV inputs](COMBINED.md)

A *pivot* is a polar index that modularity determines from other coefficients and the anomaly periods. These files evaluate the periods needed at the pivots as polynomials in independent integer inputs, subject to the numerical and geometric assumptions below. They use no GV data or wall crossing. The optional combined reader can subsequently impose the GV curve values. Neither step determines a unique physical series.

| Model | Degree and grade $(d,j)$ | Power of $q$ | Add to $\Omega$ for $\bar\Omega$ | One unfixed input | Change per unit |
|---|---|---|---|---|---:|
| X5 | [$(1,229)$](../../../data/X5/modular/r10_pivot_family_d01.csv) | $-47/300$ | 0 | `u_10_0_228` | −1 |
| X5 | [$(2,229)$](../../../data/X5/modular/r10_pivot_family_d02.csv) | $-19/150$ | 0 | `u_10_0_218` | −1 |
| X5 | [$(3,229)$](../../../data/X5/modular/r10_pivot_family_d03.csv) | $-23/300$ | 0 | `u_10_0_229` | 1 |
| X5 | [$(4,229)$](../../../data/X5/modular/r10_pivot_family_d04.csv) | $-1/150$ | 0 | `u_10_0_229` | 1 |
| X5 | [$(10,229)$](../../../data/X5/modular/r10_pivot_family_d10.csv) | $-1/6$ | 0 | `u_10_0_228` | −1 |
| X6 | $(4,142)$ | $-7/30$ | 0 | `u_10_14_142` | 1 |
| X6 | $(5,142)$ | $-1/12$ | $\Omega_{5,5}[24]/4$ | `u_10_1_142` | −1 |
| X6 | $(9,142)$ | $-3/20$ | 0 | `u_10_13_141` | 1 |
| X6 | $(12,142)$ | $-1/10$ | 0 | `u_10_8_142` | 1 |
| X8 | $(5,101)$ | $-1/24$ | 0 | `u_10_5_100` | 1 |
| X8 | $(8,101)$ | $-1/15$ | $\Omega_{5,1}[19]/4$ | `u_10_2_100` | −2 |
| X8 | $(10,101)$ | $-1/6$ | 0 | `u_10_2_101` | −2 |

The five X5 responses hold in the [geometric](../../../data/X5/modular/combined_witness.csv) and [GV-assisted](../../../data/X5/modular/combined_gv_witness.csv) bases. The X6 witnesses are available in the [geometric](../../../data/X6/modular/combined_witness.csv) and [GV-assisted](../../../data/X6/modular/combined_gv_witness.csv) bases. The X8 inputs remain free in both [geometric](../../../data/X8/modular/combined_witness.csv) and [GV-assisted](../../../data/X8/modular/combined_gv_witness.csv) reductions on X8. For example, increasing the independent grade 100 in degree five by one adds one to grade 101, while holding all other independent coordinates fixed. This exhibits the obstruction to recovering all polar indices from these conditions.

## Using the data

| Model | Family | Constant terms | Linear | Quadratic | Cubic | Independent response checks |
|---|---|---:|---:|---:|---:|---:|
| X5 | [1,654,582 terms in five files](../../../data/X5/modular/r10_pivot_index.csv) | 5 | 58,484 | 1,121,569 | 474,524 | 227,859 |
| X6 | [207,831 terms](../../../data/X6/modular/r10_pivot_family.csv) | 4 | 16,943 | 162,244 | 28,640 | 34,331 |
| X8 | [59,515 terms](../../../data/X8/modular/r10_pivot_family.csv) | 3 | 6,908 | 45,212 | 7,392 | 11,239 |

The response column counts the separate rank-seven through rank-nine checks. The reader additionally verifies the same-rank responses, 23,529 for X5, 6,143 for X6 and 2,573 for X8.

The variables refer to the original `polar.csv` for each model. For each row of the family count the multiplicity $m_a$ of each nonblank name $a$ in `first,second,third`. Multiply the displayed coefficient by $\prod_a\binom{x_a}{m_a}$ and sum over $(d,j)$. This also works for negative integers. All contributions have weighted degree at most ten with weight equal to the rank of the variable. The smallest weight is three, so the degree is at most three. The rational correction comes from the [rank-five affine expansion](FIVE.md).

Use Python in `code/python/msw_modular`. The first two commands vary a single original index, setting the other free coordinates to zero. The next two use deliberately nonphysical test values in the respective reduced bases. For one's own calculation the last command expects a CSV with `coordinate,value` for every independent coordinate through rank ten. See [how to construct the basis](COMBINED.md#using-the-files).

```sh
python -B read_ten.py X6 --rational --set u_10_14_142=1
python -B read_ten.py X8 --rational --set u_10_5_100=-3
python -B read_combined.py X8 10 --sample
python -B read_combined.py X8 10 --gv --sample
python -B read_combined.py X8 10 --gv --values chosen.csv --output evaluated.csv
```

For X5 the combined reader now evaluates all 15,811 polar positions through rank ten, given 8,700 independent inputs from the geometric reduction or 7,288 with GV. At rank ten, 1,381 of 5,961 positions are numerical before GV, and 2,800 with GV. This rank adds 3,493 or 3,041 independent inputs. Each of the five equations still depends on at least one free variable. The [fixed corrections](FIXED_DELTA.md) apply only when imposing the combined inputs.

```sh
python -B read_ten.py X5 --rational --set u_10_0_228=1
python -B read_combined.py X5 10 --gv --sample --extended
python -B ten_check.py X5 X6 X8
```

The [variation test](ten_check.py) perturbs several free rank-ten coordinates at once and recomputes every polar index under each branch. The new integers must differ by exactly the predicted same-rank responses, and the lower indices and divisor corrections must stay unchanged.

For X6 the combined reader evaluates all 6,149 polar positions for any complete assignment. The geometric and GV-assisted bases use 3,416 and 2,891 independent coordinates. Rank ten alone adds 1,342 or 1,166 inputs. Of its 2,283 positions, 546 or 1,113 are numerical. The [cubic boundary](CUBIC_CAP.md) supplies the degree-27 input for the last three curve equations.

For X8 the combined reader evaluates all 3,182 polar positions for any complete assignment. The two bases contain 1,839 and 1,617 independent coordinates, respectively. With lower ranks held fixed, rank ten alone needs 679 or 597 additional inputs. Of its 1,121 positions, 307 or 521 are numerical before any assignment.

## Calculation and accuracy

Use [the moment prescription](PERIODS.md) and the [response operators](TRIPLE.md). Starting with each rank-ten pivot, apply the transposed polar solve at ranks ten down to seven. Separate the independent rational polar variables, subtract the multicover at each target, and propagate the remaining weights back by the one-, two- and three-step kernels. The three-step term has a varying part from the rank-three series. Keep its Jacobi product with rank seven both in the polar projection and in the period integral. The longer convolution at fixed poles also contributes to the constant term.

At each integration point set the holomorphic endpoint variables of ranks seven through ten to zero after the projection. Solve the triangular anomaly system for the increase from this endpoint. Collect the individual variations through rank six, including the quadratic variation in rank six, and contract products only within the weight bound. Convert ordinary powers to the binomial basis before testing integrality. All terms containing an input of rank seven, eight or nine agree with the separately computed exact response tables. The reader checks this equality, the rank-ten witnesses, the covers and the reference constants.

### X5

The [rank-three through rank-five check](../../../data/X5/modular/r10_derivative_check.csv) uses 264 and 310 angular nodes, vertical orders 141 and 167, and 1,272 and 1,430 bits in the main contraction. The corresponding kernel cutoffs are 169 and 194. The two calculations test 2,150 linear, 463,325 quadratic and 474,525 cubic entries including zero coefficients. Both select the same nearest integers on all 940,000 entries. Two quadratic and one cubic coefficient vanish.

The initial fine run had maximum distance $1.32\cdot10^{-18}$ or less, dominated by the Fourier tail allowance on the input of rank four. For all 122 independent rank-four directions, recompute the homogeneous response from [the polynomial columns](../../../data/X5/modular/modular_form_r4.csv) at 1,800 bits with 320 terms. The [rank-four bound](FOUR.md) on the normalized column gives
$$
10^{92}(4e^{-\pi\sqrt3})^{318}/(1-4e^{-\pi\sqrt3})<10^{-300}.
$$
Use the latter absolute error in both components. Every new column overlaps the previous enclosure at every angular node. After summing, the largest radius of the 610 affected linear responses is below $1.59\cdot10^{-40}$ on both grids. This refinement leaves the two integer tables byte-identical to their respective earlier versions. For all three degrees together the maximum distances are now below $1.64\cdot10^{-13}$ and $2.02\cdot10^{-27}$.

The [rank-six checks](../../../data/X5/modular/r10_rank6_check.csv) cover 2,895 individual responses and 460,305 pairings with variables of ranks three and four, of which eight vanish. The two linear calculations agree within $3.09\cdot10^{-28}$ of the selected integers. The mixed terms have maximum distances below $1.18\cdot10^{-12}$ and $2.24\cdot10^{-23}$. The [800 fixed-pole corrections](../../../data/X5/modular/r10_fixed_delta.csv) include the propagated shift in degree 13 at rank six. Their two calculations have maximum distances below $7.89\cdot10^{-16}$ and $3.08\cdot10^{-32}$.

Two [separate reference runs](../../../data/X5/modular/r10_origin_check.csv) agree on all 57 nearest integers. They give the five constants within $5.94\cdot10^{-38}$ and $8.86\cdot10^{-48}$. They also check the first two nonnegative powers in all 26 sectors for that assignment only. Over all 57 entries the respective maxima are below $1.62\cdot10^{-33}$ and $3.35\cdot10^{-43}$.

### X6 and X8

* On X6 the [two derivative grids](../../../data/X6/modular/r10_derivative_check.csv) use 218 and 262 angular nodes, vertical orders 111 and 135, and 1,072 and 1,210 bits. Each pivot uses 41,841 lower monomials including the constant. The high-weight terms are independently rational. The nearest integers agree for all nonconstant terms. The largest distances are below $6.0\cdot10^{-30}$ and $3.0\cdot10^{-53}$.
* Two series tails matter here. Increasing the convolution length of the rank-ten operator on rank seven from 200 to 270 and extending the direct kernel through 228 with a four-factor cutoff of 122 removed a shared discrepancy of $0.00884$ in the rank-six responses. Increasing the depth of the rank-six operator on rank three from 82 to 104 removed a shared discrepancy of $8.52\cdot10^{-19}$ in the lower responses. The two corrections used 144 and 179 angular nodes. The latter contraction took vertical orders 45 and 57. Agreement of grids alone would miss the common truncation errors.
* The [X6 reference calculations](../../../data/X6/modular/r10_origin_check.csv) fix the four constants to the same integers within $2.2\cdot10^{-37}$ and $5.9\cdot10^{-49}$. With two further checks in every sector, the largest distances across all 36 values are below $1.4\cdot10^{-32}$ and $2.1\cdot10^{-44}$. Use those constants in place of the derivative-grid estimates.
* On X8 the [two derivative grids](../../../data/X8/modular/r10_derivative_check.csv) use 196 and 244 angular nodes, 104 and 136 vertical orders and 963 and 1,108 bits of arithmetic. Each used 15,235 lower monomials per pivot including the constant. The two nonconstant integer identifications agree in every entry. The maximum discrepancy from the selected integer is below $6.1\cdot10^{-27}$ in both runs. The grids share lower-series data. In particular the diagnostic for degree zero is about $0.003734$ in both runs.
* Use [separate reference calculations](../../../data/X8/modular/r10_origin_check.csv) for the constants. Both reproduce the same three integer pivots, within $2.2\cdot10^{-34}$ and $2.9\cdot10^{-64}$ respectively. The other 22 checks are the first two nonnegative orders per sector at the same reference assignment. For all 25 rows the largest distances are below $2.7\cdot10^{-29}$ and $4.7\cdot10^{-58}$.

The grid comparisons measure empirical convergence under integrality in the binomial basis. The real balls track arithmetic error in a finite calculation. They do not bound all omitted tails or prove the integrality or geometric hypotheses. The reference assignment is a diagnostic only. The reader performs exact evaluations of the exported integers and fractions without repeating the numerical integrations.
