# Longer coefficient tables and combined formulas at ranks four to six

[Polar data through rank ten](COMBINED.md) · [Additional orders](CONTINUE.md) · [Bounds](circle_more_bounds.py) · [Reader](read_combined.py) · [Consistency checks](longer_verify.py)

The extension gives **2,225 more nonpolar coefficient formulas** in the same integer coordinates as the earlier expansion. Together the original, extended and longer intervals contain 7,066 folded rows at these three ranks. The coefficients at ranks four and five are affine functions of the original unknown indices. Rank six also contains quadratic terms and variable covers. The new formulas at all orders specify how to apply the current geometric or GV-assisted coordinates. None of these three ranks has a unique numerical series. Only the prescribed curve substitutions in the optional branch use GV. The continuation itself uses neither GV data nor wall crossing.

## Data and coverage

The order count starts at the first nonnegative exponent of each folded charge. It includes any zero coefficient. An interval such as 60–61 means that some sectors have 60 nonnegative orders and others have 61. Follow the range links for the exact powers, the first omitted exponent and the bound in each sector. The row count includes the polar part. The last column is the maximum upper bound in the integer recovery test below.

| Model | Rank | Previous orders | New total orders | Additional rows | All rows | Bound |
|---|---:|---:|---:|---:|---:|---:|
| X5 | 4 | 45 | [60–61](../../../data/X5/modular/X5_r4_longer_ranges.csv) | [167](../../../data/X5/modular/X5_r4_longer.csv) | 903 | [0.465643](../../../data/X5/modular/X5_r4_longer_bounds.csv) |
| X5 | 5 | 25 | [50–51](../../../data/X5/modular/X5_r5_longer_ranges.csv) | [331](../../../data/X5/modular/X5_r5_longer.csv) | 1,131 | [0.499600](../../../data/X5/modular/X5_r5_longer_bounds.csv) |
| X5 | 6 | 15 | [45](../../../data/X5/modular/X5_r6_longer_ranges.csv) | 480 · [0–7](../../../data/X5/modular/X5_r6_longer_d00-07.csv) · [8–15](../../../data/X5/modular/X5_r6_longer_d08-15.csv) | 1,643 | [0.362497](../../../data/X5/modular/X5_r6_longer_bounds.csv) |
| X6 | 4 | 45 | [62–63](../../../data/X6/modular/X6_r4_longer_ranges.csv) | [124](../../../data/X6/modular/X6_r4_longer.csv) | 544 | [0.404061](../../../data/X6/modular/X6_r4_longer_bounds.csv) |
| X6 | 5 | 25 | [57–58](../../../data/X6/modular/X6_r5_longer_ranges.csv) | [258](../../../data/X6/modular/X6_r5_longer.csv) | 655 | [0.461996](../../../data/X6/modular/X6_r5_longer_bounds.csv) |
| X6 | 6 | 11 | [46–47](../../../data/X6/modular/X6_r6_longer_ranges.csv) | [358](../../../data/X6/modular/X6_r6_longer.csv) | 846 | [0.312030](../../../data/X6/modular/X6_r6_longer_bounds.csv) |
| X8 | 4 | 45 | [61–62](../../../data/X8/modular/X8_r4_longer_ranges.csv) | [84](../../../data/X8/modular/X8_r4_longer.csv) | 374 | [0.178001](../../../data/X8/modular/X8_r4_longer_bounds.csv) |
| X8 | 5 | 25 | [56–57](../../../data/X8/modular/X8_r5_longer_ranges.csv) | [191](../../../data/X8/modular/X8_r5_longer.csv) | 458 | [0.436096](../../../data/X8/modular/X8_r5_longer_bounds.csv) |
| X8 | 6 | 11 | [44–45](../../../data/X8/modular/X8_r6_longer_ranges.csv) | [232](../../../data/X8/modular/X8_r6_longer.csv) | 512 | [0.479527](../../../data/X8/modular/X8_r6_longer_bounds.csv) |

Use the earlier `first` files, then `extended`, then `longer`. Within a model the key is $(r,d,j)$. Use `q_power` for the actual fractional exponent. A row's constant evaluates the original free inputs at zero. Assigning these values is a formal operation. A physical solution requires the missing boundary data. Read the [quadratic convention](SIX.md#reading-and-evaluating) before using the rank-six files. The reader includes the rank-six X5 response to the [fixed-pole correction](FIXED_DELTA.md) when using combined coordinates.

| Rank six | Additional products by folded degree | Additional covers | Fixed change | Operators through the requested orders |
|---|---|---|---|---|
| X5 | [0–3](../../../data/X5/modular/X5_r6_longer_products_d00-03.csv) · [4–7](../../../data/X5/modular/X5_r6_longer_products_d04-07.csv) · [8–11](../../../data/X5/modular/X5_r6_longer_products_d08-11.csv) · [12–15](../../../data/X5/modular/X5_r6_longer_products_d12-15.csv) | [CSV](../../../data/X5/modular/X5_r6_longer_covers.csv) | [CSV](../../../data/X5/modular/X5_r6_longer_delta.csv) | [CSV](../../../data/X5/modular/r6_longer_operators.csv) |
| X6 | [0–3](../../../data/X6/modular/X6_r6_longer_products_d00-03.csv) · [4–7](../../../data/X6/modular/X6_r6_longer_products_d04-07.csv) · [8–9](../../../data/X6/modular/X6_r6_longer_products_d08-09.csv) | [CSV](../../../data/X6/modular/X6_r6_longer_covers.csv) | None | [CSV](../../../data/X6/modular/r6_longer_operators.csv) |
| X8 | [0–3](../../../data/X8/modular/X8_r6_longer_products_d00-03.csv) · [4–6](../../../data/X8/modular/X8_r6_longer_products_d04-06.csv) | [CSV](../../../data/X8/modular/X8_r6_longer_covers.csv) | None | [CSV](../../../data/X8/modular/r6_longer_operators.csv) |

## All-order formulas

Each link in the two input columns is a CSV for the combined basis through the specified rank. The counts are cumulative. The coordinate set can change when the terminal rank changes. Use the same terminal rank for all inputs to one formula. The moment counts refer to the original affine origin over the common Fourier range. A moment is an expansion coefficient of the defining integral from [the period construction](PERIODS.md). The formula uses that integral beyond the tabulated moments.

| Model | Rank | Geometric inputs | With GV | Moments | Re-expansion |
|---|---:|---:|---:|---:|---|
| X5 | 4 | [130](../../../data/X5/modular/modular_form_r4_combined.csv) | [129](../../../data/X5/modular/modular_form_r4_combined_gv.csv) | [648](../../../data/X5/modular/r4_longer_moments.csv) | [Check](../../../data/X5/modular/r4_longer_reexpansion.csv) |
| X5 | 5 | [352](../../../data/X5/modular/modular_form_r5_combined.csv) | [310](../../../data/X5/modular/modular_form_r5_combined_gv.csv) | [627](../../../data/X5/modular/r5_longer_moments.csv) | [Check](../../../data/X5/modular/r5_longer_reexpansion.csv) |
| X5 | 6 | [803](../../../data/X5/modular/modular_form_r6_combined.csv) | [671](../../../data/X5/modular/modular_form_r6_combined_gv.csv) | [680](../../../data/X5/modular/r6_longer_moments.csv) | [Check](../../../data/X5/modular/r6_longer_reexpansion.csv) |
| X6 | 4 | [60](../../../data/X6/modular/modular_form_r4_combined.csv) | [59](../../../data/X6/modular/modular_form_r4_combined_gv.csv) | [429](../../../data/X6/modular/r4_longer_moments.csv) | [Check](../../../data/X6/modular/r4_longer_reexpansion.csv) |
| X6 | 5 | [154](../../../data/X6/modular/modular_form_r5_combined.csv) | [146](../../../data/X6/modular/modular_form_r5_combined_gv.csv) | [449](../../../data/X6/modular/r5_longer_moments.csv) | [Check](../../../data/X6/modular/r5_longer_reexpansion.csv) |
| X6 | 6 | [347](../../../data/X6/modular/modular_form_r6_combined.csv) | [310](../../../data/X6/modular/modular_form_r6_combined_gv.csv) | [460](../../../data/X6/modular/r6_longer_moments.csv) | [Check](../../../data/X6/modular/r6_longer_reexpansion.csv) |
| X8 | 4 | [38](../../../data/X8/modular/modular_form_r4_combined.csv) | [37](../../../data/X8/modular/modular_form_r4_combined_gv.csv) | [307](../../../data/X8/modular/r4_longer_moments.csv) | [Check](../../../data/X8/modular/r4_longer_reexpansion.csv) |
| X8 | 5 | [101](../../../data/X8/modular/modular_form_r5_combined.csv) | [100](../../../data/X8/modular/modular_form_r5_combined_gv.csv) | [338](../../../data/X8/modular/r5_longer_moments.csv) | [Check](../../../data/X8/modular/r5_longer_reexpansion.csv) |
| X8 | 6 | [209](../../../data/X8/modular/modular_form_r6_combined.csv) | [204](../../../data/X8/modular/modular_form_r6_combined_gv.csv) | [303](../../../data/X8/modular/r6_longer_moments.csv) | [Check](../../../data/X8/modular/r6_longer_reexpansion.csv) |

### Ranks four and five

In [the affine compiler](affine_reduction.py) each row contributes `coefficient` times `parameter` times the indicated function, with `constant` meaning one. Sum the rows for the rational vector. Use the original reference origin from [rank four](FOUR.md#using-the-expression) and [rank five](FIVE.md#all-order-formula).

* `polynomial` gives $V_i J^p$ for `column` $i$ and `J_power` $p$.
* `origin` gives $\sum V_i C_i^0$ at rank four. At rank five it gives $K_{14}(h_4^0)+\sum V_i C_i^0$, with the reduced integral of the rank-five prescription.
* `response` gives the lower-rank term for the original `source` parameter. At rank four use $K_{13}(x_3)$. At rank five use $K_{14}(x_4-K_{13}^{\rm lat}(x_3))+Q_{3,1,1}(x_3)$. The variations are the original unit variations of that source. The polynomials for these responses are already included in the `polynomial` rows.

[The re-expansion](affine_moments.py) checks every affine column in both branches. The shared range ends at the smallest last order after aligning sectors for the basis. Beyond it, the check compares the change from the supplied origin. The higher common moments are determined by the new Fourier coefficients and serve as a change of basis. They provide no independent boundary conditions.

### Rank six

Use [the quadratic formula](SIX.md#all-orders) with the original $h_6^0$. The two combined CSVs encode its inputs directly. Multiply the `coefficient` by the product of each nonempty `left` and `right` coordinate. A repeated name here means an ordinary square. This convention is specific to the combined formula inputs. The expanded `products` files for the original integer family use binomial squares.

Sum `lower` rows at the same `source_parameter` to obtain the original lower input. Use it in the original lower functions to obtain $x_3,x_4,x_5$ relative to their original origins. Sum `delta_bar` at the same $(d,j)$ to obtain the change in each independent **rational** pole. The latter already includes the changing rank-three divisor and the fixed X5 correction. With $B=A x_5+M x_4+N x_3+\mathcal J_{33}(x_3,x_3)/2$, the resulting function is
$$
 h_6=h_6^0+B+\mathcal I_6((\delta\bar\Omega-B)_{\rm independent}).
$$
[The quadratic verifier](quadratic_reduction.py) reconstructs the reduced moments and tests three simultaneous assignments per branch, including the zero assignment in the combined coordinates. Each test compares the direct operator expansion with the tabulated quadratic family on all rows. It verifies each divisor independently.

## Integer recovery

The new bounds use the same fine grids and dyadic residuals as [the original circle check](CIRCLE_CHECK.md). No new numerical integrations enter here. Assume the modular completion and analyticity in [the period construction](PERIODS.md), the prescribed initial coefficients and the integer lattice after subtracting proper covers. The error test concerns the **original constant term**. The variations are computed separately with exact rational arithmetic.

Write $N=kr$, $m$ for the grid length and $Y$ for the sample height, $0.78$ at rank four and $0.79$ at ranks five and six. The first orders being solved for are $s=10,7,4$ respectively. Reflect the stored pointwise residual bounds $R_j$ to the full grid. With the normalized sample norm and the full charge multiplicities, unitarity of the Fourier transformations bounds the residual norm by
$$
 R=\left(\frac{N}{m}\sum_{j=0}^{m-1}R_j^2\right)^{1/2}.
$$
For $T(d,t)=e^{-2\pi dt}/(1-e^{-2\pi d})$, the previous strip bound $M$ and the contraction factor $\rho$, the resulting norm bound for the scaled coefficient errors is
$$
 B=\frac{R+2\sqrt{N}M T(Y-2/5,m+s)+\sqrt{N}(E+E')}{1-\rho},
 \qquad
 \rho=\frac{e^{-2\pi\delta s}}{\sqrt{1-e^{-4\pi\delta}}},
 \quad \delta=\frac{Y}{Y^2+1/4}-Y.
$$
Here $E$ bounds the error of the correction at $Y$. For $E'$ take the maximum of the error bounds on the 12 height intervals obtained from $Y/(Y^2+x^2)$ by dividing $0\le x\le1/2$ equally. Ranks one to three use the original truncation at grade 200. For a lower rank $a\ge4$ on an interval with lower endpoint $y\ge Y_a$, the propagated input error is at most
$$
 \sqrt{m_a}\, e^{-2\pi(y-Y_a)s_a}B_a+M_a T(y-2/5,m_a+s_a).
$$
This uses Cauchy–Schwarz on the retained coefficients and the strip bound on the remaining tail.

For the panel estimates take the Bernstein ellipse parameter $\eta=4.23$. On $[a,2a]$ the centre is $3a/2$ and the semiaxes are $(\eta\pm\eta^{-1})a/4$. The maximum sine of the absolute argument is $(\eta-\eta^{-1})/(4\sqrt{2})<1/\sqrt{2}$, so the Gaussian factors have modulus at most one. For both sample arguments $\tau$ and $-1/\tau$ we have $|\arg(-i\tau)|\le\arctan(0.5/0.78)$, using $\tau$ for the argument in each case. Thus $|1-i\tau u^2|$ is at least $\cos(\arctan(0.5/0.78))>0.84$. The bound of two on the inverse power also holds on the small initial zero-mode panel by its diameter.

Partial integrals at lower ranks retain the interpolation error $6D/\eta^n$ for a derivative bound $D$ and $n$ nodes. Only the full-panel integral is needed at the terminal rank. Gauss quadrature there is exact through degree $2n-1$. Truncating the Chebyshev expansion at that degree costs at most $2D\eta^{-2n}/(1-\eta^{-1})$ in supremum norm. The integral and positive normalized quadrature each have norm one, so $6D/\eta^{2n}$ suffices on the unit panel. Propagate lower errors with both cross terms and their product as in the original check.

For exponent $\lambda$ unscale the approximation and subtract its exact proper-cover term. Call the result $x$. The acceptance condition is
$$
 |x-\mathrm{round}(x)|+B e^{2\pi Y\lambda}<1/2 .
$$
[The generator](longer_series.py) tests this strict inequality with Arb intervals and writes upward-rounded decimal bounds. It also retests all earlier continued orders. The first excluded row marks a limit of this estimate. Its coefficient need not vanish. For the changes of the series the code checks two operator choices at each rank, both orders of the rank-six mixed derivatives, and agreement with the previous coefficient files.

## Using the files

Run the following in `code/python/msw_modular` with Python. These examples use only the standard library. The sample assignments and zero coordinates in these commands are algebraic tests.

```sh
python -B read_combined.py X6 6 --longer --sample
python -B read_combined.py X6 6 --longer --sample --gv
python -B read_six.py X8 --rank 4 --longer --output trial.csv
python -B longer_verify.py 2 3 5
```

`--longer` includes the earlier `--extended` intervals. Use `--values` with [the combined reader](read_combined.py) for a specified assignment. The `read_six.py` example uses the original coordinates. For an independent reconstruction from the published files with `python-flint` and the compiled bands library, run

```sh
python -B longer_series.py 5 --bounds-only --dest check
python -B longer_series.py 3 --bounds-only --dest check
python -B longer_series.py 2 --bounds-only --dest check
python -B affine_reduction.py 2 3 5 --series --dest check
python -B affine_moments.py 2 3 5 --dest check --bands bands.dll
python -B quadratic_reduction.py 2 3 5 --check --dest check
```

For full regeneration of the response tables set up the [working layout and libraries](README.md#reproduce), including `basis/extra`, the original basis and relation files. Generate both rank-six operator variants. Then run the following for each model, using intersection numbers 5, 3 and 2 for X5, X6 and X8 respectively. The last command here illustrates X5.

```sh
python -B generate.py --k 5 3 2 --r 6 --depth 50 --bands bands.dll --lib trace4.dll
python -B longer_series.py 5 --bands bands.dll --dest check
```
