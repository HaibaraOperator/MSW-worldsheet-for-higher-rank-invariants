# Rank seven with independent polar inputs

[Guide](README.md) · [Rank six](SIX.md) · [Rank eight](EIGHT.md) · [Periods and basis](PERIODS.md) · [Compiler](seventh_export.py) · [Reader](read_moments.py) · [Optional geometry](LIFT.md)

Every folded sector includes its entire polar range and the next four orders. The coefficient at a given position is an integer-valued polynomial of degree at most two in the unresolved integer indices of ranks three through seven. Its rational multicover is fixed by rank one. There is no GV/PT input or change of stability chamber. The tables use the [main assumptions](README.md), with further geometric substitutions kept separate.

| Model | Polar positions | Total rows | Input columns | Product terms | Reduced moments | Polynomial at the origin |
|---|---:|---:|---:|---:|---:|---|
| X5 | 1,549 | [1,621](../../../data/X5/modular/X5_r7_first4.csv) | 2,079 | [396,489](../../../data/X5/modular/r7_products.csv) | [33](../../../data/X5/modular/r7_reduced_moments.csv) | [CSV](../../../data/X5/modular/modular_form_r7.csv) |
| X6 | 608 | [652](../../../data/X6/modular/X6_r7_first4.csv) | 853 | [43,708](../../../data/X6/modular/r7_products.csv) | [32](../../../data/X6/modular/r7_reduced_moments.csv) | [CSV](../../../data/X6/modular/modular_form_r7.csv) |
| X8 | 333 | [365](../../../data/X8/modular/X8_r7_first4.csv) | 480 | [14,579](../../../data/X8/modular/r7_products.csv) | [25](../../../data/X8/modular/r7_reduced_moments.csv) | [CSV](../../../data/X8/modular/modular_form_r7.csv) |

## Using the files

Add the linear part in `X*_r7_first4.csv` and the product rows at the same $(d,j)$ to the corresponding constant. Distinct fields multiply. A repeated field $u$ represents $u(u-1)/2$. The constant is the evaluation with **all original free variables zero**. It is a computational reference point. A physical value at an unresolved position requires specifying the remaining inputs. A missing product row contributes zero.

Run `python read_moments.py 5 7 --set u_3_11=1 --output example.csv` for an example on X5. The first argument is $k=H^3$, so the values for X6 and X8 are 3 and 2. Unspecified fields in this example default to zero. Use `--sample` for a nonzero test assignment. To impose geometric inputs, pass the full transformed dictionary from [the lifted equations](LIFT.md) to `read_moments.check(k,7,values)`, using rank seven in both calls. For X6 one can also use [the sextic specialization](SEXTIC_SIX.md).

The output columns are the column of the modular basis, power of $J$ and exact rational coefficient **at the chosen assignment**. Nonnegative powers are the polynomial, negative powers are the initial raw Cauchy moments. The reader reconstructs them from the rational Fourier coefficients using the inverse in [interpolate.py](interpolate.py) and verifies every available order in the decomposition, including all polar obstructions. The full expression uses the anomaly integral in [the period prescription](PERIODS.md). Truncating the list of moments does not truncate that integral.

## Additional orders

| Model | Nonnegative orders per sector | Extra rows | Extra products | Total rows |
|---|---:|---:|---:|---:|
| X5 | 9 | [90](../../../data/X5/modular/X5_r7_extended.csv) | [469,530](../../../data/X5/modular/X5_r7_more_products.csv) | 1,711 |
| X6 | 7 | [33](../../../data/X6/modular/X6_r7_extended.csv) | [30,690](../../../data/X6/modular/X6_r7_more_products.csv) | 685 |
| X8 | 6 | [16](../../../data/X8/modular/X8_r7_extended.csv) | [6,864](../../../data/X8/modular/X8_r7_more_products.csv) | 381 |

Use `python read_six.py X6 --rank 7 --extended --output my_series.csv` to join the tables and evaluate the coefficients. The same command works for X5 and X8. The variable convention and integer-recovery qualification are the same as above. Both auxiliary lattice choices gave identical responses at the added orders. The X6 constants use two longer evaluations of the periods. X8 also uses two Fourier grids for the continuation.

Run `python read_moments.py 5 7 --extended --sample` for X5. Replace 5 by 3 for X6 or 2 for X8. The reader recovers 123, 65 and 41 raw moments respectively through the last common order in the shifted basis. Omitting `--sample` checks the reference assignment. The check against the original reduced moments still uses the four-order window. Run `python verify_extensions.py --k 2 3 5 --stop 7` to check the sector ranges and covers of every row.

On X5 there are five extra orders in each of 18 folded sectors. The two lattice choices give the same 1,211,073 nonzero response coefficients over the four pivots and the first nine orders. For the new constants see the [grid checks](../../../data/X5/modular/X5_r7_extension_check.csv). Both Fourier grids at height 4/5 give the same integers after subtracting covers. The 540-point grid includes a correction for aliasing from the principal S image. The 636-point grid is uncorrected. Their maximum distances from the chosen integers are below $1.7\times 10^{-43}$ and $1.8\times 10^{-79}$ respectively. The refined period calculation independently agrees on the 85 rows within its moment range, with distances below $1.5\times10^{-68}$. The other five use the fine grid as primary. The original short trial arc loses precision at these orders and was used only in its original range.

The extension check file gives the primary source and the three distances. For each grid its mantissa times two to the stated exponent is the rational-index series coefficient scaled by $\exp(-2\pi Yq_0)$, where $q_0$ denotes the exponent of the term. The reader reverses this scaling and compares every entry. The numerical tests concern the chosen zero assignment of the original independent inputs. They do not determine their physical values.

## Construction

Denote the vector of rational series at the zero assignment by $h^0_a$ and its change by $x_a$. In `r7_operators.csv` the four step numbers give finite expansions of $A,M,N,P$ acting on ranks six, five, four and three, respectively. The operator entries include the grade shifts relative to each sector. For the origin remove $A h^0_6+M h^0_5$ before taking the inverse. The remaining polynomial and reduced moments give the two files in the last columns above. Thus the stored polynomial by itself does not encode a general assignment.

For a change of the independent inputs the particular solution through the required orders is
$$
 A x_6+M x_5+N x_4+P x_3
 +\mathcal J_{4,3}(x_4-K^{\rm lat}_{1,3}x_3,x_3)
 -\tfrac12 A K^{\rm lat}_{3,3}(x_3,x_3)
 +3g^{3,3,1}(x_3,x_3,h_1).
$$
Here $K$ and $\mathcal J$ include both orders as in [the lower blocks](TRIPLE.md). The fourth operator uses the subtraction in [fourth_op.py](fourth_op.py). After subtracting this particular solution, apply the homogeneous inverse to the corrected independent poles. Two copies of rank three and one rank-one factor are possible. Three varying factors would already require rank nine. This explains the quadratic truncation. The compiler verifies the homogeneous reconstruction at two signed assignments.

## Scope of verification

* [family7.py](family7.py) computes all response terms with two auxiliary lattice choices and requires exact agreement and integrality in the binomial basis. The [Laurent tests](cancel_more.py) cover the additional ordered sums up to the indicated cancellation endpoints. The corresponding tables are [X5](../../../data/X5/modular/X5_r7_laurent.csv), [X6](../../../data/X6/modular/X6_r7_laurent.csv) and [X8](../../../data/X8/modular/X8_r7_laurent.csv).
* The origin calculation uses two numerical integrations, with an additional refinement for X5. The compiler requires identical nearest integers and final distances below $10^{-30}$. The distances are recorded for [X5](../../../data/X5/modular/r7_anomaly.csv), [X6](../../../data/X6/modular/r7_anomaly.csv) and [X8](../../../data/X8/modular/r7_anomaly.csv). The constant column in these files is the obstruction after removing the independent polar contribution. The two subsequent columns split it into lower-rank terms and the reduced part. Finite arithmetic radii and agreement between discretizations are numerical checks. A uniform analytic bound on the remaining truncation error is still needed for a proof of the rounded origin.
* The file `X*_r7_arc_trial.csv` contains the first finite sums. Use `X*_r7_arc_fine.csv` for the second and `X5_r7_arc_refined.csv` for the third on X5. The refinement used `higher_arc.py 5 --rank 7 --depth 8 --opts 200 332 256 188 1216 260 9 --tag refined --series fine` with the compiled bands library and degree 286 in the basis evaluation. In the arc files a midpoint is the mantissa times two raised to the exponent.
* With the lower files and [block data](BLOCKS.md) ready, build `trace8.c` and `trace5wide.c` as shared libraries. Use `generate.py --r 7 --depth 4`, `five_trace.py --rank 7 --depth 4 --lib ./trace5wide.so` and `fourth_op.py 5 3 2 --depth 4 --lib ./trace8.so --bands ./bands.so --lib4 ./trace4.so` with the library paths for the platform. The `--lib` and `--bands` arguments for `generate.py` point to the rank-four trace library and the bands library. For a local rebuild place the supplied arc tables in `basis/extra/`, then run `python seventh_export.py 5 3 2 --lib ./trace8.so`. The published data alone suffice for `read_moments.py`, `verify_extensions.py --stop 7` and `verify_steps.py --r 7`.
