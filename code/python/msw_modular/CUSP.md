# Separating the polynomial from the anomaly at ranks one through ten

[Combined hypotheses and coordinates](COMBINED.md) · [Theta basis and integrals](PERIODS.md) · [Basis generator](cusp_basis.py) · [Series transform](cusp_series.py) · [Formula generator](cusp_forms.py) · [Reader](read_cusp.py)

The polynomial in $J$ can be computed from the independent rational poles alone in a basis chosen at the cusp. In particular, the rank-ten polynomial needs no unknown rank-ten moment as an input. At the remaining dependent poles only one first moment per affected sector is needed. Further orders require further moments of the lower-rank anomaly. All of these are defined by the same integral below.

This is an exact change of basis for the conditional [MSW period representation](PERIODS.md). It supplies no new polar boundary conditions. The rank-one and rank-two families are fixed under their hypotheses. Every higher rank retains undetermined indices. The optional GV branch changes prescribed curve coefficients. No wall-crossing identity enters this construction. Numerical identifications of integers from earlier higher-rank integrations carry the qualifications in [rank seven](SEVEN.md), [ranks eight and nine](EIGHT.md) and [rank ten](TEN.md).

## Files

The counts linked under geometry and GV give the independent input counts through the indicated terminal rank. “Independent poles” counts the nonpivot slots before imposing geometry, including known values and zeros. “Variable” counts these slots whose rational coefficients can still depend on parameters. It can exceed the number of newly free indices. The final column gives the common number of nonnegative orders per folded sector encoded here, including the [continuation at ranks seven to nine](UPPER_SERIES.md).

| Model | Rank | Geometry | With GV | Independent poles | Variable, geometry / GV | First moments at poles | Nonnegative orders |
|---|---:|---:|---:|---:|---:|---:|---:|
| X5 | 7 | [1,611](../../../data/X5/modular/modular_form_r7_combined.csv) | [1,281](../../../data/X5/modular/modular_form_r7_combined_gv.csv) | 1,545 | 1,014 / 610 | 4 | 12 |
| X5 | 8 | [3,009](../../../data/X5/modular/modular_form_r8_combined.csv) | [2,419](../../../data/X5/modular/modular_form_r8_combined_gv.csv) | 2,589 | 1,820 / 1,138 | 6 | 5 |
| X5 | 9 | [5,203](../../../data/X5/modular/modular_form_r9_combined.csv) | [4,243](../../../data/X5/modular/modular_form_r9_combined_gv.csv) | 3,922 | 2,906 / 1,835 | 6 | 0 |
| X5 | 10 | [8,696](../../../data/X5/modular/modular_form_r10_combined.csv) | [7,283](../../../data/X5/modular/modular_form_r10_combined_gv.csv) | 5,956 | 4,575 / 3,140 | 5 | 0 |
| X6 | 7 | [672](../../../data/X6/modular/modular_form_r7_combined.csv) | [562](../../../data/X6/modular/modular_form_r7_combined_gv.csv) | 605 | 388 / 252 | 3 | 19 |
| X6 | 8 | [1,231](../../../data/X6/modular/modular_form_r8_combined.csv) | [1,023](../../../data/X6/modular/modular_form_r8_combined_gv.csv) | 1,014 | 699 / 461 | 0 | 3 |
| X6 | 9 | [2,069](../../../data/X6/modular/modular_form_r9_combined.csv) | [1,723](../../../data/X6/modular/modular_form_r9_combined_gv.csv) | 1,494 | 1,095 / 700 | 3 | 0 |
| X6 | 10 | [3,410](../../../data/X6/modular/modular_form_r10_combined.csv) | [2,889](../../../data/X6/modular/modular_form_r10_combined_gv.csv) | 2,279 | 1,733 / 1,166 | 4 | 0 |
| X8 | 7 | [394](../../../data/X8/modular/modular_form_r7_combined.csv) | [368](../../../data/X8/modular/modular_form_r7_combined_gv.csv) | 331 | 191 / 164 | 2 | 20 |
| X8 | 8 | [696](../../../data/X8/modular/modular_form_r8_combined.csv) | [623](../../../data/X8/modular/modular_form_r8_combined_gv.csv) | 516 | 326 / 255 | 3 | 5 |
| X8 | 9 | [1,157](../../../data/X8/modular/modular_form_r9_combined.csv) | [1,019](../../../data/X8/modular/modular_form_r9_combined_gv.csv) | 771 | 529 / 396 | 3 | 2 |
| X8 | 10 | [1,835](../../../data/X8/modular/modular_form_r10_combined.csv) | [1,616](../../../data/X8/modular/modular_form_r10_combined_gv.csv) | 1,118 | 811 / 597 | 3 | 0 |

| Model | Basis and inverse | Exponents | Ranks 1–6, geometry / GV | Matrix checks | Reference checks | Nonzero assignments | Synthetic test |
|---|---|---|---|---|---|---|---|
| X5 | [A and R](../../../data/X5/modular/cusp_basis.csv) | [Orders](../../../data/X5/modular/cusp_orders.csv) | [Geometry](../../../data/X5/modular/cusp_low_combined.csv) / [GV](../../../data/X5/modular/cusp_low_combined_gv.csv) | [CSV](../../../data/X5/modular/cusp_check.csv) | [CSV](../../../data/X5/modular/cusp_forms_check.csv) | [CSV](../../../data/X5/modular/cusp_assignment_check.csv) | [CSV](../../../data/X5/modular/cusp_transform_check.csv) |
| X6 | [A and R](../../../data/X6/modular/cusp_basis.csv) | [Orders](../../../data/X6/modular/cusp_orders.csv) | [Geometry](../../../data/X6/modular/cusp_low_combined.csv) / [GV](../../../data/X6/modular/cusp_low_combined_gv.csv) | [CSV](../../../data/X6/modular/cusp_check.csv) | [CSV](../../../data/X6/modular/cusp_forms_check.csv) | [CSV](../../../data/X6/modular/cusp_assignment_check.csv) | [CSV](../../../data/X6/modular/cusp_transform_check.csv) |
| X8 | [A and R](../../../data/X8/modular/cusp_basis.csv) | [Orders](../../../data/X8/modular/cusp_orders.csv) | [Geometry](../../../data/X8/modular/cusp_low_combined.csv) / [GV](../../../data/X8/modular/cusp_low_combined_gv.csv) | [CSV](../../../data/X8/modular/cusp_check.csv) | [CSV](../../../data/X8/modular/cusp_forms_check.csv) | [CSV](../../../data/X8/modular/cusp_assignment_check.csv) | [CSV](../../../data/X8/modular/cusp_transform_check.csv) |

The lower files include ten nonnegative orders per sector at ranks one and two, the largest common range through grade 200 at rank three and the largest uniform part of the [longer series](LONGER.md) at ranks four to six. The original low-rank files retain all their orders. The `cusp_check.csv` count `original_moment_slots` is the size of the rectangular truncation of the original period vector through the last common polar order. The independent linear conditions on these moments already numbered only the pivots.

## Construction of the basis

Use the folded row conventions, functions $V_i$, exponents $\lambda_d$, shifts $o_d$ and bounds $T_i^*$ from [the original construction](PERIODS.md#a-basis-and-its-inverse). Write $\ell_d=\lceil-\lambda_d\rceil-1-o_d$. In all thirty cases the pivot list has at most one entry per sector, always at its last negative power. Include the already evaluated rank-two pivot in this rule. Let $\epsilon_d$ indicate a pivot in that sector. Set
$$
 m_d=\ell_d-\epsilon_d,\quad e_d=m_d+o_d,\quad \alpha_d=\lambda_d+e_d .
$$
Then $-1\le\alpha_d<0$ in the ordinary rows and $-2\le\alpha_d<-1$ in the pivot rows. Let $q^\alpha$ denote the diagonal matrix of these leading powers.

For column $i$ prescribe the independent polar coefficients to be one at $(i,e_i)$ and zero elsewhere. Set auxiliary negative grades to zero. Write the resulting weakly holomorphic columns as
$$
 U=V A(J)=q^\alpha F(q),\qquad F(0)=I.
$$
The leading condition follows because all coefficients up to $e_d$ have been prescribed in each row. To find $A$, let $c=\min_d m_d$. Use columns $V_i J^{T_i^*-t}$ with $c\le t\le T_i^*$ and rows $(d,s)$ with $c\le s\le m_d$. The counts agree by $\sum_d m_d=\sum_i T_i^*$. Orders below $c$ vanish for those columns. The generator solves this square system over the rationals, with all right-hand sides at once. The largest such system is $139\times139$.

The derivative determinant has nonzero leading coefficient. Comparing the leading exponents of $\det U$ and $\det V$ gives $\operatorname{ord}_q\det A=\sum_d m_d-\sum_i T_i^*=0$. A polynomial in $J$ with a finite nonzero limit at infinity is constant. Thus $R=A^{-1}$ is polynomial too. Inside the cut-plane construction $U^{-1}=R V^{-1}$. The rational matrices introduce no new singularities at finite $J$. The exported entries use zero-based row and column numbers. Missing matrix entries are zero. Both polynomial products $AR$ and $RA$ are verified against the identity.

## Polynomial and moments

Let $b_{d,j}=\bar\Omega_{r,d}[j]$, with all proper covers included. Form
$$
 Y_d(q)=\sum_{j=0}^{e_d} b_{d,j} q^{j-e_d},\qquad
 P(J)=[F(q)^{-1}Y(q)]_{\ge0\text{ in }J}.
$$
Take the polynomial part of the Laurent expansion at $J=\infty$. Since $J=q^{-1}+744+\cdots$, this requires only the coefficients up to and including $q^0$. Multiplication by the regular matrix $F^{-1}$ cannot move later Fourier terms into this range. This proves the asserted independence from moments. Equivalently apply the old homogeneous interpolation to the independent poles, with the particular solution omitted in that auxiliary step, and multiply the resulting polynomial by $R$. The programs compare these two procedures.

For the full function define $\rho(s)=\operatorname{Im}(V(\tau_L)^{-1}L_r(\tau_L))$ using [the left arc and the triangular anomaly](PERIODS.md#the-cut-in-the-j-plane). Then
$$
 h_r(\tau)=U(\tau)\left(P(J)+\frac1\pi\int_0^{1728}\frac{R(s)\rho(s)}{J-s}\,ds\right).
$$
For $R(J)=\sum_a R_a J^a$, the coefficient of $J^{-u}$ in this integral is
$$
 M^U_{d,u}=\sum_{i,a}(R_a)_{di}\,M^V_{i,u+a}.
$$
The polynomial part absorbs the difference between multiplying the old integral by $R(J)$ and using $R(s)$ inside it. This follows by polynomial division of $(R(J)-R(s))/(J-s)$.

In the normalized basis $U_{di}J^{-u}=q^{\alpha_d+u}(\delta_{di}+O(q))$. Only $M^U_{d,1}$ can contribute at a dependent pole in row $d$, with coefficient one. Thus the first-moment transform in that row equals the old normalized $\beta$ functional. Every entry agrees exactly, including 1,552 nonzero weights over the thirty systems. For $N$ further nonnegative orders per sector the required moments have $1\le u\le N+\epsilon_d$. At the last order an off-diagonal term costs at least one further power of $q$, so the shorter ordinary rows suffice even in the pivot sectors.

## Reading the normalized CSVs

Use the files in this note as one representation. Keep the original basis, reduced periods and lattice operators in the earlier notes together when using their representation. The normalized files have five row kinds.

| Kind | Use |
|---|---|
| `polynomial` | Coefficient of $J^{\text{J_power}}$ in column `column` of the reference polynomial $P_0$. Missing terms are zero. |
| `moment` | Coefficient at a negative `J_power` in the reference integral. A zero here can change under an assignment. |
| `independent` | Subtract `origin_bar` from the current rational index at $(d,j)$ before applying the polynomial transform. |
| `pivot` | Use the same subtraction to update the first moment of that sector. |
| `continued` | Use the same subtraction to update the finite expansion of the integral. |

For each file the reference sets the **terminal rank's own** [combined coordinates](COMBINED.md) to zero. It is an algebraic reference, with no assertion of physical realization. A different terminal rank can use different coordinates. For a chosen assignment use its rational indices across all ranks and subtract the indicated references. The finite transform of the resulting difference adds to $P_0$ and the reference moments. In the polynomial step only the `independent` rows are needed. For a nonnegative expansion use all applicable changes, including those of the independent poles. The integral in the all-order formula always uses the actual lower functions for the chosen assignment. No reference moment is held fixed by convention.

The generator uses the published combined equations for all references. For a separate check the reader evaluates every rank in one terminal rank-ten chart with signed test inputs. It computes the independent rational poles again from the primitive coefficients and the divisor sums. Even at rank ten that second route needs lower pivots only through rank five. It recovers the polynomial by both procedures and re-expands in the original theta basis. Both branches check 33,709 coefficients each. A separate test covers 28,142 artificial rational entries through ten nonnegative orders in every sector. These tests check algebraic consistency. They supply no new physical coefficients.

## Reproduction

Run in `code/python/msw_modular` with `python-flint`. To evaluate the normalized formula in an explicit coordinate chart, replace `--sample` with `--values assignment.csv` using the complete `coordinate,value` file for the chosen terminal rank and branch. Output files must be new.

```sh
python -B read_cusp.py X5 10 --sample --poly-only --output polynomial.csv
python -B read_cusp.py X6 10 --sample --through --check --output through_ten.csv
python -B read_cusp.py X8 9 --sample --gv --check
```

To regenerate the basis and verify the tables against the distributed data, run

```sh
python -B cusp_basis.py 2 3 5 --dest check
python -B cusp_forms.py 2 3 5 --test --dest check
python -B cusp_forms.py 2 3 5 --dest check
python -B read_cusp.py X5 10 --test-all check
python -B read_cusp.py X6 10 --test-all check
python -B read_cusp.py X8 10 --test-all check
```

The intersection numbers 2, 3 and 5 label X8, X6 and X5. To read the regenerated normalized forms with the original polar and basis inputs, add `--folder check` to the reader.
