# Ranks 8 to 10 with the raw anomaly periods

[Guide](README.md) · [Theta basis and period integral](PERIODS.md) · [Additional geometry](INCIDENCE.md) · [Across ranks](SHARED.md) · [Read the formulas](read_upper.py)

These are **exact expressions with unresolved inputs** under the MSW completion and the geometric assumptions of the main tables. A value at every power of $q$ follows once the independent integer polar indices and the requisite lower functions are known. The coefficients multiplying each raw period and the change from independent polar data to the polynomial are rational. No evaluation by GV, PT or a change of stability chamber enters these formulas.

| Model | Rank | Polar slots | Numeric¹ | Pivots | Free at this rank | Input names² | Moments³ | Files |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| X5 | 8 | [2,595](../../../data/X5/modular/r8_polar_terms.csv) | 690 | 6 | 1,899 | 2,058 | 44 | [Polynomial](../../../data/X5/modular/modular_form_r8.csv) · [Dual](../../../data/X5/modular/r8_dual.csv) |
| X5 | 9 | [3,928](../../../data/X5/modular/r9_polar_terms.csv) | 909 | 6 | 3,013 | 3,050 | 55 | [Polynomial](../../../data/X5/modular/modular_form_r9.csv) · [Dual](../../../data/X5/modular/r9_dual.csv) |
| X5 | 10 | [5,961](../../../data/X5/modular/r10_polar_terms.csv) | 1,235 | 5 | 4,721 | 5,151 | 69 | [Polynomial](../../../data/X5/modular/modular_form_r10.csv) · [Dual](../../../data/X5/modular/r10_dual.csv) |
| X6 | 8 | [1,014](../../../data/X6/modular/r8_polar_terms.csv) | 286 | 0 | 728 | 782 | 10 | [Polynomial](../../../data/X6/modular/modular_form_r8.csv) · [Dual](../../../data/X6/modular/r8_dual.csv) |
| X6 | 9 | [1,497](../../../data/X6/modular/r9_polar_terms.csv) | 375 | 3 | 1,119 | 1,134 | 23 | [Polynomial](../../../data/X6/modular/modular_form_r9.csv) · [Dual](../../../data/X6/modular/r9_dual.csv) |
| X6 | 10 | [2,283](../../../data/X6/modular/r10_polar_terms.csv) | 514 | 4 | 1,765 | 1,950 | 24 | [Polynomial](../../../data/X6/modular/modular_form_r10.csv) · [Dual](../../../data/X6/modular/r10_dual.csv) |
| X8 | 8 | [519](../../../data/X8/modular/r8_polar_terms.csv) | 137 | 3 | 379 | 423 | 10 | [Polynomial](../../../data/X8/modular/modular_form_r8.csv) · [Dual](../../../data/X8/modular/r8_dual.csv) |
| X8 | 9 | [774](../../../data/X8/modular/r9_polar_terms.csv) | 185 | 3 | 586 | 597 | 10 | [Polynomial](../../../data/X8/modular/modular_form_r9.csv) · [Dual](../../../data/X8/modular/r9_dual.csv) |
| X8 | 10 | [1,121](../../../data/X8/modular/r10_polar_terms.csv) | 250 | 3 | 868 | 983 | 10 | [Polynomial](../../../data/X8/modular/modular_form_r10.csv) · [Dual](../../../data/X8/modular/r10_dual.csv) |

1. Includes zeros and the conditional entries of `polar.csv`. See the `flag` column. There is no default substitution from the [shared equations](SHARED.md) or [stronger rank-zero conjecture](RANK_ZERO.md).
2. Distinct integer coordinates in the files, including lower ranks needed explicitly for charge divisions. Additional dependence on lower ranks enters via the moment integrals. The input count is **not** a new dimension count.
3. Raw moments through the last common polar order, including those needed to match the polynomial. They are defined functionals of lower ranks. In particular X6 at rank eight has no polar equation, but the polynomial and the continuation still use its moments.

## Reading a polar row

Group `rR_polar_terms.csv` by `r,d,j` and sum the terms after multiplying each by `source`. Here `R` in a file name stands for the rank. `polar_constant` has multiplier one. Names beginning with `u_` have the meaning in `polar.csv`. For `M_i_u` use the **raw** $M_{iu}$ in [the period formula](PERIODS.md#finite-equations-and-arbitrary-continuation) at this rank. The columns give $\bar\Omega$, its multicover correction and $\Omega$ separately. An identically zero row has a zero constant entry. A pivot is evaluated by the normalized equation $\beta M-W_{\mathrm{ind}} b_{\mathrm{ind}}$. A divided charge can reach ranks three through five, so the cover itself can be variable. In particular the coefficient of an independent integer coordinate in $\Omega$ can be one even when $\bar\Omega$ has several other terms.

## Complete modular expression

Use $V_i$, $T_i^*$, $J$, and the Cauchy integral $C_i$ in [PERIODS.md](PERIODS.md). For each `column` $i$, `modular_form_rR.csv` gives coefficients of $J^{\text{J_power}}$ for the constant and raw moment terms $P_i^0,P_i^{au}$. The separate dual table implements the remaining linear map $D$. The answer is
$$
 h_r=\sum_i V_i\left(P_i^0(J)+\sum_{a,u} M_{au} P_i^{au}(J)+D_i[v]\,(J)+C_i(J)\right),
 \qquad C_i(J)=\sum_{u>0} M_{iu} J^{-u}\quad (|J|>1728).
$$
Here $v$ consists of the **nonconstant terms of the independent rational polar indices**. Omit pivots and auxiliary negatives, and include the variable covers. The moment columns correct the polynomial so that adding $C_i$ preserves all the independent polar coefficients. Setting $C_i$ or the missing $u$'s to zero does not in general give a physical spectrum. A period calculated after subtracting holomorphic products at earlier ranks must first be converted back to the raw convention.

### The smaller inverse matrices

Set $T_i=T_i^*$, $S=qJ$, $\lambda_d=p_d-N/24$ as in [the basis](principal.py), $\ell_d=\lceil-\lambda_d\rceil-1$ and $c=\min_i(T_i,\ell_i)-1$. Define
$$
 W_{di}=q^{-\lambda_d-c} V_{di} J^{T_i-c},
 \qquad v_d(q)=\sum_{j} v_{dj} q^{j-\mathrm{off}_d},
 \qquad \mathrm{off}_d=\lambda_d-\mathrm{lead}_d .
$$
$W(0)^{-1}$ is the `leading` block of the dual table. Compute $g=W^{-1}v$ by power series division. For $0\le t\le c$ the coefficient of $J^{T_i-t}$ in $D_i[v]$ is
$$
 [q^t]\left(1-\frac{qS'}{S}\right)S^{t-c} g_i .
$$
Indeed a monomial indexed by $s$ contributes $q^s S^{c-s}$ to $g_i$. For $s<t$ the ordinary coefficient and the logarithmic derivative term cancel by differentiating $S^{t-s}$. At $s=t$ the constant term is one, and $s>t$ cannot contribute.

Subtract the response of these early columns from the independent polar data. Multiply the residual at the indicated `d,j` by the `tail` entries and add to the given `column,J_power`. This recovers all $t>c$ with $t\le T_i$. The small matrices replace a dense inverse on thousands of rows. [The generator](upper_forms.py) uses the principal-part elimination, while [the reader](read_upper.py) uses the coefficient identity above.

## Reproduction

Run in `code/python/msw_modular/` with Python and `python-flint`. Use the published files directly, or first build the lower tables as in [the guide](README.md). For a separate output directory pass `--dest DIR` to the generator and `--dir DIR` to the reader.

```sh
python upper_forms.py --dest reconstructed
python read_upper.py --dir reconstructed --check --extra 10
python verify_upper_low.py
python read_upper.py --k 5 --r 10 --list
```

The first check uses two signed, nonzero test assignments for every model and rank. It checks both polynomial constructions, the full polar table and all auxiliary zeros over the rationals. The [lower-rank test](verify_upper_low.py) reconstructs the raw moments by decomposing the rank 4–6 origins. It checks the polynomials and all polar rows against that decomposition. Test assignments are never saved as MSW indices.

The last command writes `specialized/X5/r10_required.csv`. For a chosen assignment fill every `value` and pass the file with `--inputs` in place of `--list`. Integer coordinates must be integral. The raw moments are rational numbers in this interface. The program refuses omitted inputs. By default it expands through common order $\max_d\ell_d$. Use the same `--extra N` with both commands to request another $N$ orders in every sector. This requires additional moments. The reader checks the supplied data algebraically. It cannot certify that a supplied moment equals its integral.
