# Sign of the support fibre on X5

[Data guide](README.md) · [Original geometry](../fixed_msw/QUINTIC_FLAGS.md) · [Check](support_sign.py) · [Fifteen comparisons](../../../data/X5/modular/support_sign_audit.csv)

**Open correction affecting nine X5 inputs.** In the residual plane and ordered line charts the sign of the projective support fibre and the sign used by the original convolution differ at odd loss. The original main tables and their modular expansions retain the stored convention. The comparison table reports both possibilities. The fibre column is preferred if the smooth dimensions and intrinsic weights of the original chart argument apply as written. The geometric identification still needs review. The geometric comparison in [support_sign.py](support_sign.py) uses the rank-one indices and the residual families.

The separate [PT and wall-crossing checks](quintic_sign/README.md) reproduce all nine totals in the `fibre_Omega` column under the stated assumptions. They test the sums. The identification of each stratum still relies on the geometric model.

| Degree | Ranks | Loss | Intrinsic contribution of the extra charts | Comparison |
|---:|---|---:|---:|---|
| 13 | 6–10 | 3 | 35,053,198,750 | Sign changes |
| 17 | 7–10 | 3 | −495,937,500 | Sign changes |
| 14 | 9–10 | 4 | 42,037,951,000 | Equal |
| 18 | 9–10 | 4 | 77,070,125,000 | Equal |
| 22 | 9–10 | 4 | −892,687,500 | Equal |

## Two normalizations

Let $V=m_r-rd+P_d$, $U=V-i$, and $E$ be the **intrinsic** signed Euler integral of the new unmarked family at its first possible loss $i$. The projective support bundle has dimension $U-1$. Its direct contribution, with the same sign at the restored deleted charts as in the [local calculation](../fixed_msw/QUINTIC_FLAGS.md#restoring-the-plane-divisors), is
$$
 (-1)^{U-1}U E.
$$
The [point convolution](../fixed_msw/CALCULATION.md#finite-modifications) extracts the common factor $(-1)^{V-1}U$. Consequently it takes $(-1)^i E$ as its additional curve factor at this loss. The functions `plane_boundary` and `two_lines` in [quintic_flags.py](../fixed_msw/quintic_flags.py) compute the dimensions of the intrinsic loci and return $E$. The original [coefficient generator](../fixed_msw/coefficients.py) adds this directly to the curve factor. These two evaluations differ by $(-1)^i$ on this summand. The previous regular terms remain the same in the comparison.

For example, at degree 13 the line split and the restored plane choices both have dimension ten. Their signed integral in the original argument is $E=(20N+35)C_2$. At rank seven $V=245$ and $U=242$. The stored contribution from this term is $+242E$ whereas the projective fibre has odd dimension 241. The integer index changes from $48\,532\,618\,465\,072\,500$ to $48\,515\,652\,716\,877\,500$. At rank six the separate matrix contribution of $-55\,148\,250\,000$ is kept as computed directly. It is outside the ordinary convolution. The corresponding whole index changes from $-29\,079\,516\,625\,256\,250$ to $-29\,069\,351\,197\,618\,750$.

The check rebuilds the intrinsic contributions from the dimensions and ambient line and conic counts, recovers all fifteen stored values and computes the alternative with the actual support dimension. It does not change the computed count of free parameters. Using the alternative in a modular series requires propagating it to dependent and nonpolar terms, beginning at rank six. Replacing just the nine polar cells in an existing expansion would not do that. The new [degree-nine calculation](NINE.md) uses the direct support sign and checks it in both conventions.

Run `python support_sign.py --dest rebuilt/X5` to regenerate the comparison. This audits the listed charts only.
## Applying the variation to a modular family

[Propagator](flag_change.py) · [Fourier changes through rank nine](../../../data/X5/modular/sign_response.csv) · [Homogeneous polynomials](../../../data/X5/modular/sign_polynomial.csv)

Take the alternative minus the stored convention, holding every other independent `u` fixed. Use the original coordinates without imposing the optional shared equations. Let $x_r$ be the change in $h_r$. It is zero below rank six. Thus no cover varies through rank ten. The same changes apply to $\bar\Omega$ and $\Omega$. Each `constant` has multiplier one, and each `u` term has the corresponding original integer index as multiplier. Sum by `r,d,j`. Omitted terms are zero within the following ranges.

| Rank | Scope | Changed positions | Nonconstant terms |
|---:|---|---:|---:|
| 6 | Polar and 21 extra grades per sector | 341 | 0 |
| 7 | Polar and 10 extra grades per sector | 186 | 0 |
| 8 | Polar and 4 extra grades per sector | 92 | 0 |
| 9 | Polar | 8 | 222 |

For the particular parts use $A,M,N$ of the [subtracted blocks](BLOCKS.md). In rank order the particular changes are
$$
 0,\qquad A_7 x_6,\qquad A_8 x_7+M_8 x_6,\qquad
 A_9x_8+M_9x_7+N_9x_6+\mathcal J_{6,3}(x_6,h_3-h_3^0).
$$
Here $h_3^0$ is the origin used to form $N_9$. The last product counts both orders. It is the only mixed term since a rank-six change leaves at most three ranks in the remaining factors. The block polynomials in `sign_polynomial.csv` add $\sum_i V_i P_i(J)$ to these particular changes. At rank nine the displayed polynomial file takes $h_3=h_3^0$. For the mixed part subtract its own independent polar values with the homogeneous inverse. This enforces zero mixed variation on every independent input. The resulting mixed pivot changes are included in `sign_response.csv`.

The computation checks all independent entries and the auxiliary zeros. The two lattice choices agree at ranks eight and nine. Two signed rank-three assignments independently reproduce the mixed responses by interchanging the binary factors and solving the full principal-part system. None of the changes depend on analytic rounding. At rank ten the comparison CSV by itself gives only the independent inputs.

Run after building the staged `basis` from [the guide](README.md) and the libraries in [the block calculation](BLOCKS.md).

```sh
python generate.py --k 5 --r 9 --depth 0 --lib trace4.dll --bands bands.dll
python flag_change.py --lib bands.dll --dest rebuilt/X5
```
