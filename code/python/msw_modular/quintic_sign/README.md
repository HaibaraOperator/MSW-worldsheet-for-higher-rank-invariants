# Checking the quintic support sign

The [sign audit](../../../../data/X5/modular/support_sign_audit.csv) compares two ways of weighting a residual family of curves. The two columns give **total indices**. The column `stored_Omega` uses the original convolution. The column `fibre_Omega` uses the dimension of the moving support for the residual term. The other summands, including the separate matrix contribution at $(r,d,j)=(6,13,23)$, are held fixed.

## Where the sign enters

The [geometric calculation](../SUPPORT_SIGN.md#two-normalizations) assigns the new family an intrinsic signed weight $I_d$. At genus loss $i$ the support has $U=V-i$ sections on the ordinary locus. The relative Behrend sign on a smooth projective bundle of dimension $U-1$ is $(-1)^{U-1}$ and the fibre has Euler characteristic $U$. Thus the contribution is

$$
(-1)^{U-1}U I_d = (-1)^{V-1}U\,(-1)^i I_d .
$$

The original [comparison script](../support_sign.py) forms both totals from the same geometric data and rank-one indices. The additional factor $(-1)^i$ reverses one summand at loss three. This changes five totals at degree 13 and four at degree 17. All nine keep their overall signs. The six controls at loss four agree in both conventions.

## What the PT and wall calculations check

* [Local weights and the DT/PT comparison](quintic_weights.md) discusses the extra extension parameters where the number of sections jumps. The [weight check](quintic_weights.py) uses the PT numerators and primitive indices to test the resulting normalization, including the six controls.
* [Finite wall calculation](quintic_walls.md) reconstructs each of the nine totals from the PT numerators, the rank-one DT/PT relation and the primitive vanishing inputs. The [wall program](quintic_walls.py) evaluates both allowed determinant pairs before comparing the sum with the audit. Its [202 rows](quintic_walls.csv) give the individual contributions and exclusions.

Both calculations use the same numerical PT inputs. The wall sums agree with `fibre_Omega` in all nine cases. This checks the totals under the stated assumptions. Identifying the local geometric contributions also requires the residual-family and deformation arguments. The original coefficient tables and their dependent modular series retain the stored convention.

## Reproduce the comparison

Run both commands from the repository root with Python 3.10 or later, with assertions enabled. Only the standard library is required.

```sh
python code/python/msw_modular/quintic_sign/quintic_weights.py
python code/python/msw_modular/quintic_sign/quintic_walls.py
```

Both scripts verify the input extracts against the data in this checkout. The wall program compares its output with the saved rows. To write a fresh CSV, pass the path to the audit followed by the output path.

```sh
python code/python/msw_modular/quintic_sign/quintic_walls.py data/X5/modular/support_sign_audit.csv rebuilt_walls.csv
```
