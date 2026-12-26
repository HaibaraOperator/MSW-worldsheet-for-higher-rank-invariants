# Residual checks on the continued coefficients

[Continued tables](CONTINUE.md) · [Modular equation](PERIODS.md) · [Residual calculation](check_circle.py) · [Error propagation](circle_bounds.py)

These checks concern the **constant terms of the coefficient families at the original zero assignment**. The first series at each rank, including its polar coefficients, is an input to the calculation. We assume the completion and analyticity in [the period construction](PERIODS.md), the earlier input values and the integer lattice after removing proper multicovers. The test bounds the error on the additional orders in the continued tables. It does not determine any free polar input or authenticate the underlying geometry.

Each link gives the maximum discrepancy bound rounded up, including the unscaling at each exponent. The CSV gives a dyadic upper bound `mantissa * 2^exponent` on the maximum finite residual over sectors at each point of the fine grid. Conjugation supplies the other half. Series, aliasing and quadrature errors are added separately.

| Model | Rank 4 | Rank 5 | Rank 6 |
|---|---:|---:|---:|
| X5 | [1.90e−27](../../../data/X5/modular/X5_r4_circle_residual.csv) | [8.24e−24](../../../data/X5/modular/X5_r5_circle_residual.csv) | [7.04e−27](../../../data/X5/modular/X5_r6_circle_residual.csv) |
| X6 | [1.17e−36](../../../data/X6/modular/X6_r4_circle_residual.csv) | [5.09e−49](../../../data/X6/modular/X6_r5_circle_residual.csv) | [8.01e−47](../../../data/X6/modular/X6_r6_circle_residual.csv) |
| X8 | [7.20e−35](../../../data/X8/modular/X8_r4_circle_residual.csv) | [2.05e−57](../../../data/X8/modular/X8_r5_circle_residual.csv) | [2.12e−50](../../../data/X8/modular/X8_r6_circle_residual.csv) |

## Fourier tails and the discrete equation

Write $T(d,j)=e^{-2\pi d j}/(1-e^{-2\pi d})$. At height $b$ a component bounded by $M$ has tail bounded by $M T(y-b,j)$ at height $y>b$ from exponent $j$ on, by integrating against its Fourier character. We take $b=2/5$, or $1/4$ for a separate estimate of the lower three series. The $S$ image of $|x|\le1/2$ at $b$ has heights in $[b/(b^2+1/4),1/b]$. The sum of absolute values in each known finite series is convex in the height, so the two endpoints suffice on this interval.

For the uniform bound on the whole strip $[b,1/b]$, use the maximum principle on the two boundary circles. The absolute values are periodic. Bound the lower boundary with $S$ and the upper directly by the finite part and the Fourier tail. With $N=kr$, the folded Fourier matrix has absolute row sum at most $\sqrt N$. The correction is bounded recursively by $500\sum_{a+b'=r}(M_a+A_a)(M_{b'}+A_{b'})$ with $A$ denoting the correction bounds. Indeed on the real integration path the denominator has modulus at least one and each ordered convolution has absolute sum at most $(1+\sqrt D)\sqrt D/(4\pi)$, $D=krab'\le270$. This also bounds partial integrals. The factor multiplying the unknown $M$ on the right is at most $\sqrt N T(b/(b^2+1/4)-b,j)$ and is below $0.01$. The program solves the resulting inequality for each rank in ascending order.

For a grid of size $m$ at height $Y$ take the Euclidean norm of the scaled first $m$ unknown coefficients in every sector, counting charge-conjugate sectors with their full multiplicities. Use the normalized sample norm in the grid variable. The discrete Fourier transform is isometric and the unfolded $S$ matrix is unitary. Since $|\tau|<1$, Cauchy–Schwarz on the transformed tail gives contraction factor at most
$$
 \rho=\frac{e^{-2\pi \delta s}}{\sqrt{1-e^{-4\pi\delta}}},
 \qquad \delta=\frac{Y}{Y^2+1/4}-Y ,
$$
where $s$ is the first omitted order. The two omitted tails together cost at most $2\sqrt N M T(Y-2/5,m+s)$. With maximum stored residual $R$ and correction error $E$, the scaled coefficient error in this norm is bounded by
$$
 \frac{\sqrt{mN}R+2\sqrt N M T(Y-2/5,m+s)+2\sqrt N E}{1-\rho}.
$$
At a higher rank this gives a uniform value error for a lower series by multiplying by $\sqrt m$ and adding its omitted tail. The rank-one through rank-three input used for the residual goes through grade 200, with the earlier finite part through 100 used for the coarse magnitude bound.

## Correction error

The [dyadic panels](panels.py) integrate the triangular anomaly in $0\le u\le1$. Compare the infinite flow and the node calculation to an intermediate flow with constant cutoff $g^2\le D c$ on each panel, using just the zero mode on the first panel. Here $c$ is the `cut` column and $g$ is the signed charge in a progression of step $r$. At the first endpoint $4^{\mathrm{levels}}\ge D c$. Both the infinite tail and the extra nodewise pruning start at $g^2/(D u^2)\ge c$. Bounding each side by a geometric series with ratio at most $e^{-2\pi\sqrt{c/D}}$ allows $8e^{-\pi c}\sqrt D/(4\pi)$ for the sum of these two errors per ordered pair in the stated range.

On each panel $[a,2a]$ the Bernstein ellipse of parameter four has centre $3a/2$ and semiaxes $17a/16,15a/16$. Its arguments have magnitude below $42$ degrees. The Gaussian factors therefore have modulus at most one. For both $\tau$ and $-1/\tau$ the factor $(1-i\tau u^2)^{-3/2}$ has modulus below two on the ellipses. This also holds on the initial zero-mode panel by its small diameter. The finite flow is triangular, so one can bound each successive analytic extension by its initial value and twice the maximum derivative. There are at most $1+2\sqrt{D c}/r$ retained charges per output component and ordered split.

For a partial integral, integrating the degree-$n-1$ interpolant at $n$ Gauss nodes has norm at most one on the unit panel. Indeed Gauss exactness for its squared modulus and Cauchy–Schwarz bound the partial integral by the largest nodal value. The Chebyshev tail on the ellipse then gives a partial-integration error at most $6 B/4^n$ for derivative bound $B$. Panel lengths sum to one. Propagate lower-rank errors by bounding each product with the two linear error terms and their product. `finite_panels` performs these operations in interval arithmetic. Finally `check` unscales each entry separately and adds the distance to the proposed rational coefficient. Every sum is strictly below $1/2$.

## Reproduction

With the repository tables and Python dependencies in place, verify the stored bounds in a few seconds with

```sh
python -B circle_bounds.py --stop 6
```

Recomputing the residuals requires the much longer integrations. For example, the following regenerates the X6 rank-five file in a separate directory.

```sh
python -B check_circle.py 3 5 --dest check
```

Repeat with intersection numbers 5, 3 and 2 and ranks 4, 5 and 6. A partial computation resumes from its checkpoint with the same options. The residual CSV is an input to the fast verification. To test a newly generated file with the reader, place it alongside the corresponding fine grid in a working copy.
