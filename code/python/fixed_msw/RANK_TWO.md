# A rank-two polar constraint on X5, X6 and X8

[Repository guide](../../../README.md) · [Direct coverage](COVERAGE.md) · [Derivation in Python](rank_two.py) · [Independent checks](check_rank_two.py)

The direct calculation leaves just one polar grade in rank two on each cover. **Assuming the rank-two MSW modular anomaly**, the other grades determine these two entries. On X5 the same argument gives a single relation among four unknowns. These are conditional deductions. The fixed-polynomial tables, coverage counts and higher-rank inputs remain independent of this step.

| Data | Degree | Grade | Power of $q$ | $\overline\Omega$ | Multicover | $\Omega$ |
|---|---:|---:|---:|---:|---:|---:|
| [X6](../../../data/X6/X6_rank2_constraint.csv) | 0 | 4 | $-1/2$ | 743,628,513 | 0 | 743,628,513 |
| [X8](../../../data/X8/X8_rank2_constraint.csv) | 0 | 4 | $-1/3$ | −2,697,505,724 | −14,752 | −2,697,490,972 |

For [X5](../../../data/X5/X5_rank2_constraint.csv) put $b_d=\overline\Omega_{2,-d}[5]$. The equation is
$$
 \boxed{25 b_0 -34 b_1-b_4+10 b_5=-679119156000.}
$$
The last entry contains $58500/4=14625$ from the primitive neutral sector. The other three have no multicover. Thus the same linear combination of **integer** indices is $-679119302250$. All four entries have nonzero weights and three independent choices remain. No individual value follows.

## Scope and inputs

The inputs for the calculation are the primitive MSW series, the rank-two entries in the direct tables, the charge lattice and the following modular hypothesis. We use the rank-two specialization of the [MSW modular transformation and anomaly, equations (2.6), (2.8), (2.12)–(2.13)](https://arxiv.org/pdf/2411.17699#page=8) and the [two-charge solution, equations (4.2)–(4.11)](https://arxiv.org/pdf/2411.17699#page=13). This is an additional assumption about the continuum contribution. We do not derive that physics from the compact worldsheet. Neither the anomaly evaluation nor the fit reads GV, PT, wall terms or any reference rank-two series. No wall-crossing identity is evaluated. Having only the transformation of a homogeneous modular form without its anomaly would change the right-hand sides.

The two fitted entries are predictions for a further fixed-stability computation. The test does not independently confirm the direct rank-two inputs. In either case there is one unmeasured coefficient for one equation. All rows are polar, and no higher-rank or nonpolar continuation is included here.

## Anomaly contribution from the primitive traces

Set $k=H^3$, $c=c_2(X)\cdot H$, $C_r=kr^3+cr$, $\delta_{r,d}=\operatorname{frac}(d^2/(2kr)-rd/2)$ and use one representative $0\le d\le k$ at rank two. The power at grade $j$ is $j+\delta_{2,d}-C_2/24$. For $\lambda=k-d$, write $h_{1,a}$ for the primitive component with residue $a$ modulo $k$, using charge conjugation. The holomorphic particular solution in these conventions is
$$
 A_d=(-1)^\lambda\sum_{a\bmod k}
       G^{(k)}_{2a-\lambda}\, h_{1,a}h_{1,\lambda-a}.
$$
The shifted rank-two residue in the cited convention is $\lambda$. The two primitive residues sum to it modulo $k$. The relative label is $2a-\lambda$ modulo $2k$ by [equation (D.24)](https://arxiv.org/pdf/2411.17699#page=56). The sum is ordered, so conjugate sectors need their actual multiplicities.

All three $k$ are prime. Write $H(D)$ for the Hurwitz class number including imprimitive forms, with $H(0)=-1/12$. Resolving the two prime Hecke terms gives
$$
 2G^{(k)}_x =
 \sum_{\substack{D\ge0\\ D+x^2\equiv0\ (4k)}} H(D)q^{D/(4k)}
 + k\,\mathbf1_{k\mid x}
 \sum_{\substack{D\ge0\\ D+(x/k)^2\equiv0\ (4)}} H(D)q^{kD/4}.
$$
The second sum is taken only when $k$ divides $x$. The first congruence comes from summing the $k$ roots of unity after rescaling $\tau$ by $1/k$. The other divisor of the prime rescales $\tau$ by $k$. The factor $1/2$ is the prime normalization in (4.10). The program uses $24G$ and restores the denominator exactly. The initial grade of each product relative to the unshifted rank-two component is
$$
 k/4 + \delta_{1,a}+\delta_{1,\lambda-a}
 +\operatorname{frac}(-x^2/(4k))-\delta_{2,d}.
$$
All these shifts are nonnegative integers. Only the polar part of $A$ is needed.

## Why there is one equation

Let $\Theta_d=\sum_{\ell\equiv d\ (2k)}q^{\ell^2/(4k)}$ and $D_w=q\partial_q-wE_2/12$. Starting at weight $1/2$, raise the weight by two after each derivative. For $N=C_2+24\lfloor k/4\rfloor$, the homogeneous part has the expansion
$$
 h_{2,-d}-A_d=\eta^{-N}\sum_{i=0}^k
       f_i D^i\Theta_d,\qquad f_i\in M_{N/2-2-2i}(\mathrm{SL}_2(\mathbb Z)).
$$
Indeed the multipliers of $\eta^N(h_2-A)$ and $\Theta$ agree by (2.6) on the charge-conjugation invariant subspace. The columns of the matrix of derivatives have weights $1/2+2i$. Its determinant has weight $W=(k+1)(2k+1)/2$. The leading coefficient is a nonzero Vandermonde in $p_d=d^2/(4k)$, times the nonzero leading theta coefficients, since the successive derivative polynomials are monic. The order is $\sum p_d=W/12$. Dividing the determinant by $\eta^{2W}$ gives a holomorphic weight-zero function with finite character, nonzero and finite at the cusp. A power with trivial character is constant, proving invertibility in the upper half-plane.

In row $d$ the numerator $\eta^N(h_{2,-d}-A_d)$ starts at least at $p_d$ because $\lfloor k/4\rfloor\ge\lfloor p_d\rfloor$. Stripping $q^{p_d}$ from each row leaves an invertible constant term. The scalar coefficients are therefore holomorphic at the cusp as well. This proves the expansion, including the extra allowance needed for $d=5$ on X5.

The code uses all monomials $E_4^aE_6^b$ of the required scalar weight and includes a zero equation at each auxiliary negative grade before $j=0$. The rank calculation is over exact fractions.

| Model | $N$ | Polar slots | Auxiliary zeros | Matrix rank | Allowed polar dimension | Relations |
|---|---:|---:|---:|---:|---:|---:|
| X5 | 164 | 36 | 5 | 40 | 35 | 1 |
| X6 | 108 | 19 | 0 | 18 | 18 | 1 |
| X8 | 104 | 14 | 0 | 13 | 13 | 1 |

Take the left null vector and remove its auxiliary entries. Normalize the weights $w_{d,j}$ to relatively prime integers with the last neutral entry positive. The equation on rational coefficients is
$$
 \sum_{d,j}w_{d,j}\overline\Omega_{2,-d}[j]=
 \sum_{d,j}w_{d,j} A_d[j].
$$
The right side is independent of the choice of particular solution within the same pole bound, since the difference is homogeneous.

| Model | Right side | Weighted direct sum | Remaining right side | Weight at final neutral grade |
|---|---:|---:|---:|---:|
| X5 | −2,223,759,916,250 | −1,544,640,760,250 | −679,119,156,000 | 25 |
| X6 | 1,999,285,776 | −231,599,763 | 2,230,885,539 | 3 |
| X8 | −2,004,375,744 | 3,390,635,704 | −5,395,011,448 | 2 |

For X8, half the missing charge lies in the rank-one degree-one sector at grade one. Hence the multicover is $-59008/4$. On X6 the Euler characteristic is odd. [The check](check_rank_two.py) uses direct lattice division independently of the grade formula.

## Files and checks

Each `X*_rank2_constraint.csv` has one row per rank-two polar slot. Multiply `weight` by `anomaly_part` and sum to reproduce `relation_rhs`. Subtract the sum of `weight` times the available `bar_Omega_direct` to reproduce `unfixed_rhs`. Both right sides are repeated for convenience and must be read once per model. The columns `bar_Omega_modular` and `Omega_modular` are populated only when a single missing coefficient is determined. Blank values remain unknown or are inapplicable, as indicated by `status`. A numerical zero is always explicit.

[The independent check](check_rank_two.py) uses a denominator $\eta^{N+24}$, a triangular scalar basis $E_4^aE_6^b\Delta^t$ with $b\le1$, and [Rankin–Cohen brackets](https://arxiv.org/pdf/1406.0770#page=10) in place of Serre derivatives. It verifies that the weighted combination of all physical rows lies in the span of the auxiliary rows and that the enlarged matrix has exactly one relation. Separately it enumerates both signs of reduced quadratic forms, checks the [Kronecker–Hurwitz sums](https://people.mpim-bonn.mpg.de/zagier/files/preprints/kronhur-submitted.pdf#page=1) and multiplies the two Hecke contributions at their fractional powers with the conjugate choice of residue. These checks test the arithmetic and conventions. The MSW anomaly remains a hypothesis.

Run from the repository root with Python 3.10 or newer.

```sh
python code/python/fixed_msw/build.py --output new-data
python code/python/fixed_msw/verify.py --data data
```
