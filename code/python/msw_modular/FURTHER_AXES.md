# Positive quotient degrees at the next charged grades

[Calculation](further_axes.py) · [Map bounds](dual_tests.py) · [Line test](LINE_AXES.md) · [Combined results](COMBINED.md)

These **conditional** equations use a stronger lifting hypothesis on the same Hilbert polynomial. It is described below. The extension bound alone cannot prove the signed lifting assertion. Omit these equations with `--without-further-axes` when running the combined calculation. The [optional GV step](GV_RECURSION.md) only evaluates curve factors.

| Threefold | Earlier endpoints tested | New equations | Numerical without GV | Numerical with GV | Still symbolic with GV |
|---|---:|---:|---:|---:|---:|
| [X5](../../../data/X5/modular/further_axes_gv_polar.csv) | 24 | 42 | 5 | 36 | 6 |
| [X6](../../../data/X6/modular/further_axes_gv_polar.csv) | 12 | 18 | 0 | 18 | 0 |
| [X8](../../../data/X8/modular/further_axes_gv_polar.csv) | 8 | 11 | 0 | 11 | 0 |

| Rank | X5 equations / numerical with GV | X6 | X8 |
|---:|---:|---:|---:|
| 7 | 6 / 6 | 3 / 3 | 0 / 0 |
| 8 | 3 / 3 | 0 / 0 | 0 / 0 |
| 9 | 23 / 20 | 11 / 11 | 6 / 6 |
| 10 | 10 / 7 | 4 / 4 | 5 / 5 |

The five [new geometric numbers on X5](../../../data/X5/modular/further_axes_polar.csv) have $(r,d,j)=(9,22,58\text{–}60)$ and $(10,24,69\text{–}70)$. Proper divisor terms vanish on all the new positions. No wall-crossing formula is used.

## Extension test

Use the [primitive obstruction notation](LINE_AXES.md#primitive-obstruction) with degree $A$ and allowance $\lambda$. Keep its strict exclusion of a semistable middle term. For every integral $1\le b<A/2$ compute the unused allowance

$$
 \delta_b=S_1(A\bmod k)+\lambda-S_1(b\bmod k)-S_1((A-b)\bmod k)-b(A-b)/k .
$$

After the previous exclusions fail, require a nonempty feasible set and $\max\{b:\delta_b\ge0\}\le m$. Here $m$ counts additional pairs in the presentation and is at most three in this test. All possibilities are retained, including nonzero allowance and finite defects. The maximum unused allowances are 4, 3 and 2 respectively. The [X5](../../../data/X5/modular/further_axes_lifts.csv), [X6](../../../data/X6/modular/further_axes_lifts.csv) and [X8](../../../data/X8/modular/further_axes_lifts.csv) tables show the entire feasible lists for each new obstruction. The older ground-line case is recorded separately in `further_axes_tests.csv`.

The geometric motivation is a positive primitive quotient receiving a nonzero section from the unit. Away from points its divisorial excess has degree $b$. Passing to the ideal of this excess gives the candidate lift. **The extra hypothesis** is that each such obstruction, including failure of evaluation on a finite quotient, is removed by the indicated ideal or its dual in the signed incidence. We require recovery with the stated weights over the defects, singular and multiple divisors, and agreement when different sections or quotients yield the same ideal presentation. No factor counting the number of feasible $b$ is introduced. The test would be insufficient if an obstruction not captured by those charts contributed to the integral.

## Which summands are used

Put $h=\lceil (r-1)(kr-2d)/(2r)\rceil-1$ and $D=kr-d$. At level $1\le a\le m$ add each of the following triples $(q,t,v)$ to the [two original orientations](DUAL.md).

$$
 (d,h+a,a-1),\qquad(D,a,h+a).
$$

For the ordinary smaller ideal of degree $h+a$, transfer to the other orientation with precedence for a residual degree at most $a-1$. In the reverse assignment the smaller degree $a$ loses the locus with residual at most $h+a$. These are the same strict and weak comparisons as at [level one](LINE_AXES.md#assigning-the-two-additional-pairs). Remaining auxiliary choices require a forced return with residual at most $m$ or $h+m$, or an independent exclusion. The positive width, uniqueness, pole, support and hyperplane-flag tests apply at every retained level.

Each triple contributes the signed two-ideal expression with the degree-$(q+t)$ factor reduced by the hyperplane flags through residual $v$. All terms are recorded even when zero. On [X8](../../../data/X8/modular/further_axes_gv_pairs.csv) the second ordinary summand contributes $-1\,451\,520$ at $(9,6,34)$ and $-391\,104$ at $(9,8,29)$ after the GV substitution. The code checks that each extra level vanishes at all previously accepted losses where it was absent. At the old endpoint the entire expression also has to agree as a polynomial, before and after substitution.

## Files

`further_axes_sectors.csv` records each interval and the first failures attempted, up to the tested depth. The `first_layers` column of the polar tables gives the number of levels used in the first successful test. The `layers` column gives the final depth checked over the whole interval. Of the 71 equations, 42, 26 and 3 first pass at depths one, two and three. Rows marked `check` are excluded from the new counts.

Run from `code/python/msw_modular` after the original line calculation.

```sh
python -B further_axes.py --gv
python -B combined.py --without-third-equal --without-quotients --without-graph-mark --gv --verify
python -B combined.py --without-third-equal --without-quotients --without-graph-mark --without-further-axes --gv --verify --dest earlier
```
