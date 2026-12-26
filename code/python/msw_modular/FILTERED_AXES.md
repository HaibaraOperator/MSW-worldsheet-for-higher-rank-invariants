# Chern bounds and projected hyperplane cuts

[Combined coverage](COMBINED.md) · [Generator](filtered_axes.py) · [Independent arithmetic check](verify_filtered.py) · [Earlier forced cuts](FORCED_AXES.md) · [Original map test](../fixed_msw/CALCULATION.md#fixed-charge-map-test)

This step gives **18 conditional equations**, with one numerical value from geometry and all 18 numerical after the [optional GV substitution](GV_RECURSION.md). It retains the [restriction and signed assignment assumptions](RESTRICTION_AXES.md), including the treatment of finite defects. On X6 the zero-correction Chern bound remains an [additional hypothesis](LIFT.md). All exclusions are made at a single fixed polynomial. No wall-crossing formula enters.

| Model | Rank | New positions $(d,j)$ | Numerical from geometry | With GV |
|---|---:|---|---:|---:|
| X5 | 4 | $(9,12)$ | 1 | 1 |
| X5 | 5 | $(2,23),(3,22),(4,22),(5,22),(7,21)$ | 0 | 5 |
| X5 | 7 | $(3,50),(4,50\text{–}51),(5,48\text{–}50),(6,48\text{–}49),(7,48\text{–}49)$ | 0 | 10 |
| X6 | 5 | $(2,14)$ | 0 | 1 |
| X6 | 7 | $(4,31)$ | 0 | 1 |

The same tests gave no new equations on X8. On X5 at $(4,9,12)$ the ordinary and complementary contributions are $353295796318500$ and $284386561875$. Their sum gives $\Omega_{4,9}[12]=353580182880375$ at $q^{-1157/120}$. This fixes the cover at $(8,18,104)$ to one quarter of that integer. The six new rank-five values also give six rank-ten cover terms in the GV branch. The primitive indices at these higher positions are still inputs.

## Full-image rank-two maps

Use the [map notation and filtration bounds](../fixed_msw/CALCULATION.md#fixed-charge-map-test) at $\gamma=0$. For a rank-two map without positive torsion and with full image, the two sides have $(n,a)=(2,a_0)$ and $(-2,r-a_0)$. Their absolute centered tilt numerators, divided by $k$, have the common value
$$
 p=(L-x)/k=(R-y)/k,\qquad x,y\in\mathbb Z_{\ge0}.
$$
For each feasible pair, maximize the Euler characteristic of each side over all its allowed factors. Compare their sum with $m_r-rd+P_d-i$. The test excludes a map only if every sum falls strictly below the target or a side is impossible.

The [first calculation](../fixed_msw/filtration.py) maximizes the expanded integer upper bounds recursively. The [second](verify_filtered.py) enumerates positive denominators in units of $1/\operatorname{den}(\beta)$, with $\beta=-r/2+d/(kr)$. For a factor of rank $n$, first class $aH$, and $h=H\operatorname{ch}_2$, use
$$
 X=a-\beta n,\quad W=h-k\beta a+k\beta^2 n/2,\quad
 u=\varepsilon(W/k-q_* n/2),\quad \Delta=k^2a^2-2knh .
$$
We require $0<X$, $0\le u\le p$ and $\Delta\ge0$, which also imply $q_* n^2-2p|n|\le X^2$. With the sign $\varepsilon$ of the side fixed, the upper bound before taking the integer floor is
$$
 \frac{q_*\Delta+4W^2}{6kX}+\beta h-\frac{k\beta^2a}{2}
 +\frac{k\beta^3 n}{6}+\frac{c_2(X_{\rm CY})\cdot H}{12}a .
$$
Add factors in order of increasing total denominator, retaining the best integral sum at each total denominator, rank and numerator. These determine the total first class. Both calculations give the following bounds. The inequality is strict by one in each case.

| Model | $(r,d,j)$ | $a_0$ | $(x,y)$ | Positive | Negative | Required sum |
|---|---|---:|---|---:|---:|---:|
| X5 | $(4,9,12)$ | −1 | $(1,0)$ | −2 | 43 | 42 |
| X5 | $(5,2,23)$ | −2 | $(6,0)$ | 1 | 95 | 97 |
| X5 | $(5,3,22)$ | −2 | $(5,0)$ | −1 | 95 | 95 |
| X5 | $(5,4,22)$ | −2 | $(4,0)$ | −3 | 95 | 93 |
| X5 | $(5,5,22)$ | −2 | $(3,0)$ | −5 | 95 | 91 |
| X5 | $(5,7,21)$ | −2 | $(1,0)$ | −9 | 95 | 87 |
| X6 | $(5,2,14)$ | −2 | $(3,0)$ | −3 | 63 | 61 |

For example, on X6 the two ceilings are $-1516/615$ and $39073/612$. Taking each floor separately gives $-3+63=60$. The resulting equation gives $\Omega_{5,2}[14]=14003005943416546637460$ with GV at $q^{-1229/120}$.

## Projected curves

At rank seven the earlier [forced-cut test](FORCED_AXES.md) can stop because a curve on a minimal surface of degree five appears to attain the target. Keep the strict quadric bound and apply the [projected profile test](projection_height.py) through degree ten, together with the tail bound beyond ten. All 13 refined checks exclude the degree-five case using the split bound and the first twist. They require neither the optional commutation test nor a free curve value. In `filtered_axes_cuts.csv` the `upper` column for such a check is the resulting integral upper bound `target − 1`. The `projection` table gives the prior bound and the split maximum. The reverse restrictions, widths, comparisons with assigned factors, and checks of all 13 previous endpoints remain in force.

| Model | Rank-two arithmetic | Projection | Map tests | Geometry | With GV |
|---|---|---|---|---|---|
| X5 | [Maps](../../../data/X5/modular/filtered_axes_chern.csv) · [Factors](../../../data/X5/modular/filtered_axes_bounds.csv) | [Profiles](../../../data/X5/modular/filtered_axes_projection.csv) · [Cuts](../../../data/X5/modular/filtered_axes_cuts.csv) | [Sectors](../../../data/X5/modular/filtered_axes_sectors.csv) · [Tests](../../../data/X5/modular/filtered_axes_tests.csv) · [Degrees](../../../data/X5/modular/filtered_axes_choices.csv) | [Poles](../../../data/X5/modular/filtered_axes_polar.csv) · [Pairs](../../../data/X5/modular/filtered_axes_pairs.csv) · [Terms](../../../data/X5/modular/filtered_axes_terms.csv) | [Poles](../../../data/X5/modular/filtered_axes_gv_polar.csv) · [Pairs](../../../data/X5/modular/filtered_axes_gv_pairs.csv) |
| X6 | [Maps](../../../data/X6/modular/filtered_axes_chern.csv) · [Factors](../../../data/X6/modular/filtered_axes_bounds.csv) | [Profiles](../../../data/X6/modular/filtered_axes_projection.csv) · [Cuts](../../../data/X6/modular/filtered_axes_cuts.csv) | [Sectors](../../../data/X6/modular/filtered_axes_sectors.csv) · [Tests](../../../data/X6/modular/filtered_axes_tests.csv) · [Degrees](../../../data/X6/modular/filtered_axes_choices.csv) | [Poles](../../../data/X6/modular/filtered_axes_polar.csv) · [Pairs](../../../data/X6/modular/filtered_axes_pairs.csv) · [Terms](../../../data/X6/modular/filtered_axes_terms.csv) | [Poles](../../../data/X6/modular/filtered_axes_gv_polar.csv) · [Pairs](../../../data/X6/modular/filtered_axes_gv_pairs.csv) |

## Reproduction

Run with the prior tables in place from `code/python/msw_modular`. Omit `--gv` for the geometric step alone. The last command returns to 7,243 and 11,972 numerical positions.

```sh
python -B filtered_axes.py --gv
python -B verify_filtered.py
python -B combined.py --gv --verify --without-neutral-cuts
python -B combined.py --gv --verify --without-neutral-cuts --without-filtered-axes --dest earlier
```
