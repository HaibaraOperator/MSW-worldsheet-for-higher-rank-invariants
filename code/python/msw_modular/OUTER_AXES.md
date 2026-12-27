# Higher-degree curve tests at ranks nine and ten

[Combined data](COMBINED.md) · [Correction](TWIST.md) · [Generator](outer_axes.py) · [Verifier](verify_outer.py) · [Section tests](SECTION_AXES.md)

The calculation resumes at the first untested loss in each sector of the section calculation. Here $k=H^3$ is 5, 3 or 2. Some auxiliary curves exceed the earlier bound $13k$. The Euler estimates in this step are checked through $18k$. Only the original charges of the three hypersurfaces are being counted.

| Model | New rank 9 equations | New rank 10 equations | Numerical with GV at ranks 9 and 10 | Remaining equations with GV | Largest auxiliary degree in the new cuts |
|---|---:|---:|---:|---:|---:|
| [X5](../../../data/X5/modular/outer_axes_polar.csv) | 6 | 192 | 6 + 51 | 141 | 73 |
| [X6](../../../data/X6/modular/outer_axes_polar.csv) | 1 | 66 | 1 + 66 | 0 | 44 |
| [X8](../../../data/X8/modular/outer_axes_polar.csv) | 0 | 29 | 0 + 29 | 0 | 29 |

All 294 additions are equations in shared curve factors before the GV substitution. The 35 rows labelled `check` overlap the preceding computation and contribute no new equations. Every addition passes the [corrected negative-twist test](TWIST.md) under its stated assumptions. The calculation also retains the incidence, gluing, sign and section hypotheses used at smaller degrees.

## Extending the genus checks

Let $P(n)$ be the genus-minus-one ceiling at degree $n$. We use the [first-equation bounds](minimal_surface.py) and [Hilbert function estimates](lift.py). Given the earlier checks up to $13k$, proceed in order of increasing $n$. For first equation degree $a$ between two and nine, take the smaller of the Hilbert upper bound and the larger of the semistable and unstable ceilings. The semistable ceiling is
$$
 \left\lfloor \frac{an}{2}+\frac{n^2}{2ka}-E(k,a,n)\right\rfloor .
$$
The unstable bound maximizes $F(x,b)+(a-b)x+F(n-x,a-b)$ over $1\le b<a$ and
$1\le x<bn/a-kb(a-b)/2$. Here $F$ is the first-equation bound at a smaller degree. For $a\ge10$ use the Hilbert tail starting at ten, $9n-m_9+\mathrm{tail}(k,n,10,n)$. Every one of the 400 recorded bounds for degrees two through nine and every tail is strictly below $P(n)$. The hyperplane case uses the primitive pencil bound. These are upper estimates, with no new curve counts inferred from genus alone.

## Files and order of operations

The search writes `outer_axes_genus.csv` for the checks above and `outer_axes_degrees.csv` for 1,120 auxiliary degree pairs. These pairs describe the **proposal** search, which uses the older loss convention for comparison. Its budget is too small for charged negative twists. The decision to use each proposal is made by recalculating the twisted Euler characteristic and all admissible maps in [the audit](twist_audit.py). Reading the `budget` column by itself would omit relevant cases.

The `*_sectors.csv` files record endpoints and stopping reasons. The `*_sections.csv`, `*_choices.csv`, `*_tests.csv` and `*_chern.csv` tables record the proposal tests. The `*_pairs.csv`, `*_cuts.csv` and `*_terms.csv` tables give the corresponding equations. In `*_gv_polar.csv` the allowed GV curve inputs have been substituted where available. Use `combined_polar.csv` or `combined_gv_polar.csv` for the final classifications and covers.

Run in this directory with the existing lower-order tables. The first two commands use geometry alone. The GV option requires the previously calculated curve factors. Finish with the [audit and rebuild commands](TWIST.md#reproduction).

```sh
python -B outer_axes.py
python -B verify_outer.py
python -B outer_axes.py --gv
```
