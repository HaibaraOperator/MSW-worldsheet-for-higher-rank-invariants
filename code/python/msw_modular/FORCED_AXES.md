# Extra presentations with a forced hyperplane cut

[Code](forced_axes.py) · [Restriction test](RESTRICTION_AXES.md) · [Assignment of orientations](FURTHER_AXES.md#which-summands-are-used) · [Combined coverage](COMBINED.md)

These 51 additional equations use the signed lifting, overlap and restoration hypotheses of the restriction calculation. The new test excludes a summand when **all** curves in its budget have already been assigned to the other presentation. No GV input enters the exclusion. The optional [GV series](GV_RECURSION.md) evaluates curve factors afterwards. Both steps exclude wall-crossing formulas.

| Model | Sectors | New equations | Without GV, numerical | With GV, before further curve reductions | With GV, combined | Still symbolic |
|---|---:|---:|---:|---:|---:|---:|
| [X5](../../../data/X5/modular/forced_axes_sectors.csv) | 15 | 28 | 0 | 7 | 15 | 13 |
| [X6](../../../data/X6/modular/forced_axes_sectors.csv) | 11 | 17 | 0 | 15 | 16 | 1 |
| [X8](../../../data/X8/modular/forced_axes_sectors.csv) | 4 | 6 | 0 | 6 | 6 | 0 |

The combined counts include the [two-plane reduction](NEAR_QUADRIC.md) and the [residual line](QUADRIC_LINE.md). The corresponding substitutions can change the `source` column in `combined_gv_polar.csv`. Join on $(r,d,j)$ and omit `status=check` from the new tables.

| Rank | X5 numerical with GV / new | X6 | X8 |
|---:|---:|---:|---:|
| 7 | 4/4 | 5/5 | 2/2 |
| 8 | 1/4 | 1/1 | 0/0 |
| 9 | 5/14 | 8/8 | 4/4 |
| 10 | 5/6 | 2/3 | 0/0 |

At rank ten the new numerical positions $(d,j)$ are $(2,107),(2,108),(3,108),(4,108),(5,107)$ on X5 and $(2,67),(5,66)$ on X6. The same test gives equations at $(3,109)$ and $(3,67)$ respectively. None of the 51 new positions has a nonzero multicover term.

## Test before evaluating a summand

Keep the ordered triples $(q,x,v)$ and the charge loss $i$ of the [earlier assignment](LINE_AXES.md#assigning-the-two-additional-pairs). Put
$$
 n=q+x,\qquad b=i-rx-P_q+P_n+P_x .
$$
The large curve can have loss $0\le j\le b$. A negative $b$ gives no contribution. In the ordinary support test a curve with a cut of residual degree at most $v$ belongs to the other orientation. That test can stop when the nominal cutoff is too large to ensure uniqueness or when a support inequality fails on the full degree range.

For these failures choose an integer $0\le u\le v$ with $2u<n-k$. Require the [bound on curves avoiding that cut](minimal_surface.py) to satisfy
$$
 \operatorname{avoid\_any}(k,n,u)<P_n-b .
$$
Every admissible curve then has a cut of residual degree at most $u$. Two distinct such hyperplanes would have to share degree at least $n-2u>k$, exceeding the intersection degree. This argument only needs uniqueness at $u$. It makes no assertion about uniqueness of all cuts up to $v$. The whole locus is transferred under the signed presentation hypothesis. Its contribution in the tested orientation is zero. In particular, a missing value of $B_n(j)$ is **never** set to zero.

For each application the code checks [reverse restriction](surface_flags.py) at every lower loss, the ideal degree threshold and positivity of the flag widths. For a residual degree $a\le u$ with $f_a=P_n-P_a-P_{n-a}-a\le b$ the minimum width is $m_1+P_{n-a}-n-b+f_a$. Whenever the curve factor is already assigned, its entire polynomial must agree with the hyperplane flag sum through $u$. The bound also applies when that factor is unavailable. No assumption about the value of a missing GV invariant is needed. All nonempty orientations retain the original tests.

For example, the [X8 degree-four sector](../../../data/X8/modular/forced_axes_cuts.csv) at rank nine and loss 25 has a complementary pair with $n=18$, $b=29$ and $v=8$. The strict uniqueness inequality fails at eight. At $u=7$ the avoiding bound is 58, strictly below 61. All 30 assigned factors agree with the flag sum and the smallest flag width is 37.

## Checks and tables

The 346 cut records include previous endpoints re-evaluated at the new depth. There are 145 failures of uniqueness at the nominal cutoff and 201 failures of the support bound. Each of the 30 earlier endpoint polynomials is recovered in both branches. Each newly added orientation gives zero at all earlier losses where it was absent. The test also retains every feasible preimage degree. A degree list carries no multiplicity.

| Model | Cuts | Map bounds | Feasible preimages | Geometry | GV specialization |
|---|---|---|---|---|---|
| X5 | [241](../../../data/X5/modular/forced_axes_cuts.csv) · [GV checks](../../../data/X5/modular/forced_axes_gv_cuts.csv) | [2393](../../../data/X5/modular/forced_axes_tests.csv) | [324](../../../data/X5/modular/forced_axes_choices.csv) | [Poles](../../../data/X5/modular/forced_axes_polar.csv) · [Pairs](../../../data/X5/modular/forced_axes_pairs.csv) · [Terms](../../../data/X5/modular/forced_axes_terms.csv) | [Poles](../../../data/X5/modular/forced_axes_gv_polar.csv) · [Pairs](../../../data/X5/modular/forced_axes_gv_pairs.csv) · [Terms](../../../data/X5/modular/forced_axes_gv_terms.csv) |
| X6 | [83](../../../data/X6/modular/forced_axes_cuts.csv) · [GV checks](../../../data/X6/modular/forced_axes_gv_cuts.csv) | [946](../../../data/X6/modular/forced_axes_tests.csv) | [156](../../../data/X6/modular/forced_axes_choices.csv) | [Poles](../../../data/X6/modular/forced_axes_polar.csv) · [Pairs](../../../data/X6/modular/forced_axes_pairs.csv) · [Terms](../../../data/X6/modular/forced_axes_terms.csv) | [Poles](../../../data/X6/modular/forced_axes_gv_polar.csv) · [Pairs](../../../data/X6/modular/forced_axes_gv_pairs.csv) · [Terms](../../../data/X6/modular/forced_axes_gv_terms.csv) |
| X8 | [22](../../../data/X8/modular/forced_axes_cuts.csv) · [GV checks](../../../data/X8/modular/forced_axes_gv_cuts.csv) | [211](../../../data/X8/modular/forced_axes_tests.csv) | [17](../../../data/X8/modular/forced_axes_choices.csv) | [Poles](../../../data/X8/modular/forced_axes_polar.csv) · [Pairs](../../../data/X8/modular/forced_axes_pairs.csv) · [Terms](../../../data/X8/modular/forced_axes_terms.csv) | [Poles](../../../data/X8/modular/forced_axes_gv_polar.csv) · [Pairs](../../../data/X8/modular/forced_axes_gv_pairs.csv) |

In the cuts files, `cut` is $v$, `unique_cut` is $u$, `target` is $P_n-b$ and `upper` is the avoiding bound. The count `known` includes previously assigned curve polynomials. A zero means no comparison was available. In the pairs files `signed_width` is the signed incidence weight before the flag subtraction.

Run from `code/python/msw_modular` with the earlier tables installed.

```sh
python -B forced_axes.py --gv
python -B combined.py --gv --verify --without-neutral-cuts --without-filtered-axes --dest cuts
python -B combined.py --gv --verify --without-neutral-cuts --without-forced-axes --dest earlier
```

Omit `--gv` for geometry alone. The final command reproduces the 7,243 and 11,935 numerical positions of the preceding calculation.
