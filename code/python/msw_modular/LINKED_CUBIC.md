# Residual curves in two cubic sections

[Combined tables](COMBINED.md) · [Support bounds](PREFIX_CUTS.md) · [Pencil calculation](linked_cubic.py) · [Independent checks](prefix_check.py)

This step tests $n=9k-u$ with $1\le u\le k=H^3$. It gives nine geometric curve equations. Four of their numerical specializations are new on X5. All five with existing curve series on X6 and X8 agree, including the signs. They can share input coefficients. The **signed count on the boundary is conditional**.

| Model | Degree (loss) | Cubic links and plane terms | Without GV | With GV | Effect on polar coefficients |
|---|---|---|---|---|---|
| X8 | 16 (28), 17 (32) | [Weights](../../../data/X8/modular/linked_cubic_adjustments.csv) | [Equations](../../../data/X8/modular/linked_cubic.csv) | [2 checks](../../../data/X8/modular/linked_cubic_checks.csv) | [17 geometric polynomials](../../../data/X8/modular/linked_cubic_changes.csv) |
| X6 | 24 (42), 25 (46), 26 (50) | [Weights](../../../data/X6/modular/linked_cubic_adjustments.csv) | [Equations](../../../data/X6/modular/linked_cubic.csv) | [3 checks](../../../data/X6/modular/linked_cubic_checks.csv) | [20 geometric polynomials](../../../data/X6/modular/linked_cubic_changes.csv) |
| X5 | 40 (70), 41 (74), 42 (78), 44 (86) | [Weights](../../../data/X5/modular/linked_cubic_adjustments.csv) | [Equations](../../../data/X5/modular/linked_cubic.csv) | [4 values](../../../data/X5/modular/linked_cubic_gv.csv) | [32 geometric polynomials, 29 polynomials and 3 new indices with GV](../../../data/X5/modular/linked_cubic_changes.csv) |

At X5 degree 43, loss 82, the [first quartic test](../../../data/X5/modular/linked_cubic_height.csv) does not close. Its first possible quadric residual is nine. The release contains no equation there. The tests below use only the displayed interval of $u$. In particular, trying to extrapolate the two terms without further analysis to X8 degree 15, loss 24 leaves a discrepancy of $-7\,966\,080$ (series minus trial). That trial is excluded. The [further computation](RESIDUAL_PENCILS.md) treats the two orientations at the same slope and accounts for the difference.

## Geometric inputs

Start at the semistable cubic bound $v=P_n-i=27k-6u+P_u$. Keep the [hyperplane and short quadric rule](QUADRIC_CUTS.md), including ordered flags. For each accepted position the first remaining possible quadric residual is $q=2k$. The inequalities rule out a first equation of degree at least four. The two following contributions remain.

* The [unstable split test](../../../data/X5/modular/linked_cubic_splits.csv) leaves a plane quotient over a kernel on a quadric, with kernel curve degree $4k$. Both genus bounds must be equalities, $8k+4k+P_{n-4k}=v$. A further unstable split would have a plane residual below $2k$. The ground-unit calculation on the quadric gives a pencil of quadrics. The restored contribution is $W(n,4k,0)\binom{m_2}{2}$ with the same signed width as in the [short flags](QUADRIC_CUTS.md). The program checks the pencil multiplicity also by subtracting the plane terms from $B_{4k}(2k)$ in geometry.
* For a semistable cubic $S$, use the ground section of $I_{C/S}(3)$ at charge $u$ under the [filtered projection and lift hypotheses](../fixed_msw/CALCULATION.md#filtered-projection-for-small-ranks). A proper-image section would require $u/3\ge k/2$. The full section links $C$ to a residual $U$ of degree $u$ and genus minus one $P_u$ in a complete intersection of two cubics. Indeed $I_{C/S}(3)\simeq I_{U/S}^\vee$, and the linked Hilbert polynomials give $v-P_u=3(n-u)$. The ground section is unique up to scale by the [unit test](QUADRIC_CUTS.md#extra-section-bounds-on-the-quintic) since $2P_j<3j$ for $1\le j\le u$. Thus the proper link determines a pencil. On this open locus neither a plane nor a quadric can contain the large required cut, by intersection with a member avoiding the components of that surface.

Write $m_b=h^0(X,bH)$. Assume the ground curves impose $3u-P_u$ independent conditions on cubics. The compact fibre over $U$ is the Grassmannian of two-dimensional subspaces of a space of dimension $h=m_3-3u+P_u$. Its dimension is even, giving the candidate $B_u(0)\binom{h}{2}$. We assume that both pencil terms restore their omitted strata with these signed multiplicities, with no further excess on shared components, singular curves or coinciding supports after counting earlier flags. These are the additional inputs to the count. The support argument and the Euler characteristic of the compact parameter space do not establish the virtual signs on the omitted loci.

| X5 degree | $u$ | $h$ | Cubic link | Plane on a quadric pencil | Added to the curve count |
|---:|---:|---:|---:|---:|---:|
| 40 | 5 | 25 | 3,000 | 7,875 | 10,875 |
| 41 | 4 | 25 | 2,587,500 | 15,395,625 | 17,983,125 |
| 42 | 3 | 26 | 198,006,250 | 2,558,850,000 | 2,756,856,250 |
| 44 | 1 | 31 | 1,336,875 | 26,263,125 | 27,600,000 |

## The last quartic profile in degree 42

The [whole-prefix test](PREFIX_CUTS.md) verifies [617 further exclusions](../../../data/X5/modular/linked_cubic_prefix.csv) and [1,159 vectors](../../../data/X5/modular/linked_cubic_growth.csv). One more list at degree 42 needs an extra argument. Its first two blocks have rank and degree $(3,3),(4,0)$. The [seven possible vectors](../../../data/X5/modular/linked_cubic_line.csv) include five with an impossible invariant rank. The other two begin with $(3,3,4)$ and sum to 20.

Let $E$ be the rank-three first term of slope one. The two coordinate maps from $E$ to the next layer have combined rank two by the same commutation argument as for consecutive layers of sizes three and four. The kernel is saturated of rank one. The direct sum of the two ambient quotients twisted by one has maximum slope one. Hence the image has degree at most two. Semistability of $E$ gives the opposite bound. This kernel is a line bundle of degree one, since it is saturated in a plane bundle.

It gives a section of $D(-1)$ and its two linear multiples in the other coordinates stay in $E$ over the generic plane point. By the [section test](../../../data/X5/modular/linked_cubic_sections.csv), a full-image section is impossible. Its image divisor has degree two or three. Over the generic plane point the unit on that divisor and its two linear multiples are independent. The defining binary complete intersection has degrees at least two and has no linear relation. They therefore span $E$. Its generated module must have rank 10 or 15, contradicting the required rank 20.

## Effect and checks

The three new numerical X5 entries with GV are at rank ten, $(d,j)=(8,110),(9,108),(10,106)$. The [full series](../../../data/X5/modular/gv_linked_terms.csv) and [connected coefficients](../../../data/X5/modular/gv_linked_connected.csv) retain [225 unknown inputs](../../../data/X5/modular/gv_linked_seeds.csv) through degree 44. Only 65 curve directions still enter the polar system at this stage. The logarithmic derivative and Euler product agree at all 9,720 tested coefficients for three assignments. All preceding expressions specialize correctly. No wall-crossing formula enters either branch.

```sh
python -B linked_cubic.py --gv
python -B gv_upper.py --k 5 --linked-cubic
python -B combined.py --gv --verify --without-linked-cubic --dest before
python -B combined.py --gv --verify --dest after
python -B prefix_check.py --stem linked_cubic --k 2 3 5 --before before --after after
```

Omit `--gv` from the first command for the geometry alone. When reproducing a historical step, apply the same switches for later calculations on both sides.
