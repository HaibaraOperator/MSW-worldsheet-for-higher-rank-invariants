# The degree-six charge on X5 at rank three

[Program](six_prefix.py) · [Checks](index_check.py) · [Growth bounds](PREFIX_CUTS.md) · [Equal widths at degree three](THIRD_EQUAL.md) · [Combined tables](COMBINED.md)

| $r,d,j$ | $q$ power | $\Omega=\bar\Omega$ | Rank-three inputs left | Exact family |
|---|---|---:|---:|---|
| $(3,6,8)$ | $-147/40$ | [28,126,285,594,375](../../../data/X5/modular/six_prefix.csv) | 23 | [Geometry](../../../data/X5/modular/modular_form_r3_combined.csv) · [With GV](../../../data/X5/modular/modular_form_r3_combined_gv.csv) |

This conditional index uses the earlier geometric curve factors. It needs no GV recursion or wall crossing. We use the [two signed incidence hypotheses](CUBIC_LIFTS.md#geometric-scope), including the matching on the equal-width locus and the corrected [degree-six factor](SIX_CONTACT.md). The growth tests concern the absence of a further section-free contribution. They do not establish the signed local weights. Use `--without-six-prefix` to return to the preceding system.

## A two-block exclusion

As in [the projection calculation](PREFIX_CUTS.md#a-whole-prefix-of-the-plane-filtration), project the CM hull to the plane. Of the [45 lists](../../../data/X5/modular/six_prefix_profiles.csv) surviving the first no-section condition, 27 force an opposite section. For the other 18 use the saturated initial blocks of the plane filtration and, when necessary, those of the dual twisted by minus six. In the [prefix file](../../../data/X5/modular/six_prefix_prefix.csv) fifteen use the first forward block, two use the first dual block and one needs two dual blocks.

In that last case, trial five, the original ranks and degrees are
$$
 (4,-4),(4,-8),(2,-6),(3,-12),(2,-9).
$$
On the dual side take $(2,-3),(3,-6)$ together. The starting space has rank five, degree minus nine and minimum slope minus two. The two possible [growth vectors](../../../data/X5/modular/six_prefix_growth.csv) are $(5,2,3,2,2,1,0)$ and $(5,2,3,3,2,0,0)$.

For clarity, let $A$ be the starting space over the generic plane point, and $B,C$ the next two layers of dimensions two and three. The map $B\oplus B\to C$ given by the two extra coordinates is onto. Commutativity puts the pair of maps $A\to B$, with a sign and interchange, in its one-dimensional kernel. Their combined image in $B$ spans $B$. Thus the maps have a common linear functional with two independent image vectors. On its kernel the two coordinates preserve $A$ and commutativity, projected again to $B$, shows that they preserve the kernel itself. Its dimension four cannot be the generic plane rank of a pure submodule, which must be divisible by five. The checker independently enumerates all 21 growth vectors across the 18 lists.

## Equal widths

Put $D=15-6=9$, $i=3$, $U=19$ and $B_n(l)$ for the normalized curve factors. The cutoff is zero, with equality at the pair $(1,7)$. Both inequalities of the ordinary test are strict at $(0,6)$ and become equalities at $(1,7)$. The subcurve bound $2P_b<3b$ holds through $b=9$. Let $H_x$ denote the degree-nine [plane sum](BOUNDARY.md) through residual $x$. Through loss two the entire opposite term vanishes. At loss three both widths are 16, and
$$
 H_1-H_0=-B_1(0)B_7(0)=-14\,012\,750\,000 .
$$

| [Cutoff](../../../data/X5/modular/six_prefix_checks.csv) | Ordinary | Opposite $16(B_9(3)-H_x)$ | Sum |
|---:|---:|---:|---:|
| 0 | 28,350,535,134,375 | −224,249,540,000 | 28,126,285,594,375 |
| 1 | 28,126,331,134,375 | −45,540,000 | 28,126,285,594,375 |

The program also recovers grades five to seven. In both branches the new [cover contributions](../../../data/X5/modular/six_prefix_changes.csv) at $(6,3,50)$ and $(9,18,159)$ are the new index divided by four and nine, respectively. The higher primitive indices remain free.

## Checks

At this step substitution for $u_{6,8}$ gives exactly the 2,569 terms of the new rank-three expression in each branch. Both families agree on 8,008 folded coefficients through grade 1,000. With later steps disabled the calculation can be repeated in `code/python/msw_modular`.

```sh
python -B six_prefix.py
python -B combined.py --k 5 --gv --verify --without-six-prefix --dest before
python -B combined.py --k 5 --gv --verify --dest after
python -B index_check.py six_prefix --before before --after after
python -B read_cubic_lifts.py X5 --mode combined --check-and-export-form rebuilt/X5
python -B read_cubic_lifts.py X5 --mode combined_gv --check-and-export-form rebuilt/X5
python -B equal_cubic.py X5
python -B low/check_combined.py --grade 42
```

With both sets of expressions saved next to their respective tables, add `--forms` to the index check to compare the homogeneous coefficients by exact substitution.
