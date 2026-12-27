# Neutral slices before the first positive quadric residual

[Calculation](neutral_cuts.py) · [Combined data](COMBINED.md) · [Neutral section model](NEUTRAL_FRAMES.md) · [Earlier charged tests](FILTERED_AXES.md) · [Optional GV inputs](GV_RECURSION.md)

The extension gives 13 new conditional equations for $d=0$ and removes three shared curve inputs on X5. Each of the 13 equations still involves curve factors after the geometric calculation. The optional GV series fixes all of them. All prior numerical results and their multicover terms are unchanged. No wall-crossing formula is used.

| Model | Rank | Added grades $j$ | First grade with positive residual |
|---|---:|---|---:|
| X5 | 6 | 32–34 | 35 |
| X5 | 7 | 49 | 50 |
| X5 | 8 | 65 | 66 |
| X5 | 9 | 84–85 | 86 |
| X5 | 10 | 104–106 | 107 |
| X6 | 10 | 64–66 | 67 |

The [X8 range](../../../data/X8/modular/neutral_limits.csv) already reaches the positive residual threshold at ranks six through ten. The present argument adds no grade there. At the threshold the old second presentation alone is insufficient to justify another value.

| Model | Range | Map tests | Projected profiles | Splits | Quadric terms | Geometry | With GV |
|---|---|---|---|---|---|---|---|
| X5 | [Limits](../../../data/X5/modular/neutral_cuts_limits.csv) | [Signatures](../../../data/X5/modular/neutral_cuts_tests.csv) | [Bounds](../../../data/X5/modular/neutral_cuts_profiles.csv) | [Tests](../../../data/X5/modular/neutral_cuts_splits.csv) | [Sections](../../../data/X5/modular/neutral_cuts_sections.csv) | [Poles](../../../data/X5/modular/neutral_cuts_polar.csv) · [Terms](../../../data/X5/modular/neutral_cuts_terms.csv) | [Numbers](../../../data/X5/modular/neutral_cuts_gv_polar.csv) |
| X6 | [Limits](../../../data/X6/modular/neutral_cuts_limits.csv) | [Signatures](../../../data/X6/modular/neutral_cuts_tests.csv) | [Bounds](../../../data/X6/modular/neutral_cuts_profiles.csv) | [Tests](../../../data/X6/modular/neutral_cuts_splits.csv) | [Sections](../../../data/X6/modular/neutral_cuts_sections.csv) | [Poles](../../../data/X6/modular/neutral_cuts_polar.csv) · [Terms](../../../data/X6/modular/neutral_cuts_terms.csv) | [Numbers](../../../data/X6/modular/neutral_cuts_gv_polar.csv) |

## Equal degrees

Retain the [neutral signs and widths](NEUTRAL_FRAMES.md#ordinary-part-and-map-test), the two orientations and their assumptions about sheaf duality, the common locus, singular supports and finite defects. Put $H=k(r-1)/2$ and $h=\lceil H\rceil-1$. For a full pair at $x=y>h$, the sum of its losses is bounded by $b=j-rx+2P_x$. At least one of the two losses is at most $\lfloor b/2\rfloor$. The earlier test calls for a hyperplane containing that curve.

Instead check for a hyperplane leaving residual $z\le x-h-1$. Its cut has degree at least $\lceil H\rceil$. After interchanging the neutral sides if necessary, the [positive slice inequality](CHARGED.md) applies. The interchange at the level of signed weights is the same hypothesis as for the earlier neutral test. In all 13 additional uses of this bound the required residual is only one. These cases have `type=either_slice` in the signature tables. For instance on X6 at $(10,0,66)$ the troublesome pair has degree 19 on both sides, cost 54, and total budget 12. A curve of loss at most six has a cut of degree at least 18, above the bound $27/2$.

For the second presentation put $n=kr$ and $f=P_n-U(n)$, where $U$ is the [quadric ceiling](QUADRIC_LINE.md). We require
$$
 j < \min_{1\le x<(n-2k)/2}\bigl(P_n-U(n-x)-P_x-2x\bigr).
$$
Check the Hilbert tail, the hyperplane reverse estimates below $f$, the [two-plane split bounds](NEAR_QUADRIC.md) and the [projected section bounds](projection_height.py). The surviving second presentation is exactly the earlier fixed quadric sum at zero residual. For each enlarged sector the entire preceding endpoint is checked in both branches.

## A rank-five invariant kernel on the plane

The exceptional test is the first quartic on X5 at $n=30$, $j=34$ and $p_a-1\ge71$. Use the finite projection and the semistability hypotheses of the [commuting operator test](COMMUTING.md). The projected dual has rank 20 and slope $30/20-7/2=-2$. In the semistable surface case every invariant subsheaf has slope at most $-2$.

The six remaining plane profiles have first Harder–Narasimhan term $E$ of rank six and slope zero, followed by $G$ of rank three and slope $-1$. The [unpruned growth test](../../../data/X5/modular/neutral_cuts_kernels.csv) gives seven possibilities across these six profiles. The first three layer dimensions are always $(6,2,3)$. The possible complete lists are $(6,2,3,3,3,2,1,0)$ and $(6,2,3,4,3,2,0,0)$.

Let $V,W$ be the two subsequent generic layers of dimensions two and three. The two coordinates induce $U,T:E\to V$ and $U',T':V\to W$ at the generic point. The surjection $[U',T']:V^2\to W$ has a one-dimensional kernel containing the nonzero image of $(T,-U)$. Therefore $U$ and $T$ are independent vectors of $V$ times a common functional $\ell$. The kernel of $\ell$ is invariant under both coordinates. Indeed, for $e$ in that kernel both coordinate multiples lie in $E$. Projecting their commuting compositions to $V$ forces both multiples back into the kernel by independence.

Divisibility by five permits this invariant rank. To determine its slope, the two multiplication maps from $E$ into the quotient by $E$ twisted by one factor through $G(1)$, since the remaining slopes after twisting are strictly negative. The common map $E\to G(1)^{\oplus2}$ has generic rank one. Both sides are semistable of slope zero, so its image has degree zero as both a quotient and a subsheaf. Its kernel has rank five and degree zero. This kernel is saturated in $E$, and $E$ is saturated in the projected bundle, so generic invariance extends over the plane by torsion-freeness of the quotient. Its slope zero contradicts the bound $-2$. This eliminates all six profiles.

The same argument gives [linear expressions for the three degree-30 curve factors](../../../data/X5/modular/neutral_cuts_height_terms.csv) at losses 32–34. Substituting them into the previously accepted equations changes 39 symbolic rows and eliminates three curve directions. Each [specialized value](../../../data/X5/modular/neutral_cuts_height_gv_terms.csv) agrees with the separate curve expansion, including at grade 34. This comparison only tests the weights under the stated assumptions.

## Reproduction

Run from `code/python/msw_modular` with the prior files installed. Omit `--gv` for geometry alone. The last command reproduces the coverage of 7,244 and 11,990 numerical positions before this extension.

```sh
python -B neutral_cuts.py --gv
python -B combined.py --gv --verify
python -B combined.py --gv --verify --without-ordinary-axes --without-neutral-cuts --dest earlier
```
