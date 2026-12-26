# Further polar equations from an unstable hyperplane restriction

[Calculation](restriction_axes.py) · [Map tests](dual_tests.py) · [Signed pairs](line_axes.py) · [Combined coverage](COMBINED.md) · [Earlier lift tests](FURTHER_AXES.md)

At the first remaining loss, a map with primitive surface torsion need not lift to a unit. There is a different possibility. If the torsion-free restriction to that hyperplane is unstable, its minimum quotient can give a map from an ideal of controlled degree. This supplies **332 conditional equations**. The rank-two bound and the new degree test are numerical. The use of these maps to count the same signed incidence requires the geometric assumptions below.

| Rank | X5 equations / numerical with GV | X6 | X8 |
|---:|---:|---:|---:|
| 5 | 1 / 1 | 0 / 0 | 0 / 0 |
| 6 | 6 / 6 | 0 / 0 | 0 / 0 |
| 7 | 21 / 21 | 9 / 9 | 3 / 3 |
| 8 | 55 / 54 | 18 / 18 | 8 / 8 |
| 9 | 66 / 62 | 20 / 20 | 3 / 3 |
| 10 | 105 / 86 | 16 / 16 | 1 / 1 |
| Total | 254 / 230 | 63 / 63 | 15 / 15 |

Without GV there are five new numbers on the quintic, all in rank ten and folded degree 24. The rest are polynomials in the shared curve factors. The [optional GV calculation](GV_RECURSION.md) leaves 24 new quintic equations symbolic. On the other two hypersurfaces it evaluates all the new equations. No wall-crossing formula enters.

| Threefold | New intervals | Test for each map | All feasible degrees | Geometry | With GV |
|---|---|---|---|---|---|
| X5 | [60](../../../data/X5/modular/restriction_axes_sectors.csv) | [Tests](../../../data/X5/modular/restriction_axes_tests.csv) | [7,501 choices](../../../data/X5/modular/restriction_axes_choices.csv) | [Results](../../../data/X5/modular/restriction_axes_polar.csv) · [Terms](../../../data/X5/modular/restriction_axes_terms.csv) | [Results](../../../data/X5/modular/restriction_axes_gv_polar.csv) · [Terms](../../../data/X5/modular/restriction_axes_gv_terms.csv) |
| X6 | [25](../../../data/X6/modular/restriction_axes_sectors.csv) | [Tests](../../../data/X6/modular/restriction_axes_tests.csv) | [586 choices](../../../data/X6/modular/restriction_axes_choices.csv) | [Results](../../../data/X6/modular/restriction_axes_polar.csv) · [Terms](../../../data/X6/modular/restriction_axes_terms.csv) | [Results](../../../data/X6/modular/restriction_axes_gv_polar.csv) |
| X8 | [10](../../../data/X8/modular/restriction_axes_sectors.csv) | [Tests](../../../data/X8/modular/restriction_axes_tests.csv) | [38 choices](../../../data/X8/modular/restriction_axes_choices.csv) | [Results](../../../data/X8/modular/restriction_axes_polar.csv) · [Terms](../../../data/X8/modular/restriction_axes_terms.csv) | [Results](../../../data/X8/modular/restriction_axes_gv_polar.csv) |

## Restriction and preimage

Use the [primitive restriction setup](BOUNDARY.md#surface-tests-and-negative-twists) on an integral hyperplane $S$. Keep the smaller degrees of a map in the original order $(x,y)$. For an ordinary kernel take $(X,Y,c)=(x,y,d)$. For a proper image use the reflected extension with $(X,Y,c)=(y,x,kr-d)$, with the same duality hypotheses as there. Write
$$
 \beta=-r/2+c/(kr),\quad p=(r-1)(kr-2c)/(2r)+Y,\quad D=kr-c+Y.
$$
The lower bound $M$ on the characteristic of the positive part $A$ is $\operatorname{support}(k,r,c)-i-m_{r-1}-P_Y+(r-1)Y$ at loss $i$. Here $\operatorname{support}(k,r,c)=m_r-rc+P_c$, $m_s=\chi(\mathcal O_X(s))$, and $P$ is the upper bound on genus minus one.

For $0\to T\to A\to I_X\to0$ with primitive torsion $T$ on $S$, write $K$ for the torsion-free part of the restriction. We use $I_X$ here to denote an ideal of curve degree $X$. For each possible residual degree $0\le b\le X$ set $u=D-b$. Then $H\operatorname{ch}_2(K)=-u$ and $\chi(K)\ge M+m_1-b-P_b$. The slope requires $b>D+2k\beta$ in the kernel case, with equality allowed in the reflected case. Require $u>k$ and exclude a semistable $K$ using
$$
 m_1+P_b+b+\operatorname{upper}(k,u)<M.
$$
Here `upper` is the [rank-two bound on a single hyperplane](hyperplane_rank2.py). The maximum left side minus $M$ is `semistable_slack`.

For each remaining possibility write the maximal piece as rank one with degree $-z$ on $S$, hence $H\operatorname{ch}_2=-k/2-z$. Test
$$
 X-b\le z<(u-k)/2,\qquad z+b>p,
$$
again allowing equality in the last inequality for the reflected case. Retain every such pair for which
$$
 m_1+P_b+b+\min(P_z,P_{z+b}-P_b-b)+P_{u-z}-(u-z)-M\ge0 .
$$
This is the [second characteristic bound](QUADRIC_FRAMES.md#a-second-bound-on-an-unstable-restriction). Its excess is `slack`.

The maximum piece maps nontrivially to the unit side by the slope bounds on $T$. Thus $T$ maps generically injectively to the minimum quotient $Q$ of $K$ and has no smaller-dimensional kernel by purity. The kernel $J$ of $A\to Q$ injects into $I_X$. It has rank one and trivial determinant. Indeed $A$ and $Q$ have the same first Chern class. The second characters of $A$ and $Q$ paired with $H$ are respectively $k/2-D$ and $k/2-u+z$. Hence the curve degree of $J$ is exactly $b+z$, including when there is a finite defect. The list of possible degrees is a bound on the map types. It gives no multiplicity factor in the invariant.

## Range, ties and the signed count

Put $H_0=(r-1)(kr-2d)/(2r)$ and $h=\lceil H_0\rceil-1$. For a calculation through $m$ extra levels require **all** ordinary replacements $x'=b+z$ to be at most $h+m$ and all reflected replacements $y'=b+z$ to be at most $m$. The program tries increasing levels up to 12, retaining at most eight in the published equations. All earlier pole, support, width, and other map tests are kept.

The inequalities in original coordinates are $x\le y+H_0<x'$ or $y\le x-H_0\le y'$. For a chain of these replacements changing orientation, $2(x+y)+[\text{kernel}]$ strictly increases even at a reflected tie. The program verifies this and the common bound $2(h+2m)+1$ for all 8,125 possibilities in 2,004 map types. For example at $(10,24,71)$ on X5 both $(b,z)=(0,2)$ and $(1,1)$ give degree two. This is one allowed degree for that map.

**Additional geometric hypothesis.** We require the preimage to give the fixed two-ideal presentation, or the corresponding proper map in the other orientation, with the stated signed weight after removing the common loci. This includes the case where the negative ideal maps trivially into the minimum quotient, the finite cokernel corrections, and singular or multiple supports. We also require the signed overlap and restoration assumptions of the [earlier pairs](LINE_AXES.md#assigning-the-two-additional-pairs) on the enlarged range. Bounded ascent of the degree in a chain of restriction replacements excludes a loop in that step. It does not prove that the local signed integrals agree, or that every sequence mixing different constructions is exhaustive.

The coefficients use the same signed convolutions as the [positive quotient test](FURTHER_AXES.md#which-summands-are-used). At level $a$ the two terms use $(d,h+a,a-1)$ and $(kr-d,a,h+a)$. The residual cutoffs give precedence to just one orientation. The `pairs` tables record these summands for each grade in [X5](../../../data/X5/modular/restriction_axes_gv_pairs.csv), [X6](../../../data/X6/modular/restriction_axes_gv_pairs.csv) and [X8](../../../data/X8/modular/restriction_axes_gv_pairs.csv). All extra levels beyond the previous endpoint have zero net contribution there and at each earlier loss. The code also checks the full polynomial at all 95 previous endpoints, both before and after GV substitution. Each new position has zero multicover.

## Reproduction

With the earlier tables in place, run from `code/python/msw_modular`.

```sh
python -B restriction_axes.py --gv
python -B combined.py --gv --verify --without-neutral-cuts
python -B combined.py --gv --verify --without-neutral-cuts --without-restriction-axes --without-near-quadric --without-quadric-line --dest earlier
```

Omit `--gv` for the geometric step alone. The final command recovers the previous coverage of 7,238 and 11,580 numerical positions.
