# X5 curve bounds from two successive plane cuts

[Combined result](COMBINED.md) · [Generator](near_quadric.py) · [Earlier bounds](CHARGED_HEIGHT.md) · [Rank-two sections](QUADRIC_FRAMES.md)

The extra test expresses 18 curve coefficients in terms of lower degrees. Thirteen of them occur in the combined polar equations through rank ten. All 34 affected polar positions still involve unknown curve factors in the geometric calculation. Substitution of the [separate GV series](GV_RECURSION.md) makes 18 positions numerical and leaves 16 polynomial.

| Curve degree $n$ | Extra losses $i$ of $B_n(i)$ | Used at ranks up to ten |
|---|---|---|
| 40 | 65 | 65 |
| 42 | 70 | 70 |
| 43 | 74, 75 | 74, 75 |
| 44 | 78–80 | 78, 79 |
| 45 | 85 | 85 |
| 47 | 88–91 | 88–91 |
| 48 | 94–96 | 94, 95 |
| 49 | 99–101 | none |

## Bounding a product of two linear forms

Use the hypotheses of the [minimal-equation argument](BOUNDARY.md#curves-meeting-a-hyperplane-in-large-degree). In particular take the pure residual sequence for a divisor cut, with the same bounds after removing finite torsion. Let $v=P_n-i$ be a lower bound for the genus minus one and $e=\lfloor(n-6)/2\rfloor$. Consider a curve outside the hyperplane flags, so multiplication by each linear form has residual degree greater than $e$. In this argument degree of an image means the sum of its generic lengths weighted by component degrees. Write $A_b(x,h)$ for the earlier upper bound at first equation degree $b$ and residual degrees strictly above $h$.

Suppose the first equation has degree at least three. A nonzero quadric has image of degree $t>0$ on the curve by purity and minimality. For $t\le e$, its pure quotient of degree $n-t$ requires a quadric. A linear equation there would leave residual at most $t$ on the whole curve. More generally each linear form has residual greater than $e-t$ on the quotient. The residual sequence, twisted by minus two on its image, gives
$$
 v\ \le\ P_t+2t+A_2(n-t,e-t).
$$
Finite torsion in the quotient can only lower this upper bound on the genus. Let $q$ be the first $t$ in $1,\ldots,e$ for which this inequality holds, using $e+1$ if none works. Every quadric has residual at least $q$. No monotonicity of the bound is required.

In the unstable split with first degrees $b,c$ and curve degrees $x,n-x$, let $c=1$. Multiplication by the quotient plane maps into the kernel supported on the degree-$x$ residual curve. After multiplying by any second plane the resulting image has degree at most the residual degree of that plane on the kernel. Thus every such plane on the kernel has residual at least $q$. The bound becomes
$$
 v\ \le\ A_b(x,\max(q-1,e-n+x))+x+A_1(n-x,e-x).
$$
This includes repeated planes. For example at $(n,i)=(40,65)$ we need $v=115$. The case $(b,c,x)=(2,1,21)$ previously attained 115. Here $q=14$, and the refined bound is 106.

The [split log](../../../data/X5/modular/near_quadric_splits.csv) records 30 two-plane exclusions. Its remaining case at $(48,96)$ has $(b,c,x)=(1,3,1)$. The quotient would require a first cubic in degree 47 with genus minus one at least 154, and inherits the full cutoff 20. Reapplying the same calculation to that smaller curve excludes this possibility.

## From exclusions to indices

The [semistable tests](../../../data/X5/modular/near_quadric_profiles.csv) use the two no-section bounds of the [plane projection](DUAL.md#higher-curve-degrees). We include first equations of degree six. The order-six tests use either the section bound or the full plane search, with no commutation shortcut at that order. Higher first equations are excluded using the [Hilbert and residual bounds](minimal_surface.py).

For each degree we stop strictly before the first possible positive residual in the [quadric section model](QUADRIC_FRAMES.md). The new argument controls support. The signed hyperplane calculation, the rank-two section weight and the equal-slope pair prescription retain their earlier hypotheses. The [section log](../../../data/X5/modular/near_quadric_sections.csv) gives the projective and pair terms separately. Add their sum to the hyperplane polynomial in the *same* loss. No change of stability condition enters the calculation.

| Branch | Curve values and cutoffs | Linear expressions | Rank 9 | Rank 10 |
|---|---|---|---:|---:|
| Geometry | [Bounds](../../../data/X5/modular/near_quadric.csv) | [Terms](../../../data/X5/modular/near_quadric_terms.csv) | 4 fewer inputs | 7 fewer inputs |
| With GV | [Values](../../../data/X5/modular/near_quadric_gv.csv) | [Terms](../../../data/X5/modular/near_quadric_gv_terms.csv) | 5 fewer inputs | 8 fewer inputs |

The columns on the right give changes in independent dimensions *added at that rank*. The extra numerical values with GV are listed below as $(d,j)$, where $j$ is the grade in the [polar file](../../../data/X5/modular/combined_gv_polar.csv).

| Rank | Newly numerical positions |
|---|---|
| 9 | $(1,83),(2,84\text{–}85),(3,83),(5,82)$ |
| 10 | $(2,105\text{–}106),(3,103\text{–}106),(5,105),(6,103\text{–}104),(7,103\text{–}104),(8,102),(10,101)$ |

Run in `code/python/msw_modular` with earlier data installed. The generator checks that specializing every geometric curve expression gives the same integer as using the GV inputs first. Blank factors denote constants.

```sh
python -B near_quadric.py --gv
python -B combined.py --k 5 --gv --verify --without-neutral-cuts
python -B combined.py --k 5 --gv --verify --without-neutral-cuts --without-near-quadric --without-quadric-line --without-forced-axes --dest before
```
