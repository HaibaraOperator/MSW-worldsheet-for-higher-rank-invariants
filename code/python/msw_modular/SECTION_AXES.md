# Hyperplane sections in the fixed-charge map test

[Combined data](COMBINED.md) · [Earlier restriction test](RESTRICTION_AXES.md) · [Search](section_axes.py) · [Independent checks](verify_sections.py) · [Rank-two maps](ORDINARY_AXES.md)

This step adds **582 conditional polar equations** at ranks five through ten. None gives an additional number from geometry alone. With the optional [GV curve series](GV_RECURSION.md) and the preceding geometric reductions, **517 give new numerical indices**, including **114 at rank ten**. The rank-ten numbers split as 73 on X5, 29 on X6 and 12 on X8.

| Rank | X5 equations / numerical with GV | X6 | X8 |
|---:|---:|---:|---:|
| 5 | 5 / 5 | 0 / 0 | 0 / 0 |
| 6 | 36 / 36 | 11 / 11 | 3 / 3 |
| 7 | 49 / 49 | 4 / 4 | 1 / 1 |
| 8 | 100 / 96 | 22 / 22 | 8 / 8 |
| 9 | 163 / 116 | 42 / 42 | 10 / 10 |
| 10 | 86 / 73 | 30 / 29 | 12 / 12 |
| Total | 439 / 375 | 109 / 108 | 34 / 34 |

| Model | Intervals | Section trials | Geometry | With GV before the final substitutions |
|---|---|---|---|---|
| X5 | [65](../../../data/X5/modular/section_axes_sectors.csv) | [23,576](../../../data/X5/modular/section_axes_sections.csv) | [Indices](../../../data/X5/modular/section_axes_polar.csv) · [Terms](../../../data/X5/modular/section_axes_terms.csv) | [Indices](../../../data/X5/modular/section_axes_gv_polar.csv) · [Terms](../../../data/X5/modular/section_axes_gv_terms.csv) |
| X6 | [29](../../../data/X6/modular/section_axes_sectors.csv) | [1,883](../../../data/X6/modular/section_axes_sections.csv) | [Indices](../../../data/X6/modular/section_axes_polar.csv) · [Terms](../../../data/X6/modular/section_axes_terms.csv) | [Indices](../../../data/X6/modular/section_axes_gv_polar.csv) · [Terms](../../../data/X6/modular/section_axes_gv_terms.csv) |
| X8 | [13](../../../data/X8/modular/section_axes_sectors.csv) | [233](../../../data/X8/modular/section_axes_sections.csv) | [Indices](../../../data/X8/modular/section_axes_polar.csv) · [Terms](../../../data/X8/modular/section_axes_terms.csv) | [Indices](../../../data/X8/modular/section_axes_gv_polar.csv) |

On X5 the initial GV step supplies 371 numbers. The [quadric reductions](QUADRIC_LINE.md) in `combined.py` supply the other four. Rows marked `check` repeat previous endpoints. The 65 symbolic results at this stage are 64 on X5 and one on X6. The earlier [signed-incidence and duality hypotheses](RESTRICTION_AXES.md#range-ties-and-the-signed-count) remain essential, including the handling of defects and the zero-correction tilt bound on the weighted models. The section test bounds possible presentations. A proof that their signed assignment is exhaustive would require additional geometry. There is no use of a wall-crossing formula.

## Forcing a transverse map

Use the [restriction notation](RESTRICTION_AXES.md#restriction-and-preimage), with $(X,Y,c)=(x,y,d)$ for a kernel and $(X,Y,c)=(y,x,kr-d)$ for a reflected image. Put
$$
D=kr-c+Y,\qquad p=(r-1)(kr-2c)/(2r)+Y,\qquad
M=m_r-rc+P_c-i-m_{r-1}-P_Y+(r-1)Y.
$$
Write $A$ for the extension of $I_X$ by the primitive sheaf $T$ on the integral hyperplane $S$. Let $K$ be the torsion-free part of $A|_S$. For every allowed residual degree $0\le b\le X$, the [restriction estimate](BOUNDARY.md#surface-tests-and-negative-twists) gives
$$
\deg_S K=-v,\qquad v=D-b-k,\qquad \chi(K)\ge M+m_1-b-P_b.
$$
The degree of a rank-one sheaf on $S$ is relative to $\mathcal O_S$. Retain $b>D+2k\beta$ for $\beta=c/(kr)-r/2$, with equality allowed for a reflected image.

The map onto the image of $I_X$ in $\mathcal O_S$ factors through $K$. Its image is an ideal $I_W$ of degree $-w$ with $0\le w\le X$. At the generic points of curves the quotient lengths can only decrease upon cutting by the equation of $S$. This includes the case of a finite base locus. The saturated kernel $T'$ on $S$ has degree $-v+w$ and agrees with $T$ at the generic point of $S$.

For an integer $1\le l\le\lfloor v/k\rfloor$, Riemann–Roch gives
$$
\chi(K(l))\ge e=M+m_1-b-P_b-lv+kl(l-1).
$$
Serre duality on the Gorenstein hyperplane identifies the dual of the second cohomology with $\operatorname{Hom}(K,\mathcal O_S(1-l))$. Thus at least $e$ dimensions are available between the sections and the dual maps. Let $C(t)$ bound sections of a torsion-free rank-one sheaf of degree $t$ on $S$. Restricting successively to a general integral pencil curve gives $C(t)=\sum_{a\ge0} b_k(t-ak)$ with the [pencil bound](../fixed_msw/bounds.py) $b_k$, zero in negative degree.

If all sections mapped to zero in $I_W(l)$, they would contribute at most $C(lk-v+X)$ dimensions through $T'(l)$. If all dual maps vanished on $T$, they would factor through $I_W$, contributing at most $C(k(1-l)+X)$. Here the dual of the ideal has degree $w$ by rank-one duality on the Gorenstein slice. The test requires the strict inequality
$$
e>C(lk-v+X)+C(k(1-l)+X).
$$
Hence one of the two types of map is nonzero in the required orientation, even when $K$ is semistable. No global generation of an ideal at its finite base points is assumed.

Saturate the section in $K$ or take the kernel of the dual map. The resulting rank-one subsheaf has degree $-z$. Its pure quotient $Q$ receives $T$ injectively, and
$$
z\le\max\{kl,v+k(1-l)\}\le v.
$$
The kernel of $A\to Q$ injects into $I_X$ and is an ideal of curve degree $a=b+z$. Thus $a\ge X$. Since $Q$ is a quotient of the positive part, $a>p$ with the earlier weak inequality in the reflected case. The [two characteristic bounds](QUADRIC_FRAMES.md#a-second-bound-on-an-unstable-restriction) use only the subsheaf, the pure quotient and this ideal. In the current notation they give
$$
M\le m_1+\min\{P_b+b+P_z,P_a\}+P_{D-a}-(D-a).
$$
The program retains every degree that passes these tests. Zero feasible degrees rule out the case. The `sections` files give the twist, Euler lower bound, two unwanted dimensions, range of $z$, count and maximum of the feasible degrees.

## Cutoffs and verification

Apply the [earlier strict and weak ordering](RESTRICTION_AXES.md#range-ties-and-the-signed-count) to every surviving degree. The search allows up to 24 extra levels and uses at most 22. The layer number is a search limit. It has no role in the weight. Every intervening layer must pass the tests on support, width and competing cuts, or have its retained locus excluded. The programs also check every earlier grade for the absence of a new contribution from the extra layers and reproduce all 107 prior endpoints in the two branches. The new rows have zero multicover. Five new X5 rank-five values give separate rank-ten cover contributions.

For the [three X5 rank-five trials](../../../data/X5/modular/section_axes_chern.csv) at $d=10,11,12$ and grade 21, use $V=E(-3)$ from the [ordinary calculation](ORDINARY_AXES.md), with $c_1(V)=H$ and $z=Hc_2(V)=3+y$. At integral tilt parameter $\beta=0$, this positive-slope stable sheaf has minimal positive denominator. A denominator-zero subobject cannot map nontrivially to it, since its sheaf part has dimension at most one and its other part is shifted. Consequently it is tilt semistable for each positive $\alpha$. Taking the limit of [Li's inequality, Theorem 1.2](https://arxiv.org/pdf/1810.03434#page=2) gives
$$
\chi(V)\le\left\lfloor m_1-k/6+2(k/2-z)^2/(3k)\right\rfloor .
$$
Undoing the twist bounds the negative side by 90, 87 and 85 respectively. In each case the sum of the two sides is one below the target. This only uses a numerical inequality for an individual sheaf.

Run from `code/python/msw_modular`. The first two commands use geometry alone. The next two also give the optional GV results. The final command removes this step.

```sh
python -B section_axes.py
python -B verify_sections.py
python -B section_axes.py --gv
python -B combined.py --gv --verify
python -B combined.py --gv --verify --without-section-axes --dest earlier
```
