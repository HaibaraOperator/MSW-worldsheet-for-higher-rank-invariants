# Endpoint twists on the hyperplane

[Combined tables](COMBINED.md) · [Generator](endpoint_axes.py) · [Verifier](verify_endpoint.py) · [Previous ranges](PAIRED_AXES.md) · [Section argument](SECTION_AXES.md)

We extend the range of twists used on the rank-two restriction. This gives **213 additional equations**, of which 173 specialize to numbers under the optional GV recursion. On X5, 3 at rank nine and 37 at rank ten still contain curve variables with GV. Every new equation has a curve variable before specialization. We retain the earlier geometric hypotheses on incidence, the reflected quotient, and gluing. The weighted tilt inequality at zero correction remains conditional. No wall-crossing formula enters the calculation.

| Model | Rank 7 | Rank 8 | Rank 9 | Rank 10 | Geometry / with GV |
|---|---:|---:|---:|---:|---|
| X5 | 10 | 24 | 50 | 78 | [162 equations](../../../data/X5/modular/endpoint_axes_polar.csv) / [122 numbers](../../../data/X5/modular/endpoint_axes_gv_polar.csv) |
| X6 | 1 | 7 | 10 | 24 | [42 equations](../../../data/X6/modular/endpoint_axes_polar.csv) / [42 numbers](../../../data/X6/modular/endpoint_axes_gv_polar.csv) |
| X8 | 0 | 0 | 2 | 7 | [9 equations](../../../data/X8/modular/endpoint_axes_polar.csv) / [9 numbers](../../../data/X8/modular/endpoint_axes_gv_polar.csv) |

## Allowing a primitive quotient of nonnegative degree

Use the [notation of the section calculation](SECTION_AXES.md). The restricted sheaf $K$ has degree $-v$ on the integral hyperplane, $v=D-b-k$. With $X$ the initial ideal degree on this side and $C$ the bound on sections of a rank-one sheaf, the same strict test
$$
 \chi(K(l)) \ \ge\ \chi_{\min}+l(kl-v-k)
 > C(kl-v+X)+C(k(1-l)+X)
$$
applies at **any integral twist**. Here $\chi_{\min}=M+m_1-b-P_b$. A section outside the forbidden subspace or a dual section nonzero on the torsion gives a saturated rank-one kernel of degree $-z$ with
$$
 z\le\max(kl,v+k-kl).
$$
In particular $l=0$ and $l=\lfloor v/k\rfloor+1$ give $z\le v+k$. Together with the older twists these cover $0\le kl\le v+k$.

Set $a=b+z$ and $t=D-a$. We now allow $0\le t<k$. In this range the primitive quotient $Q$ has degree $k-t$ on the hyperplane. Its characteristic is bounded by the rank-one estimate
$$
 \chi(Q)\le m_1+\frac{(k-t)^2-k(k-t)}{2k}-E_1(k-t)=m_1+P_t-t .
$$
The rank-one energy $E_1$ uses the charge modulo $k$. Thus the same inequality holds on either side of zero degree, including $t=0$. The verifier evaluates it independently in the surface convention at charge $k-t$ and in the curve convention at $t$. We test every possible degree through $a=D$, imposing the original strict or weak slope comparison, both Euler bounds, the order of the replacements and the depth cutoff. The added tests do not infer a signed identity from Riemann–Roch.

| Model | Earlier endpoints | All section trials | Twist zero | Extra upper twist | Auxiliary tilt tests |
|---|---:|---:|---:|---:|---:|
| X5 | [25](../../../data/X5/modular/endpoint_axes_sectors.csv) | [27,723](../../../data/X5/modular/endpoint_axes_sections.csv) | 327 | 674 | [3,943](../../../data/X5/modular/endpoint_axes_tilt.csv) |
| X6 | [11](../../../data/X6/modular/endpoint_axes_sectors.csv) | [2,302](../../../data/X6/modular/endpoint_axes_sections.csv) | 36 | 26 | [988](../../../data/X6/modular/endpoint_axes_tilt.csv) |
| X8 | [4](../../../data/X8/modular/endpoint_axes_sectors.csv) | [248](../../../data/X8/modular/endpoint_axes_sections.csv) | 7 | 2 | [228](../../../data/X8/modular/endpoint_axes_tilt.csv) |

Every new position uses at least one added twist. Both branches reproduce every preceding endpoint, all later layers vanish at the earlier grades, and the proper divisor terms at the new positions vanish. The [paired map bounds](PAIRED_AXES.md#normalization) are applied at the same Hilbert polynomial throughout. The separate [X5 terms](../../../data/X5/modular/endpoint_axes_gv_terms.csv) preserve unresolved inputs.

## Reproduction

From `code/python/msw_modular`, use the first command for geometry only. The second adds the optional GV values. The last restores the previous ranges.

```sh
python -B endpoint_axes.py
python -B endpoint_axes.py --gv
python -B verify_endpoint.py
python -B combined.py --gv --verify
python -B combined.py --gv --verify --without-endpoint-axes --dest previous
```
