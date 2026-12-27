# Cubic pencils with residual degree zero or one

[Previous incidence](LINKED_MARK.md) · [Generator](linked_boundary.py) · [Comparison](mixed_marks_check.py) · [Combined data](COMBINED.md)

Three conditional curve equations change six rank-ten geometric polynomials. The geometric system loses one independent direction on each variety. The optional GV system already fixes these curve values. Its numerical indices stay unchanged.

| Variety | Degree, loss | Geometric equations | Series check | Rank-ten changes | Kernel estimates |
|---|---|---|---|---|---|
| X6 | (26, 51), (27, 55) | [Reduced](../../../data/X6/modular/linked_boundary_reduced.csv) | [Two matches](../../../data/X6/modular/linked_boundary_gv.csv) | [Five](../../../data/X6/modular/linked_boundary_changes.csv) | [Bounds](../../../data/X6/modular/linked_boundary_kernel.csv) |
| X8 | (18, 37) | [Reduced](../../../data/X8/modular/linked_boundary_reduced.csv) | [Match](../../../data/X8/modular/linked_boundary_gv.csv) | [One](../../../data/X8/modular/linked_boundary_changes.csv) | [Bounds](../../../data/X8/modular/linked_boundary_kernel.csv) |

## Support and multiplicity

Retain the [minimal surface and residual hypotheses](BOUNDARY.md). In a strictly slope-unstable split of the surface ideal take the first saturated Harder–Narasimhan piece. It is semistable. In the residual description its surface has degree $b$ and its ideal is twisted by the complementary degree $-c$. Indeed at each generic point the embedded piece has the prescribed length in the local principal ring of the divisor. The kernel of restriction to the complementary divisor agrees with it generically. Their difference has lower dimension and the saturated quotient is pure. The kernel is consequently the residual ideal with this twist. This uses the same minimality of the residual equations as the preceding calculation. Under these hypotheses the genus bound on the left is at most the semistable estimate as well as the estimate with the inherited plane cutoff.

[The calculation](near_quadric.py) applies the sharper estimate only when the `first_piece` audit argument is supplied. It records the earlier and sharpened bounds for the relevant splits. The degree in an audit row can be smaller than the original degree in a recursive call. The resulting [X6](../../../data/X6/modular/linked_boundary_height.csv) and [X8](../../../data/X8/modular/linked_boundary_height.csv) tests exclude higher first equations. On the cubic the only retained split is the quadric kernel of degree $4k$ with one unit of slack. At $n=9k$ the equal-slope kernel of surface degree one and charge $2k$ has $3\chi_{\rm ker}-\chi_{\rm total}\le 1-k<0$. It does not destabilize for the reduced Hilbert polynomial.

Use the plane, short quadric and ordered terms as [before](QUADRIC_CUTS.md), then add the one-mark quadric split from [the degree-$8k$ case](LINKED_MARK.md) with the actual outer widths at degree $n$. Write $u=9k-n\in\{0,1\}$, $i=P_n-3(n-u)-P_u+1$, $h=m_3-3u+P_u$, and $e=e(X)$. The linked pencil with a point contributes
$$
 (-1)^{i-1} B_u(0)(e+2u)\binom{h-1}{2}.
$$
For $u=0$ the two sections must vanish at the mark. For a residual line the outside weight per point is $\binom{h-1}{2}$ and the inside weight is twice that by the two conormal evaluations. The line has Euler number two, hence the extra $2u$. This assumes exhaustiveness and signed restoration of the compact incidence family on singular curves and degenerate pencils. The support bounds alone do not establish these hypotheses.

The geometry calculation does not require GV. In the separate check, the X6 comparison at degree 27 uses the independent affine relation for loss 55 with the earlier [loss-54 value](../../../data/X6/modular/cubic_cap_gv.csv). The other comparisons use the earlier series directly. These checks share inputs with the calculation. No wall-crossing formula is used.

```sh
python -B linked_boundary.py --gv
python -B combined.py --k 2 3 --gv --verify --without-linked-boundary --dest before
python -B combined.py --k 2 3 --gv --verify --dest after
python -B mixed_marks_check.py --step linked_boundary --before before --after after
```
