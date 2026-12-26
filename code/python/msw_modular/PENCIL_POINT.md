# One point on the quintic pencil

[Calculation](pencil_point.py) · [Unmarked pencil](CUBIC_LIFTS.md#overlap-and-the-exceptional-pencil) · [Incidence convention](INCIDENCE.md) · [Polar tables](COMBINED.md)

At $(r,d,j)=(3,1,7)$, or $q^{-521/120}$, there is no proper cover. The new equation is **conditional**. In addition to the two-orientation hypotheses, it assumes that the pencil description extends to length one with the critical weights and restorations below. The earlier answer with those assumptions omitted is reproducible separately.

| Input | Index under these assumptions | Rank-three family |
|---|---|---|
| Geometry | [$-7\,516\,281\,391\,566\,063\,250-13B_{14}(5)$](../../../data/X5/modular/pencil_point.csv) | [28 free indices and three curve factors](../../../data/X5/modular/modular_form_r3_point.csv) |
| Optional GV | [−135,916,900,706,500](../../../data/X5/modular/pencil_point_gv.csv) | [28 free indices](../../../data/X5/modular/modular_form_r3_point_gv.csv) |

## Where a correction can occur

Of the [24 possible plane profiles](../../../data/X5/modular/pencil_point_profiles.csv) without the first section, 22 force the opposite section directly. The [commuting actions test](COMMUTING.md#commutativity-in-degree-34) excludes one further profile in each orientation. The ordinary sum uses residual degrees $0,1,4$ with [widths 26, 23, 14](../../../data/X5/modular/pencil_point_pairs.csv) and gives $-135\,916\,812\,314\,625$.

On the complementary side $D=14$, $h=4$ and $2h<D-5$. The strict dualizing-sheaf test holds on proper subcurves. On the entire support its limiting equality $2(g-1)=3D$ occurs at loss four. A CM curve at loss five has $g-1=20$ and satisfies the strict test. We assume all exceptional presentations at loss five therefore come from the loss-four pencil with a single finite quotient, including marks on singular or multiple components. We retain the signed overlap at smaller losses and require the same cancellation for non-exceptional presentations. The calculation tests losses zero through four against the earlier values.

For each of the $N=2\,875$ isolated lines $M$, use the kernel $W_M$ of $\mathcal O_X^3\to I_M(1)$, with $V=H^0(W_M(2))$ of dimension 14. One column without a divisorial factor gives $0\to\mathcal O_X(-2)\to W_M\to I_C(1)\to0$. In twist two this gives $h^1(I_C(3))=0$ and $h^2(I_C(3))=1$. Two independent columns with nonzero determinant give the unmarked stable cokernel. A length-one quotient of either cokernel lifts to a quotient $\lambda$ of $W_M|_p$ killing the corresponding columns. Its kernel in the stable surface cokernel is still stable by the strict slope test.

## Two incidence counts

Let $Y$ parametrize $(p,\lambda)$, with $\lambda$ a one-dimensional quotient up to scale. Then $e(Y)=2e(X)=-400$. Let $I_j$ also record a $j$-plane in the kernel of $V\to\lambda$. Linear multiples of the Koszul relations span $V$. They evaluate onto the rank-two fibre off $M$ and a line on $M$. The latter follows by reducing the ideal generators locally to $(x,y,0)$. Thus the evaluation functional vanishes at exactly one quotient over each point of $M$, a locus of Euler number two.

| Number of columns | Expected dimension | Ordinary contribution | Exceptional contribution | Total $e(I_j)$ | Deleted | Open |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 16 | $-402\cdot13$ | $2\cdot14$ | −5,198 | −5,598 | 400 |
| 2 | 26 | $-402\binom{13}{2}$ | $2\binom{14}{2}$ | −31,174 | −10,392 | −20,782 |

The [deleted incidences](../../../data/X5/modular/pencil_point_incidence.csv) are $s\Lambda$ with $[s]\in\mathbf P H^0(W_M(1))=\mathbf P^2$ and $\Lambda$ a $j$-plane of linear forms. The pairs $(p,[s])$ with $s(p)=0$ have Euler number $e(X)+2=-198$, using a point off $M$ and a projective line over $M$. The other pairs have Euler number $-402$. In the first case both quotient choices in Euler characteristic allow five linear forms. In the second case one choice allows five and the remaining choices contribute one copy with four. The deleted count is
$$
2(-198)\binom{5}{j}-402\left(\binom{5}{j}+\binom{4}{j}\right).
$$

## What is assumed about weights

We use the full $I_j$ in the signed count. This assumes that the local reverse extensions restore the deleted contributions with their indicated signs even when the mark collides with a finite defect. It also assumes the critical weights on the two incidences are the expected even-dimensional ones. A local model motivating this choice pairs the $j$ incidence equations with $j$ multipliers at zero multipliers. Near the exceptional quotient the evaluation has three independent normal parameters from $x,y$ and the quotient coordinate. In the model the simultaneous circle rotation of the normal parameters and inverse rotation of the multipliers preserves the potential, and its nonzero Milnor fibre has no fixed points. The ambient dimension $4+j(14-j)+j$ is even. Identifying this model with the actual critical charts and proving the marked reverse-extension equality remain open.

The single-column term in the overlap difference has sign $(-1)^5$ by the diagonal convention. The signed width $-13$ therefore assigns $13e(I_1)$ per line to this term. The two-column answer replaces this by $e(I_2)$. The shift simplifies on both evaluation strata to
$$
 N\left(e(I_2)-13e(I_1)\right)=-N\binom{14}{2}e(Y)=104\,650\,000.
$$
The [GV substitution](../../../data/X5/modular/pencil_point_gv_overlap.csv) uses $B_{14}(5)=-578\,165\,036\,512\,719\,750$. The overlap difference, including the free-point terms, becomes $14\,849\,375$. Multiplying by $-13$ and adding the ordinary sum and shift gives the entry above. The [geometric calculation](../../../data/X5/modular/pencil_point_overlap.csv) keeps the curve input free. Neither calculation uses a wall-crossing formula.

## Reproduction

Run from `code/python/msw_modular` with the earlier tables present.

```sh
python -B pencil_point.py
python -B pencil_point.py --gv
python -B read_cubic_lifts.py X5 --mode point --check-and-export-form rebuilt/X5
python -B read_cubic_lifts.py X5 --mode point_gv --check-and-export-form rebuilt/X5
python -B low/check_lifts.py --grade 42
python -B combined.py --without-two-points --without-two-curve --k 5 --gv --verify --without-line --without-alternating
python -B combined.py --without-two-points --without-two-curve --k 5 --gv --verify --without-line --without-pencil --without-alternating --dest unmarked
```

The last command restores the preceding X5 tables with 7,234 numerical GV positions. Use `extended` or `extended_gv` in the cubic reader for that choice. Both versions check the modular substitution through grade 1,000. In the geometric calculation the new curve factor already appears at rank six, so the cumulative dimension first drops there.
