# A marked alternating pencil at degree ten on X5

[Previous loss](QUINTIC_TEN.md) · [Rank-three equation](ALTERNATING.md) · [Combined data](COMBINED.md) · [Calculator](ten_point.py) · [Verifier](ten_point_check.py)

| [Curve coefficient](../../../data/X5/modular/ten_point.csv) | Grade | Power | Integer index | [Further changes](../../../data/X5/modular/ten_point_changes.csv) |
|---|---|---|---:|---|
| $B_{10}(5)=-140\,467\,307\,991\,350$ | $(3,5,8)$ | $-85/24$ | −545,151,135,645,190 | Six numerical indices at ranks 5–10 and three cover terms |

The calculation is conditional on the earlier [incidence hypotheses](QUINTIC_TEN.md#hypotheses), extended by one mark, and on the exhaustion and compact signs described below. The optional series was used to check possible boundary terms. The [comparison](../../../data/X5/modular/ten_point_checks.csv) gives the same value. The series does not supply an input to the geometric formula.

Write $e=-200$ and $H$ for the hyperplane class. The [plane sum](../../../data/X5/modular/ten_point_plane.csv) at residual cutoff two already includes the line-pair term. The first equation off the flags has degree at most two by the upper bound. After projection for the neutral rank-two CM hull, the [two remaining lists](../../../data/X5/modular/ten_point_support.csv) at this loss are the previous list with one unit of slack and the new list $(2,-1),(2,-3),(2,-5),(2,-7),(2,-9)$. We assume the additional signed integral is exhausted by the following two alternating presentations. In particular we assume cancellations at singular hyperplanes, line envelopes, and pencils lying on the Pfaffian quadric as in the earlier calculation. The numerical profile test does not prove this classification.

## Pencils and the additional mark

For $p\in\mathbb P^4$ take four independent linear forms through $p$. On $X$ let $A_p$ be the kernel of their map to the image in $\mathcal O_X(1)$. There are six alternating linear relations. A pencil in this six-space has Euler number $\binom62=15$. On the proper part use the presentation
$$
 0\longrightarrow\mathcal O_X(-1)^2\longrightarrow A_p\longrightarrow I_C(1)\longrightarrow0.
$$
When $p$ is on $X$, the image of the four forms is $I_p(1)$. The unmarked case at loss four gives $-15e$. At the next loss take a length-one quotient of the dualizing module of $C$.

* At a mark away from $p$ the relation space evaluates onto the rank-three fibre of $A_p(1)$. A quotient of the dualizing module amounts to a direction in the pencil in the kernel of this evaluation. Choose the direction in a three-space and then the remaining pencil direction modulo it. This gives $3\cdot5=15$.
* At $p$ reduce the four local generators to three regular parameters and zero. The kernel has one free summand and the first syzygies of the three parameters. A presentation has four minimal generators and one relation vanishing at $p$. The six alternating sections in the minimal fibre span exactly the three parameter syzygies. In the dual presentation a quotient with nonzero restriction to the two pencil coordinates gives the same 15 flags. The coordinate of the local relation is then affine. A quotient with zero restriction uses only that local relation and gives one further choice per pencil. The total over $p$ is 30.

Thus the marked term is $-15e(e-1)-30e$. The sign uses the even-dimensional marked incidence and the odd loss. At the centre the same weight is an assumption.

## A centre off the quintic

For $p\notin X$ the four forms generate $\mathcal O_X(1)$. Removing the point cokernel changes the characteristic of $A_p$ by one in the required direction. A proper pencil now contributes at loss five without a mark. There are $5-e$ choices of centre in Euler number. The dimension of the family is $4+8=12$, so its normalized term is $-15(5-e)$.

The [three contributions](../../../data/X5/modular/ten_point_pieces.csv) sum to $-15(e^2+5)=-600\,075$. Adding this to the ordinary plane value $-140\,467\,307\,391\,275$ gives the coefficient in the table. The rank-three equation has multiplier $-15$ and uses the extra signed restoration of 85 in [the four-column calculation](ALTERNATING.md). Without that restoration the index decreases by 85. There is no multicover.

## Reproduction

```sh
python -B ten_point.py
python -B ten_point.py --gv
python -B combined.py --k 5 --gv --verify --without-ten-point --dest before
python -B combined.py --k 5 --gv --verify --dest after
python -B ten_point_check.py --before before --after after
python -B read_cubic_lifts.py X5 --mode combined --check-and-export-form rebuilt/X5
python -B low/check_combined.py --grade 42
```

For the polynomial comparison turn off any subsequent steps. The verifier counts the flags by enumerating pairs of coordinate wedges and tests the change in both branches.
