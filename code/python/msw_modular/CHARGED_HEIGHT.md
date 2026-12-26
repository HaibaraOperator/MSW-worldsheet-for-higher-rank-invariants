# Additional height tests on X5

[Charged extensions](CHARGED.md) · [Height calculator](charged_height.py) · [Plane test](projection_height.py) · [Geometry](../../../data/X5/modular/charged_height.csv) · [GV specialization](../../../data/X5/modular/charged_gv_height.csv)

These tests and the [commuting coordinate and section bounds](COMMUTING.md) provide 20 additional curve equations. After the optional GV substitution they give 21 further nonzero indices on X5, two at rank eight, three at rank nine and sixteen at rank ten. The procedure retains the [hyperplane and quadric section assumptions](QUADRIC_FRAMES.md), including those about the signs and singular supports. It uses the same strict bound on a positive residual and the same reverse tests below the first quadric. All degree and slope tests precede the GV substitution.

| Curve degree | Losses added | Additional exclusion |
|---:|---|---|
| 34 | 45 | Commuting operators |
| 35 | 49 | Rank-three prefix |
| 37 | 53 | Rank-three prefix |
| 38 | 57 | At most one section |
| 39 | 61 | At most one section |
| 45 | 82–84 | First equation of degree six |
| 46 | 84–86 | First equation of degree six |
| 47 | 87 | First equation of degree six |
| 48 | 90–93 | First equation of degree six |
| 49 | 95–98 | First equation of degree six |

## Rank-three prefix on a quartic

For degree $n=35,37$ the [plane search](DUAL.md#higher-curve-degrees) at genus minus one $91,100$ respectively leaves one additional list for first equation four. Let $S$ be that quartic section of the quintic. Write $D$ for the surface dual of the ideal. We use its slope semistability and the vanishing $H^0(D(-1))=0$ from the earlier test. Project $S$ finitely to a plane using three linear coordinates with centre disjoint from $S$. Use the pure, Cohen–Macaulay model in the earlier bounds. The first two blocks of the plane bundle have rank and degree $(3,3)$ followed by $(3,0)$ or $(4,0)$. The remaining allowance is zero. In particular the second block $B$ is a direct sum of units. Indeed each stable factor of slope zero and rank at least two would have no zeroth or second cohomology, costing positive second Chern class. A rank-one factor at zero cost is the unit and the extensions split.

Let $A$ be the first block twisted by $-1$. It is locally free since it is saturated in a bundle on the plane. It is semistable of slope zero with no sections. There is at most one independent map $A\to\mathcal O$. Two generically dependent maps would differ by a constant since any nonzero map has image an ideal of finite colength by semistability. Two generically independent maps would have rank-one kernel of degree zero, again by semistability and the inclusion of the image into two units. The kernel is saturated, hence a line bundle, giving a forbidden section.

Denote the two remaining linear coordinates by $u,w$. By the slope gap they map the first block into the second prefix twisted by one. The resulting maps $A\to B$ therefore have the form $v_u\ell,v_w\ell$ for constant vectors and one functional $\ell$. If both maps vanish the first block is preserved. That is impossible since any nonzero pure surface subsheaf on the quintic has plane rank divisible by five.

If the vectors are independent, let $K=\ker\ell$. Both variables send $K$ into $A(1)$. Apply $uw=wu$ to $K$ and project the result onto $B(1)$. Independence gives $\ell(wK)=\ell(uK)=0$ with the appropriate twists. Thus $K$ is preserved. Its rank two is impossible for the same reason.

If the vectors are dependent, change coordinates so $w$ preserves the first block. The successive images generated from $A(1)$ by $u$ add at most one rank at each step, because the first new image has rank one and multiplication surjects onto each new layer. At the point of the centre where $w$ vanishes, at least one of the defining equations of degrees four and five is nonzero. Its leading coefficient as a polynomial in $u$ is then a nonzero constant. It expresses all higher powers in terms of the first four or five, since $w$ preserves the initial block and commutes with $u$. Thus the generated module has plane rank between three and seven, necessarily five. Its first two new layers have rank one. As image quotients of $A(1-i)$ at $i=1,2$ they have degree at least $0,-1$ respectively. Torsion of dimension one can only increase the degree. The resulting subsheaf has plane slope at least $(3-1)/5=2/5$, strictly above $n/20-7/2$. This contradicts semistability on $S$ by comparing the linear terms of the reduced Hilbert polynomials.

The two other surviving prefixes at degree 34 and loss 45 have fractional slopes. The [commutativity argument](COMMUTING.md#commutativity-in-degree-34) excludes both.

## First equation of degree six

Use the [neutral height test](neutral_frames.py) also when the curve degree is not a multiple of five. In each recorded case the old tests exclude all other first equations, and each unstable split of a sextic has a strictly smaller genus bound. The dual section test excludes $H^0(D(-1))$ on the semistable part. The resulting two-layer section bound for $h^0(D(1))$ suffices in the minimal-equation inequality. The method stops as soon as the genus bound or the residual test fails.

Run `python -B charged_height.py` to list the extra tests and [rebuild the charged tables](CHARGED.md#reading-and-reproducing-the-result) to propagate them. The `correction` column is zero below the quadric threshold and uses the rank-two section expression at and above it. The geometric file counts unresolved factors. The specialized file also gives their evaluated sums.
