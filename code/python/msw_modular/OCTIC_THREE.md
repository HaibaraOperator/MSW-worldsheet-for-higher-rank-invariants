# Marked degree-three curves on X8

[Code](octic_three.py) · [Candidates](../../../data/X8/modular/octic_three_candidates.csv) · [Factors](../../../data/X8/modular/octic_three.csv) · [Graph counts](../../../data/X8/modular/octic_three_counts.csv) · [Contact strata](../../../data/X8/modular/octic_three_strata.csv) · [Combined system](RESTRICTED.md)

This is a **conditional calculation** of ten more curve factors. No GV or PT index data or wall-crossing relation enters it. It uses the primitive MSW series, incidence and local Euler integrals. The resulting 29 numbers are separate from the main polar files.

| Rank | New numerical candidates | Of these, direct support range | Of these, stronger bound needed | New independent coordinates eliminated |
|---:|---:|---:|---:|---:|
| 8 | 3 | 0 | 3 | 3 |
| 9 | 10 | 0 | 10 | 3 |
| 10 | 16 | 4 | 12 | 4 |

`support=curve` means the original [shared-factor test](SHARED.md) suffices, still with this extra geometry. `support=bmt` also requires the [rank-zero hypothesis](RANK_ZERO.md). For example, the first group includes $\Omega(10,3,16)=2140316724080256$ at $q^{-10253/120}$. The coordinate $j$ is the grade in the folded component.

## Scope of the hypotheses

For degree three use loss $i=\chi+2$. The [two-mark graph calculation](../fixed_msw/CALCULATION.md#two-marks-on-a-graph-pencil-flag-j) motivates the following extension.

* Assume the support list below is exhaustive with the indicated general position, local specialization and excess intersection models. This includes the separation of isolated graph contributions from maps supported on the covering pencil and the primitive graph stratum.
* After the same point reduction as in [the factor calculation](FACTORS.md), assume the integrated signed weight of the pencil with a graph is **minus** the ordinary Euler integral of the marked dualizing module, with the specified stratification. In particular the formula assumes there is no unaccounted contribution along intersecting strata. For the ground and skew cases the dimension $3+j$ at initial loss $j=0,1$ plus the number of marks gives this sign after normalizing by total loss. This does not establish the intrinsic weight at a singular point.
* For losses four and five the moving coincident charts first enter with nonzero Euler number. At loss six and above even coprime pairs of degree $j\ge3$ can contribute. Their open dimension $2j+1$ alone does **not** determine the proposed weight. The whole weighted integral, including cancellation on the open sets of Euler number zero, is an additional hypothesis. Higher losses should be considered exploratory.

The first three values, $-177024,17082816,21456030464$, agree with the previously extracted factors. These are checks with some shared inputs. At loss three the calculation gives $B_3(3)=-1424922333312$ and eight new candidates. Including losses four and five gives 20 in total. At loss nine one reaches all 29. Losses ten to twelve further simplify rows involving degree-four factors. The support and weight assumptions still need independent mathematical verification even for loss three.

## A pencil meeting a graph

Let $Y$ be the inverse image of a line $\ell'$ under the double cover of $\mathbb P^3$. It has arithmetic genus three. Fix a graph line $R$ over a four-contact line $\ell$. The conjugate is $R'$ and the inverse image of $\ell$ is $Y_0=R\cup R'$. Count either choice of $R$, giving $N=29504$ choices by the octic contact calculation. The residual quotient of $I_Y$ is $\mathcal O_R(j-1)$ with two coprime degree-$j$ entries. For distinct intersecting lines one obtains the plane through the lines at $j=0$, and for skew lines the disjoint union at $j=1$. Over $\ell'=\ell$ keep the full space of coprime pairs, including constant directions.

First integrate over $(H,\ell')$ with $H\supset\ell$ a plane and $\ell'\subset H$. For a generic reference line use the universal binary octic. For a prescribed partition of eight write it as a product of forms with exponents the distinct parts and degrees their frequencies. In the product of projective bundles the quotient by this product has rank eight. The code integrates its top Chern class times the appropriate degree of the tangent to quotient Chern ratio, using dimension equal to the length of the partition minus five. `splits` then inverts the triangular incidence counts. `correction_on_incidence` applies **before** this inversion.

For specialization of the reference line to $\ell$ use the following local models.

1. At each of the four contacts $p$, the plane $H_p$ tangent to the branch has one node in its double cover. Among lines through $p$ in that plane other than $\ell$, two are cusp directions and 47 have a second tangency. The remaining directions have Euler number $-48$. Indeed the double plane has Euler number 45, and marking a line through $p$ replaces a point by $\mathbb P^1$, giving 46. The corresponding curves have Euler numbers $-2,-2,-3$ and $Y_0$ has Euler number zero. Since the three strata have total Euler number one, the counts follow.
2. Near such a direction assume the constant coefficient is $u^2$, where $u$ varies along $\ell$, with the first derivative free and, at a cusp, the second derivative free. In factor coordinates the local equation becomes $u^2=\prod z_a^{m_a}$. The actual minus nearby Euler contributions for factor types $(2),(3),(2,1)$ at the contact are $1,2,-1$ respectively. A lone simple factor has no correction. Multiply by the number of splittings of the remaining roots.
3. Over $\ell'=\ell$ the parameter is $H\in\mathbb P^1$. For a choice of $m$ nodes to remain double use the first smoothing parameters $a_p(H)b(p)$ for a binary linear displacement $b$ and four distinct zeros $H_p$ of the linear functions $a_p$. The corrections for $m=0,1,2,3,4$ are $0,1,2,0,2$ per subset. For one or two equations each exceptional plane contributes one. For three, the central line of choices has Euler number two and the nearby compatibility determinant is quadratic in $H$ with two simple roots. For four the nearby fibre is empty.

The specialized integral of the marked series of $Y$ begins $(6,-592,-15588,13168,27528)$. The stratum $(2,2,2,1,1)$ gives $13752$ tritangent incidences per fixed graph. Two choices of torus weights give identical results.
## Marking the union

Use $t$ for one length. For a branch partition the factors for $Y$ are in [branch_lines.py](../fixed_msw/branch_lines.py). For distinct intersecting lines start with this incident integral minus twice $Y_0$ to remove the equal-line locus, and multiply by $(1-t)^{-2}$ for $R$. At their reduced intersection use the correction
$$
 \rho=t+(1-t)S/Q_Y .
$$
Here $Q_Y$ is the punctual series on $Y$ and $S$ is the part admitting a lift when the residual divisor on $R$ misses the intersection. In the dualizing sequence with kernel $\omega_Y$, lifts, when available, are affine. A divisor containing the intersection always lifts. At a smooth intersection $S=1$, so $\rho=1-t+t^2$. In the other cases use $y^2=x^a$. The local compatibility for the multiplier $y/x$ on the maximal ideal is the existence of $g$ in the quotient satisfying $y=xg$ and $x^{a-1}=yg$. For $a=2$, from length two on the two branches give $S=1+t+2t^2/(1-t)$. For $a=3$ one has $S=1+t+t^2$. Correct the smooth formula over the three exceptional direction strata above. For skew lines subtract the incident integral from all lines and add back one $Y_0$, then multiply by $t/(1-t)^2$.

For coincident lines use two punctured copies of $\mathbb P^1$, each with Euler number $-2$, with ordinary punctual series of the ribbon and the reduced line. The ribbon contributes $D_n=1+\lfloor n/2\rfloor$. At each of the four contacts an ordinary direction has planar local equation $x^2y=0$. Its punctual series $F$ counts monomial diagrams containing no $x^2y$. For the critical direction use the local ideal $(xz,y^2,yz)$ with dual generators $u,v$ and relations $zu=yv=0,\ yu=xv$. The torus downsets in $x^i u,z^j v,x^k yu$ have lengths $a,b,c$ with $c\le a$ and $c>0$ requiring $b>0$. The resulting series is $F+tD$, checked by enumeration.

Let $e(j,m)$ count coprime pairs taking the critical value at $m$ prescribed contacts, in Euler number. In the projective space of all pairs the integral is $\max(0,2j+2-m)$ under independence, using distinct values and excluding matching cross ratios at $j=1,m=4$. Remove the common divisor by stratifying according to its degree and which selected points it contains. The recursion `rat` gives
$$
 (e(j,0),\ldots,e(j,4))=
 \begin{cases}(2,1,0,0,0)&j=0,\\ (0,0,0,1,2-2j)&j\ge1.\end{cases}
$$
At fixed $j$ multiply $\sum_m\binom4m e(j,m)F^{4-m}(tD)^m$ by the two punctured factors and $t^j$. Thus $j\ge1$ first contributes at loss $j+3$. The local ideals and weights along those loci are part of the hypotheses.

## Isolated graphs and checks

A smooth double plane has Euler number 46. In the pencil through the graph there are 388 one-node fibres since $2\cdot46-388=-296$, including four singular on the graph. The two-mark numbers are 1127 on the smooth surface and 1081 on the nodal one, taking the punctual Euler number three at the node. In the nonfree graph chart at a node assume one additional generator for a one-point quotient and the same two-mark punctual count, from one semisimple quotient and a conic of curvilinear directions. The additional off-node factor is 44. Subtracting this chart from the primitive MSW coefficient gives the elliptic graph count
$$
 h_{1,1}[3]+N(2\cdot1127-388\cdot46+4\cdot44)=20975410304 .
$$
The one-point prediction $h_{1,1}[2]=292N$ is checked separately.

For rational graphs use the projectivized height construction in [ambient.py](ambient.py) with base degree three and a monic octic equation on the universal rational domain. The method uses [virtual localization](https://arxiv.org/abs/alg-geom/9708001). Subtract the integral over maps factoring through a fixed graph line, with the two $\mathcal O(-1)$ normal directions. Both integrals are calculated by the tree sum at two sets of weights. The difference is $1423720546880$.

We assume the remaining reducible strata have the following contributions. An attached graph at a tritangent normalization gives one by transverse evaluation with one smoothing killing the remaining obstruction. Two degree-one tails at distinct contacts of conjugate lines give $\binom42$ choices per graph. Here the model assumes a nonsingular smoothing matrix with zero diagonal and nonzero off-diagonal entries from the distinct normal directions. A degree-two cover attached at one contact is assigned zero, assuming that over its compact evaluation fibre the rank-two excess has a trivial line from the quotient of the ambient tangent by the two line directions. These transversality and excess claims and the exclusion of further components require review. Subtraction of $N(13752+6)$ then gives $1423314630848$ twisted cubics.

Use [the isolated product](factors.py) for the remaining graphs, removing choices containing both conjugates on one line, including a double and a single. The result shifted by two is `isolated` in the CSV. For the sum $T$ of the four marked pencil columns per graph the final value is `isolated` $-NT$. As an arithmetic diagnostic set $u=t/(1-t)^2$, let $A$ be the marked integral over all lines and $f_2$ the double staircase in the isolated product. For $D=T-uA+t^2(u^3-u f_2)$ the independently computed values obey
$$
 D_i-D_{4-i}=(i-2)(13752+6),\qquad 3\le i\le20,
$$
where negative indices vanish. This diagnostic supplies no coefficient and does not check the signed-weight hypothesis.

## Reproduction

Run `python octic_three.py --dest rebuilt/X8` in this directory. Use `read_shared.py X8 --octic-three 3` with the [usual input and output arguments](SHARED.md#use-with-the-modular-files) for the first new loss alone. Add `--bmt` for the enlarged support range. The unrestricted `--octic-three` switch uses the entire conditional series through loss twelve. `max_loss` specifies the last degree-three factor needed in each candidate row.
