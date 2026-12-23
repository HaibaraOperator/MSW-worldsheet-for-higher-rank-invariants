# A sextic ribbon pole opposite a cubic

[Data](../../../data/X6/X6.csv) · [Earlier calculation](SEXTIC_PAIRS.md) · [Code](sextic_pairs.py) · [Checks](verify.py)

These are the degree-one terms with $i=2r-1$ in ranks eight through ten. The computation stays at a single surface polynomial, using the [local Milnor-fibre comparison](PAIR_PROJECTION.md#local-weights-at-fixed-charge). No GV or PT numbers or jump between stability conditions are used. As elsewhere the geometric proof requires independent review.

| Model | $r$ | $d$ | $j$ | Power of $q$ | $\Omega=\overline\Omega$ |
|---|---:|---:|---:|---:|---:|
| X6 | 8 | 1 | 20 | $-2783/48$ | −1,067,297,261,579,033,283,968,442,336 |
| X6 | 9 | 1 | 22 | $-18221/216$ | 14,826,728,487,493,023,608,996,168,544 |
| X6 | 10 | 1 | 25 | $-7049/60$ | −2,048,876,373,223,042,096,784,194,726,200 |

## Three presentations

Write $V=m_r-r-1$, $q_0=V-i$, $N=7884$ and let $A_x=p*B_x$ be the signed factors from [the earlier sextic calculation](SEXTIC_PAIRS.md#presentations-and-widths). The [map test](CALCULATION.md#fixed-charge-map-test) leaves only the untwisted signatures $(x,x+1)$ for $x=0,1,2$ with extra losses $i,r-1,3$ respectively. The sign and width calculation there gives
$$
\begin{aligned}
 (-1)^{V-1}\overline\Omega_{r,-1}[j]
 &= q_0 A_1(i)+(q_0-r)N\sum_{t=0}^{r-1}(t+1)A_2(r-1-t)\\
 &\quad +(q_0-2r)\sum_{t=0}^3 B_2(t) A_3(3-t).
\end{aligned}
$$
Use the [degree-two pole through loss three](MARKED_POLES.md#formula-and-range) and the [cubic factor at three marks](CALCULATION.md#three-marks-on-a-linear-pencil-flag-q), which includes the primitive graph cubic. In particular $B_2(3)$ includes the minimal ribbon. The strict inequalities for the proper supports and the pole sections are checked by the program. Uniqueness on the hull follows as in [the neutral case](MARKED_POLES.md#formula-and-range). The highest new generator degree for a pole is five, so its complementary restriction to a competing curve is in twist at least three.

We will use the following form of the [finite-image identification](PAIR_PROJECTION.md#finite-image). For nested pole images $Q'\subset Q$ with finite quotient $J$, the natural triangle is $B_{Q'}\to B_Q\to J[-1]$. A map $J\hookrightarrow\mathcal O_X/A$ gives $J[-1]\to A$ with cone the inverse-image ideal $A'$. The cone of the composite $B_Q\to J[-1]\to A$ therefore has triangle
$$
 B_{Q'}[1]\to E\to A'\to B_{Q'}[2].
$$
The boundary is precisely $A'\to J\to B_{Q'}[2]$ by the triangle of a composition. This also identifies the boundary when $H^1(A'(r))$ is nonzero. For a larger pole with a component in common the same diagram works with $J$ of dimension one. This is used in the final step below.

## The ordinary degree-one ideal

Let $K=I_R/I_W$ have length $i$ on a graph ideal $I_R$. For a missed functional use the perfect quotient on each ordinary linear generator at degree $a=r-1$ as in [the projection argument](SEXTIC_PAIRS.md#projected-point-functionals). Here $i=2a+1$. The possibilities are a graph, an elliptic residual with at least $2a$ values, or a full pencil at $i=3(a-2)$, the latter only for $r=8$.

In the full-pencil case the linear generator uses all of $K$ on the Cartier divisor $Y$ of class $\mathcal O_P(a-2)$. For a projected line different from that of $R$, restriction to $I_R|_P(r)$ is onto by the pencil equations. The first cohomology of $I_R|_P(3)$ is zero. Indeed modulo finite torsion this is the ideal of at most one point twisted by three, and linear multiples in degree three separate that point. Thus restriction to $Y$ is also onto by the divisor equation, since $r-(a-2)=3$. If $R$ belongs to $P$, the Koszul relation with the quadratic graph generator forces the latter to vanish on $Y$. Its restriction to the elliptic component has only four zeros and $Y$ meets that component in length $2(r-3)>4$. This rules out the full pencil.

If an elliptic residual occurs on a linear generator, its perfect quotient uses all but at most one value. Another nonzero linear-generator functional must then have the same elliptic support. Indeed all the supports lie in the same dual cyclic scheme of length at most $i$. Two different elliptics are disjoint, and a graph meets an elliptic in at most four values. After multiplication by any generator of the elliptic ideal the functional kills the linear submodule and has at most one remaining value on the residual elliptic of $R$ in twist at least $r-6$, which is separated. Thus the entire functional factors through restriction to the elliptic. If this curve is the residual of $R$, the ordinary linear entries are killed by the quadratic graph equation on it, leaving at most the four contacts. Otherwise the projections are skew and the two linear entries with ambient multipliers reach all sections in twist $r$ on the elliptic. They separate $2r-1$ values. Both cases exclude an elliptic on a linear generator.

The remaining linear-generator case gives a unique graph as in [the previous degree-one argument](CHARGED_PAIRS.md#finding-a-unique-graph). Indeed the leftover length is at most $r-2<2(r-4)$ on the residual in twist $r-4$. If all the linear entries are killed from the start, the entire functional is on the residual elliptic of $R$ in twist $r-2$. The [elliptic quotient construction](SEXTIC_PAIRS.md#degree-one-and-the-elliptic-quotient) therefore applies with up to three surplus values. This identifies all generic images on an entire graph or elliptic curve. No other full image is possible for the cubic intersection. Its CM part is a pencil or an isolated graph cubic, and the latter is integral with no elliptic residual component.

## The cubic intersection

For a pencil $P$ marked on its ideal by at most three values opposite a degree-two pole $U$, use $H^{>0}(I_P\otimes I_U(r))=0$ from the Koszul resolution and restriction to $U$. For a minimal ribbon there are no marks. Otherwise use the two linear generators of the pencil with sections of $I_U(r-1)$. For $U$ elliptic the linear entries have degree $r-2$ available for their multipliers, and the residual on the graph has twist $r-5$. Both separate all three values, including a triple fibre in the first step. For conics and skew pairs even the quadratic entries suffice. If the intersection is instead the graph cubic, all loss has been spent and the pole is an unmarked elliptic residual. The cubic ideal has generators in degrees $1,2,3$ and relations through six by its lifted plane equation, sheet graph and sextic relation. The [unmarked tensor test](TWO_PAIRS.md#the-degree-two-tensor-and-weights) in these twists applies on the elliptic residual.

## A graph pole against a marked degree-two curve

Write $U$ for the graph pole with $t$ marks, $A$ for the marked intersection ideal and $b=r-1$ for the total extra loss. First consider CM intersections other than an elliptic curve. Use the full pencil of the pole $P_U=U\cup E_U$ as in [the marked pencil calculation](MARKED_POLES.md#partial-images-on-a-split-pencil). We need $I_C(r-1)$ to separate the marks on the ideal of the CM intersection $C$, and no map $A\to\mathcal O_{E_U}(2-r)$ with nonzero generic image.

* A graph conic or two skew graphs have generators through two and at most $b-1$ or $b-2$ marks respectively. The degree-$r-3$ multipliers suffice. The contacts with $E_U$ have length at most two or four respectively, so the length including marks is below $2(r-2)$.
* For a ribbon of characteristic $s\ge3$ with at most $b-s$ marks on a graph $L$, first use the products in $I_L^2$ containing an ordinary linear generator. The multipliers of degree at least $r-4$ separate the marked values. The remaining square lies on the residual elliptic in twist $r-5$ and the last ribbon quotient on $L$ has twist $r+3-s$, both sufficient by [the square filtration](RIBBON_PAIRS.md#double-lines). If $L=U$ the contact with $E_U$ has length at most eight by the square. The only borderline is $r=8,s=3$. For a minimal ribbon the images of the two linear generators in the conormal quotient $\mathcal O_U(1)$ are quadratics, and they cannot both vanish identically since they span generically. Thus at one of the four distinct contacts a linear generator has nonzero image in the quotient. At that contact the two ordinary generators span a line in the conormal fibre, by the sextic relation whose sheet coefficient vanishes there. A generator of the kernel therefore has a nonzero sheet coefficient. It restricts to a simple zero on $E_U$, improving the contact bound to seven. Even with four marks we are strictly below $2(r-2)$. If $L\ne U$ the curves are disjoint.

This leaves only the finite reverse maps in these cases.

### When the intersection is elliptic

Now let the CM intersection be $E$ with complementary graph $S$ in $P=E\cup S$. Separate first the ordinary linear entries of $I_E(r-2)$. If a multiplier in degree $r-3$ misses any value, [the graph bound](PAIR_PROJECTION.md#a-bound-on-missed-point-evaluations) requires all $r-1$ values on one graph. On $S$ an ordinary linear entry has at most four contact values by the relation with the degree-four residual generator. On a different graph the projections are skew and the entries span the full twist $r-2$, enough for $r-1$ values. The remaining quotient is on $S$ with twist $r-6$. Denote by $v$ its length. If $v\le r-5$ the marked tensor has no higher cohomology by the graph generators through two. Otherwise write
$$
 0\to A'\to A\to T=\mathcal O_S(-4-v)\to0 .
$$
Here $A'=A\cap I_P$ has at most $b-v\le3$ marks on the pencil ideal. Products of the pencil and graph generators with multipliers of degree at least $r-3$ separate them. Thus for the twisted dual $B_U$ of the unmarked pole,
$$
 \operatorname{Ext}^2(A,B_U)=\operatorname{Ext}^2(T,B_U)
   =\operatorname{Hom}(I_U,\mathcal O_S(2+v-r))
$$
with the lower Ext groups zero.

For $U\ne S$ this is the space of sections in degree $2+v-r$ on $S$. The nonzero projective choices occur at $v=r-2,r-1$. Include the pole defect by using the triangle from the marked $U$ to the unmarked pair $U\sqcup S$. Its quotient is $M[-1]$ with
$$
 M=(Q_{U,0}/Q_U)\oplus\mathcal O_S(-r-2).
$$
The map $\operatorname{Hom}(T,\mathcal O_S(-r-2))\to\operatorname{Ext}^2(A,B_U)$ is an isomorphism by the displayed duality, since $I_U$ restricts to the unit on $S$. It lifts to the marked reverse space by the direct sum in $M$. The kernel of projection to the unmarked reverse space is exactly $\operatorname{Hom}(A,Q_{U,0}/Q_U)$ by the finite triangle. Consequently the reverse maps with a nonzero generic term are precisely the combined maps to $M$ with second entry induced on $T$. Taking the kernel of such a map and the inverse image of its image in $Q_{U,0}\oplus\omega_S(-r)$ gives the [partial image on the two-component pole](MARKED_POLES.md#partial-images-on-a-split-pencil). The inverse uses the kernel and inverse image of the positive partial map on $S$. The map to the second summand factors through $T$ because the torsion-free restriction of $A$ to $S$ is the ideal of the four contacts with the additional $v$ values. Thus the construction covers the possible one extra mark on either side.

For $U=S$ the conormal is $\mathcal O_S(1)^2$. The space vanishes except at $v=b=r-1$, where there is a projective line of surjections to $\mathcal O_S(1)$. The kernels are precisely the unmarked minimal ribbons $Y$. The dual triangle from $I_Y\subset I_S$ has third term $\mathcal O_S(-r-3)[-1]=T[-1]$. Its boundary is the chosen conormal quotient by the displayed duality. A partial positive map from $\omega_Y(-r)$ to $\mathcal O_P$ is killed by the ideal of $S$, since its image is supported on $S$ in the reduced pencil. It factors through $T$ and lands in the ideal $\mathcal O_S(-4)$ of the contacts. Its divisor has length $r-1$. This recovers the reverse choice, including the ribbon parameter. In both cases the composition triangle above identifies the same complex on both sides and hence the same local weight.

## Checks

The verifier uses the lower degree-three coefficients, including loss three, and recovers the degree-two terms through loss $r-1$. At losses $r-2$ and $r-1$ it first subtracts the line and pencil contributions with zero and one extra mark. The resulting cross-sector calculation matches all three entries. Their multicover contributions vanish. At the next grade the cubic ideal and the degree-two pole would both require fourth-loss calculations.
