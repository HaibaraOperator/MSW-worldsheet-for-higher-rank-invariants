# Three linear relations at a graph line

[Two orientations](DUAL.md) · [Code](graph_nets.py) · [X6 pieces](../../../data/X6/modular/dual_graph_nets.csv) · [X8 check](../../../data/X8/modular/dual_graph_nets.csv) · [Rank three](CUBIC_LIFTS.md)

For X6 this gives a geometric prediction for $B_8(3)$ and hence for the last shared curve input in the new rank-three calculation. The X8 computation checks a previously available factor. No GV, PT or external index is used here.

| Model | Degree | Loss | Ordinary hyperplane sum | Proper minors | Fibre defect | Residual defect | Total |
|---|---:|---:|---:|---:|---:|---:|---:|
| X6 | 8 | 3 | 10,765,511,760,816 | −15,768 | −15,768 | −47,304 | 10,765,511,681,976 |
| X8 | 5 | 2 | −85,824,829,952 | 59,008 | 59,008 | 177,024 | −85,824,534,912 |

**Hypotheses.** In addition to the [residual construction](BOUNDARY.md#hyperplane-flags-at-fixed-curve-polynomial), assume the following for the signed integral on a general smooth cover.

1. On the part with no large hyperplane cut, the section-free profiles below are exhausted by the nets of relations described here, once per graph and net. Proper minors have the smooth six-dimensional sign before the loss normalization. This includes any strata of repeated components with nonvanishing weight.
2. The two common-factor strata restore exactly one missing evaluation with the same normalized sign. All other defects of the ordinary flags cancel with their opposite presentations at this fixed polynomial. This includes incidence on a ramified fibre or a singular hyperplane and collisions of the mark with the residual curve. The finite tests bound the numerical possibilities. They do not prove this identification of local weights or the exhaustiveness of the net description.

## Why these profiles occur

Let $k=3$ on X6 and $2$ on X8, $n=3k-1$, $i=k$, $v=P_n-i$. In the hyperplane formula take $a=k-1$. The upper bounds for a first equation of degree at least three outside these flags are strictly below $v$. A first quadric with unstable ideal has a hyperplane part with residual $x<(n-k)/2$ and so is already covered. The semistable quadric bound is $v+1$.

On a quadric $Q$ put $F=I_{C/Q}(1)$. Its sections vanish by minimality. A section of the quadric dual of $F$ must have full image by slope. It then identifies $F$ with an ideal of degree $k-1$. The inclusion into $\mathcal O_Q(1)$ is ordinary since $2P_b<b$ through degree $k-1$, so this is on the hyperplane side as well. For the remaining, section-free case the [plane test](../fixed_msw/projection.py) gives just one rank and degree list for the dual, with zero slack.

| Model | Plane list | Residual degrees $b$ still possible for a semistable reverse restriction |
|---|---|---|
| X6 | $(2,-1),(2,-4),(2,-8)$ | 0, 2 |
| X8 | $(2,-1),(2,-8)$ | 0, 1 |

In particular this new locus cannot carry a further point. For the last column use the [stronger restriction bound](DUAL.md#restriction-to-one-hyperplane) for a sheaf killed by one linear equation. No unstable reverse restriction survives beyond the ordinary flag cutoff. The last column lists $b$, which need not equal the chosen flag degree $x$.

## The linear system

Let $R$ be a graph line over $L\subset\mathbb P^3$, with linear coordinates $s,t$ on $L$ and equations $x,y$ cutting out $L$. Write $N$ for the graph count and $A$ for the kernel of $\mathcal O_X^2\to\mathcal O_R(1)$ given by $(s,t)$. A candidate for the first plane term is the kernel of two linear generators of the line bundle on the projected line. The elementary modification of a two-column presentation along $R$ leads to $A$. In particular
$$
 H^0(A(1))=W=\langle (x,0),(y,0),(0,x),(0,y),(t,-s)\rangle .
$$
Let $V\in\mathrm{Gr}(3,W)$ and use the three columns as a two-by-three matrix of linear forms. If its maximal minors have height two, their curve $D$ has the linear syzygy resolution with three quadrics and two cubic relations. Its dualizing sheaf maps onto $\mathcal O_R(4)$ by construction. Duality gives a subsheaf $\mathcal O_R(-6)\subset\mathcal O_D$ and the residual curve has
$$
 \deg C=3k-1,\qquad -\chi(\mathcal O_C)=2m_3-3m_2-5=v .
$$
The graph is counted with its given lift, including the choice of sheet.

To count the complement, let $U\subset W$ be spanned by the first four vectors. If $V\subset U$, it is cut out by a two-by-two functional. The minors have common factor precisely on the rank-one quadric of functionals, of Euler number four. Otherwise $V\cap U$ is a pencil. The fifth column direction can be shifted by an affine plane. If the determinant of the pencil is nonzero, a common factor must divide the two pencil columns themselves, since the remaining column restricts to the Koszul relation on $L$. This gives $V\cap U=h\,\mathbb C^2$ for a linear equation $h$ through $L$, with Euler number two for the choices of $h$. If the determinant is zero, the pencil has a common constant target direction. Its Euler number is also two. This leaves $\binom 53-4-2-2=2$ for height two.

As an algebra check the program enumerates all three-spaces over the fields of orders two and three. It tests the rank of the cubic multiples of the maximal minors, giving respectively $(122,12,21)$ and $(1122,36,52)$ at ranks $10,9,7$. This enumeration checks the strata counts independently of the complex Euler calculation.

## The restored choices

* The common $h$ multiplying two independent target vectors leaves three linear equations. The other two cut a base point off $L$ in the plane $h=0$. The marked fibre there is the full length-$k$ inverse image. In degree three the available sheet powers on this fibre give only $k-1$ independent values. The Euler number is two, from the planes through $L$ with an affine choice of point.
* The remaining common-factor nets have two residual equations. Write $C_L$ for the inverse image of $L$. The residual curve is complementary to $R$ in $C_L$, and the missing mark is a point $p$ of $R$ in a hyperplane through $p$. In the sextic case a quadratic through the complementary double cover cannot contain the sheet variable, hence vanishes on the projected line. In the octic case the quadrics already come from the base. For each $p$ there are three choices in Euler number, including the planes containing $L$. This gives $2\cdot3=6$, the sum of the common target and rank-one functional counts.

The loss normalization multiplies these intrinsic weights by $(-1)^k$. Thus the total extra term under the stated assumptions is $(-1)^k 10N$. With $N=7\,884$ on X6 the [rank-three equation](CUBIC_LIFTS.md) gives $\Omega(3,1,5)=10B_8(3)-107\,485\,001\,240\,760=170\,115\,579\,000$. The X8 check uses $N=29\,504$.
