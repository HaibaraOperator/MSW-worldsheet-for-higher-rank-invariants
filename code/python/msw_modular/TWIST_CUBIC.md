# A rank-five section test at the third twist

[Audit](TWIST.md) · [Calculation](twist_cubic.py) · [Checks](verify_twist.py) · [Combined tables](COMBINED.md)

Six rank-five candidates had no usable parameter in the first rank-one tilt comparison. These ordinary sheaf tests exclude the offending maps at the original polynomial. They recover one numerical value and five curve equations from geometry. The optional GV substitution makes the other five numerical too. No curve count or wall-crossing identity enters the exclusions.

| Model | $(d,j)$ | Required $\chi(V)$ | Rank-three loss at most | Unstable cubic ceiling | Torsion section ceiling | Final filtration ceiling |
|---|---|---:|---:|---:|---:|---:|
| [X5](../../../data/X5/modular/twist_cubic.csv) | $(2,23)$ | 13 | 1 | 12 | 12 | 10 |
| X5 | $(3,22)$ | 14 | 1 | 12 | 12 | 11 |
| X5 | $(3,23)$ | 13 | 2 | 12 | 12 | 11 |
| X5 | $(4,23)$ | 14 | 3 | 13 | 12 | 12 |
| [X6](../../../data/X6/modular/twist_cubic.csv) | $(1,13)$ | 11 | 0 | 10 | 8 | excluded earlier |
| X6 | $(2,14)$ | 11 | 1 | 10 | 8 | excluded earlier |

The same calculation applies to all three possible torsion degrees. It keeps the [fixed-map hypotheses](TWIST.md) and the [filtered projection bounds](../fixed_msw/CALCULATION.md#filtered-projection-for-small-ranks). As in the earlier work $k=5,3$ on X5 and X6. Write $D(A)=H\mathrm{ch}_2(A)$, and call $c_1(A)/H$ the degree for a sheaf of positive rank or of dimension two. A positive-rank slope is degree divided by rank. For a surface use $D$ divided by $k$ times degree.

## The proposed source

Here $r=5$, $x=0$, $n=5k+d$. In [the normalized notation](TWIST.md#one-test-for-all-three-remaining-reverse-maps) set
$$
 V=W(3),\qquad b=h-3=\frac12+\frac{d}{5k},\qquad
 g=D(V)=-k/2-d,\qquad L=M+m_3-3n .
$$
Then $V$ has rank one, degree three and $\chi(V)\ge L$. Its surface torsion has degree $v\le2$ and slopes at most $-b$. Its torsion-free quotient is $I_Y(3-v)$. The lower bound $-b$ holds on every pure surface quotient with kernel of rank-one slope greater than $-b$. The first step excludes all sections, the second forces one.

## A section of generic rank one

Its quotient $B$ is pure of dimension two. Indeed the inverse image of a lower dimensional subsheaf would be torsion free of rank one and determinant zero, containing the unit. Its double dual is the unit, so there is no such nonzero subsheaf. Every surface quotient of $B$ has slope at least $-b$ because its kernel in $V$ contains the unit with generic rank one.

Sum the [surface Euler bounds](TWIST.md#rank-one) over the possible decreasing ordinary slope factors of $B$ with degree three and total second character $g$. Each unstable bound is too small. If semistable, $B(-1)$ has folded degree $k-d$ in rank three. The [projection test](../fixed_msw/projection.py) forces a section of its Cohen–Macaulay hull at every loss from zero through the tabled ceiling. Thus some finite-colength ideal $I_Z(1)$ maps nontrivially to $B$ and lifts to $V$, since $\mathrm{Ext}^1(I_Z(1),\mathcal O_X)=0$.

A lifted map into the torsion would have image of degree one or two and slope at least zero, impossible. A generic rank-one lift is injective. Its quotient, after removing any lower dimensional part, has degree two and slope at most $-1/2-d/(2k)<-b$. This contradicts the quotient bound.

## A section in the torsion

A degree-one image has slope $-1/2>-b$. Thus $v=2$ and the section gives $\mathcal O_D\subset T$, with $T$ the torsion and $D$ a quadric. Write $y=\deg Y$. The torsion slope forces $0\le y\le 3d/5$. The quotient $U=T/\mathcal O_D$ has degree $z=k-d+y$ with $0<z<k$. It is pure because finite subsheaves lift across $\mathcal O_D$ by depth. The map
$$
 \mathcal O_D(2)\longrightarrow \mathcal Ext^2(U,\mathcal O_X)
$$
is surjective away from finitely many points by purity of $T$. Its image is $\mathcal O_C(2)$ for a pure curve of degree $z$. Dualizing gives $U\subset\omega_C(-2)$. A nonzero section here would give a subcurve of degree $a\le z$ with $2P(a)\ge2a$ by duality. Indeed the image would be a cyclic subsheaf and dualization would give a surjection from $\mathcal O_C$ onto its twisted dual. In the same way $h^2(I_Y(1))=0$ since $2P(a)<a$ for $1\le a\le y$.

It follows that $h^0(T)=1$. By Serre duality $h^2(T)$ is at most $m_2-1-3$ since restriction from the quadric to $C$ has rank at least three. Two independent linear forms on a positive-dimensional reduced component give three independent quadratic products by finiteness of the projection. With every section in $T$ we obtain $\chi(V)\le h^0(T)+h^2(T)+h^2(I_Y(1))\le m_2-3<L$.

## An extension with many trivial summands

Without sections $h^2(V)\ge L$. Use $L$ independent extension classes to form
$$
 0\longrightarrow \mathcal O_X^L\longrightarrow A\longrightarrow V\longrightarrow0 .
$$
Then $\mathrm{Hom}(A,\mathcal O_X)=0$. All ordinary slope factors of the torsion-free part have positive degree by the [extension argument](ORDINARY_AXES.md). In fact a last quotient of nonpositive slope would have to be generated generically by the trivial summands at slope zero, giving a map to the unit.

Write $N=L+1$ and let $j$ be the degree of the torsion of $A$. This torsion injects into that of $V$. The torsion-free quotient has rank $N$, degree $3-j$ and second character at least $g+jkb$. For $0\le j\le2$ this exceeds the [ordinary semistable ceiling](../fixed_msw/bounds.py) of the indicated rank and degree. Thus there is a last ordinary quotient $T$ of degree one or two. Write $t$ for its rank.

### Last degree one

Here $t>N/3$. If the trivial summands have image of rank $t-1$ in $T$, their cokernel is a rank-one quotient of $V$. Degree comparison forces $v=2$, cokernel $I_Y(1)$ and a trivial image. Then $D(T)=k/2-y>0$, impossible.

Otherwise their image $R$ is generically full. If its degree is one, $T/R$ has dimension at most one. Hence $\mathrm{Hom}(R,\mathcal O_X)=0$ by Ext vanishing. A generated rank-$t$ torsion-free sheaf of determinant $H$ with this property satisfies $t+1\le m_1$. Indeed $t+1$ general generators span off a locus of codimension at least two by the rank degeneracy count. Their maximal minors are independent. A constant dependence would give a nonzero map to the unit off that locus and hence on $R$ by normality. Here $t>m_1-1$.

If $R$ has degree zero then $R=\mathcal O_X^t$ by generation and determinant. The quotient $Q=T/R$ is pure of degree one since a lower dimensional subsheaf would lift to $T$. Its slope is at least $-b$ as a quotient of $V$ with kernel the image of $\ker(A\to T)$ of positive ordinary rank and positive torsion-free slope. The lattice and ordinary bound on $T$ now force $D(Q)=-k/2$ if feasible. There must be $t$ independent extension classes of $Q$ by the unit. By duality their dimension is $h^2(Q)$, at most the [primitive section bound](SECTION_AXES.md) at degree $k$. This is only 4 on X5 and 3 on X6, less than $t$.

### Last degree two

This requires $j=0$. Write $P_0=\ker(A\to T)$, of degree one and rank $a=N-t<N/3$. It is ordinary stable. Write $D=D(P_0)$, $D_T=g-D$. The two refined ordinary bounds give $a\le3$, $D>-k/2$, $D_T\le-k$ in every surviving trial. On X6 none survives.

The image of $P_0$ in $V$ has rank one. An image of surface degree $s=1,2$ would give $D\le k(s-1)^2/2-bks$ by bounding the kernel inside the trivial bundle, strictly less than $D$. A zero image also contradicts positivity. Put $K=P_0\cap\mathcal O_X^L$ and $Q=\mathrm{coker}(P_0\to V)$. Then $K$ is reflexive as the kernel of a map from a bundle to a torsion-free sheaf, and
$$
 0\longrightarrow K\longrightarrow\mathcal O_X^L\longrightarrow T
 \longrightarrow Q\longrightarrow0 .
$$
Write $-\ell$ for the degree of $K$, $w=2-\ell$ for that of $Q$ and $C=D_T+D(K)$. We have $0\le\ell\le2$ and $C\ge-bkw$ by the quotient bound.

Split off the trivial summands of $K$. Each section splits since it defines a constant vector in the trivial bundle. At rank two any slope-zero first factor is a saturated reflexive line and splits in this way. The remaining kernel is zero, $\mathcal O_X(-\ell)$, or a semistable rank-two sheaf. In the last case its second character must meet $D(K)\ge-bkw-D_T$. Only $\ell=2$ at $D(K)=k$ survives the ordinary bound. Then $K=\mathcal O_X(-1)^2$. To see this, $E=K(1)$ is reflexive with determinant zero and second class of degree zero, so $\chi(E)\ge0$ by self-duality and the finite first Ext sheaf. In the stable case the [section argument](TWIST_SECTIONS.md#stable-case) forces a section of $E(1)$ and a degree-$k$ curve with $g(C)-1\ge k$ and no linear equation. The first-equation ceilings exclude this. In the strictly semistable case the rank-one factors have no curve or point loss and the extension splits.

Remove the same trivial summands from $P_0$ by taking the quotient, called $P'$. This quotient has no torsion. A surface torsion piece would leave a positive-rank quotient of degree zero. A lower dimensional piece would lift through the trivial summands. It still has positive rank and every ordinary factor has positive degree, so $P'$ is stable of degree one. It has no sections since $V$ and the remaining kernel have none. Thus $\chi(P_0)=\chi(P')\le h^2(P')$. For a proposed value $p$ of the latter, the independent extension test requires $D$ at most the ordinary degree-one bound in rank $\mathrm{rk}(P')+p$.

For $w=2$ the quotient $Q$ is pure by lifting through a trivial bundle. For $w=1$ the lattice leaves less than one unit of curve degree and a point would lift through the displayed presentation. Sum the surface bounds as in the cubic case. For $w=0$ the nonempty curve case has kernel $\mathcal O_X(-2)$ after cancellation. As in [the rank-two estimate](TWIST.md#rank-two), dual generation gives $\chi(Q)\le P(C)-2C$. In all cases
$$
 \chi(V)=\chi(P_0)-\chi(K)+\chi(Q)<L .
$$

The [filtration table](../../../data/X5/modular/twist_filtration.csv) gives the 22 remaining trials, each checked for the three torsion degrees. The columns `h2`, `negative` and `surface` give the three upper summands, including the curve case in the last column. Run [the audit commands](TWIST.md#reproduction) to reproduce both ledgers. The verifier independently enumerates the degree-one prefixes and recomputes the ordinary and surface bounds.
