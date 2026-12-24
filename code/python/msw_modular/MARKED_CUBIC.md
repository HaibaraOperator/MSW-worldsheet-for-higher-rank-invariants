# One mark on a cubic matrix for X5

[Guide](README.md) · [Generator](marked_cubic.py) · [Terms](../../../data/X5/modular/marked_cubic.csv) · [Plane lists](../../../data/X5/modular/cubic_profiles.csv) · [Unmarked calculation](../fixed_msw/CUBIC.md)

We obtain the following **conditional** input, flagged `MC`. It uses a generic smooth quintic, the fixed-polynomial projection and stability results in the [direct calculation](../fixed_msw/CALCULATION.md), and the local critical-locus comparison described below. In particular it assumes that this comparison applies to the auxiliary complexes on the repeated-line locus with their intrinsic weights. It should be reviewed independently. No curve invariant table or change of stability chamber is used.

| Rank | Degree | Grade | Exponent | Integer and rational index |
|---:|---:|---:|---:|---:|
| 3 | 0 | 6 | $-47/8$ | 1,664,148,176,200 |

Write $V=h^0(\mathcal O_X(3))=35$, $N=2875$ from the Grassmannian integration in [geometry.py](../fixed_msw/geometry.py), $e=e(X)=-200$ and $p_6=[t^6]\prod_{j\ge1}(1-t^j)^{-je}=58,836,898,000$. Since $\chi=29$ is prime to three the multicover vanishes. The proposed formula is
$$
 (V-6)p_6+(V-9)N^2(e+4)+e M_5,\qquad M_5=1204.
$$

| Term | Signed contribution |
|---|---:|
| Surface unit with points | 1,706,270,042,000 |
| Ordered pairs of lines, one mark | −42,121,625,000 |
| Marked matrices, including zero determinants | −240,800 |

The last term includes all marked skew matrices. The explanation of why they enter once is important, since the repeated line has an extra extension even before the mark.

## Exhausting the hulls

Take the Cohen–Macaulay hull $F$. A unit section in either orientation gives the surface unit by the proper-image slope inequality and depth. Otherwise consider the [plane lists](../../../data/X5/modular/cubic_profiles.csv) from `profiles(5,3,0,6)`. The dual orientation reverses them and sends $(a,p)$ to $(a,-6a-p)$. Eight have zero slack. In these, the integral-slope factors are sums of line bundles. The only other factors have rank two and half-integral slope. At equality they are twists of $\Omega^1_{\mathbb P^2}(1)$. One way to see the latter is to normalize to $c_1=-1,c_2=1$. A section after twisting by one exists by Euler characteristic and has no divisorial zero by stability. It gives an extension of the ideal of a point twisted by one by the unit. The unique nontrivial class gives the Euler sequence bundle, and the split class violates stability.

In the twist by one the nonnegative-slope terms come first and have no first cohomology, by the Euler sequence. Their sections therefore lift through the filtration. All subsequent terms have no sections. For twist two it suffices to use the sum of the individual dimensions as an upper bound. In at least one orientation $G=F(1)$ therefore has three independent sections and $h^0(G(1))\le12$. The ninth list consists of $(3,-3i)$ for $1\le i\le5$, with one unit of slack. The two extremal factors cannot both lose a unit. An unchanged first factor gives the three sections directly, and an unchanged last factor gives them by duality. For the upper bound at twist two, an integral-slope semistable plane factor normalized to zero slope has at most its rank in sections, and at most three times its rank after twisting by one. Indeed, at defect one, Riemann–Roch and vanishing of second cohomology give at least $a-1$ sections in rank $a$. Their image is trivial, since it is generated with degree zero and the ratios of its maximal minors are constant. This also gives generic independence. The image is saturated by semistability in codimension one and by depth at points. The quotient is the ideal of one point. The stated bounds follow after either twist.

Thus there are at least three independent linear relations on a three-dimensional space of sections. Apply [the span and minors argument](../fixed_msw/CUBIC.md#the-three-linear-relations), which uses only slope and the degree of the image until the last Hilbert polynomial comparison. A nonzero determinant identifies the image with the full matrix cokernel. Its first two nonzero Chern characters equal those of $G$, so any missing quotient is finite. Its Euler characteristic already equals that of the unmarked hull at loss five. Hence this case is possible only at loss five on the hull, with one point removed. Dualizing such a hull transposes the presentation. The other case is the Koszul relation space on three independent linear forms. A finite base would give a section by depth. The remaining case gives a map from the ideal of a line $L$ in $X$.

The map has full image generically by the [proper-image test](../fixed_msw/CALCULATION.md#reduction-to-a-map-of-a-line-ideal). Indeed $(3-a)/2>1/(5a)$ for $a=1,2$, also the strict stability check for the resulting pair. [Intersection and sum with the unit](../fixed_msw/CALCULATION.md#separating-the-two-cases) give the two lines $L,U$, with minimum cost five. The allowance of one includes a possible defect in the sum. The opposite orientation is also a line presentation. On the determinant surface $P$ one has $F\subset D_U=\mathcal Hom_P(I_{U/P},\mathcal O_P)$, so dualizing gives the inclusion $I_{U/P}\subset F^\vee$. Thus the two orientations do not count two copies of each hull.

## The three presentations

For the two-line part use the [presentation and notation](../fixed_msw/PAIR_PROJECTION.md#recovering-the-presentation)
$$
 A\subset I_L,\qquad Q_0=\mathcal O_U(-5),\quad Q=Q_0(-D),\quad
 B_D=R\mathcal Hom([\mathcal O_X\to\mathcal O_U(D)],\mathcal O_X)(-3).
$$
Here $\ell=\operatorname{length}(I_L/A)$ and $t=\deg D$ satisfy $\ell+t=1$. The arrows are $B_D\to A$ with nonzero cubic equation. The unmarked object $B_0$ is the twisted dual of $I_U$. The arrows recover the sheaf as a cone. The uniqueness argument uses $\operatorname{Ext}^i(A,B_D)=0$ for $i<2$. For $B_0$ this follows from the vanishing in degrees at least two of $A\otimes I_U(3)$. For $B_D$ apply the triangle
$$
 B_D\longrightarrow B_0\longrightarrow (Q_0/Q)[-1]\longrightarrow B_D[1].
$$
The same test works with any test line in place of $L$. This recovers the hull's first line uniquely and then the modified intersection, second line and divisor. Ordered pairs already include the reversed pair when the sheaves differ. The unit case uses $A=I_Z$, $|Z|=6$, $B=\mathcal O_X(-3)$.

We use the [local critical-germ identity](../fixed_msw/PAIR_PROJECTION.md#local-weights-at-fixed-charge) on these two presentations. At each fixed pair of objects put $p=\dim\operatorname{Hom}(B,A)$ and $q=\dim\operatorname{Ext}^2(A,B)$. Integration over the two opposite projective spaces of extension classes, positive minus negative, gives $(-1)^{p-q-1}(p-q)\nu_A\nu_B$. This is a local comparison by the common blowup of the arrow variables. The required widths are $29$ and $26$. The point-ideal integral at length six is $p_6$. The marked-line integrals are $-(e+2)$ on the ideal side and $-2$ on the divisor side. Thus the two differences give precisely the first two terms of the table. One must still **add the negative spaces and remove the positive zero equations**.

For the third presentation the matrix has size three, five arrows, and a nonzero target covector at the point killing the evaluated matrix. Use [the marked stability test](../fixed_msw/CUBIC.md#the-marked-matrix-germ) on square subrepresentations. The same proof applies with one more arrow since the first arrow can still be taken as evaluation. The full incidence has dimension $3+2+45-3-17=30$ and positive sign. At fixed point, `flag_polynomial(5)` counts it by alternating flags. The independent calculation `exclusion(5,q)` subtracts a common kernel, a proper total image and the unique bad two-plane, then removes the maximal equal subrepresentation killed by the covector. It agrees with the flag polynomial at 31 distinct values and by finite differences at one. Its value is $1204$. Both calculations give $253$ at four arrows, reproducing the marked X6 and X8 rows.

This calculation includes zero determinants. A semistable matrix of size three and zero determinant is the skew Koszul matrix $B(x)$ associated with a line in $\mathbb P^4$ by [the minors test](../fixed_msw/CUBIC.md#nonzero-determinants-and-the-matrix-logarithm). It is stable. A marked skew matrix represents the fibre of a nonzero morphism
$$
 C=[\mathcal O_X(-2)^3\xrightarrow{B(x)}\mathcal O_X(-1)^3]
 \longrightarrow k_p ,
$$
with the target bundle of $C$ in degree zero. As with ordinary matrices the marked germ has positive weight. In more detail, $\operatorname{Hom}(C,C)$ is scalar by stability and $\operatorname{Ext}^1(C,C)$ consists of the matrix variations modulo frames. This follows from the two-term complex and the vanishing of intermediate line-bundle cohomology. Variation surjects onto $\operatorname{Ext}^1(C,k_p)$ since the covector is nonzero and the entries evaluate freely. Also $\operatorname{Ext}^1(k_p,C)=0$ by duality and the amplitude of $C$. The [tangent argument for the fibre](../fixed_msw/CUBIC.md#the-marked-matrix-germ) therefore applies also to this complex. For a fibre $K$, any first-order deformation lifts to a deformation of the map, since $\operatorname{Ext}^1(C,C)\to\operatorname{Ext}^1(K,C)$ is onto by duality of the variation map. The lift is unique modulo frames since $\operatorname{Hom}(K,C)=\operatorname{End}(C)$ and the point quotient is onto on degree-zero cohomology. The marked incidence is smooth with this tangent space. This is the local weight used when identifying the missing skew matrices with the auxiliary arrows.

## Accounting for zero equations

The unmarked tensor $I_L\otimes I_U(3)$ has $h^1=0$ for distinct lines and $h^1=1$ on the diagonal, with no higher cohomology, by [the cubic calculation](../fixed_msw/CUBIC.md#ordered-lines-on-x5). This exception to the higher-rank vanishing is essential. A single mark on $I_L$ leaves the first cohomology unchanged. Indeed the unmarked sections map onto the values in $(I_L/A)\otimes I_U(3)$ using products of linear generators and a linear form nonvanishing at the point. The possible Tor term is finite. Thus the extra negative class survives when $\ell=1$. When $t=1$ the above triangle gives
$$
 0\longrightarrow \operatorname{Hom}(I_L,k_p)
 \longrightarrow \operatorname{Ext}^2(I_L,B_D)
 \longrightarrow \operatorname{Ext}^2(I_L,B_0)
 \longrightarrow \operatorname{Ext}^1(I_L,k_p).
$$

First cancel the ordinary terms.

* A positive zero equation gives a nonzero map $Q\to\mathcal O_X/A$. If its image is finite it exchanges a length-one mark on $A$ for the corresponding negative arrow in the **first** space $\operatorname{Hom}(I_L,k_p)$ displayed above. This is the [finite-image correspondence](../fixed_msw/PAIR_PROJECTION.md#finite-image). In this use the correspondence takes only that subspace.
* If its image is generic, it gives a negative unit arrow supported on a line contained in $X$. Conversely, as in [the generic-image correspondence](../fixed_msw/PAIR_PROJECTION.md#generic-image), use the entire intersection with the line, of length five or six. A projective functional on that intersection annihilating cubics gives the section cutting $D$, including when it has a zero at the mark. These two correspondences identify the complexes and thus their weights.
* Every remaining negative unit arrow is supported on a line **not contained** in $X$. Indeed a perfect quotient of a length-six algebra with a functional killing cubics is collinear and has length at least five by [the ordinary coordinate argument](../fixed_msw/PAIR_PROJECTION.md#ordinary-coordinates). Its line is unique. On such a line the whole intersection $Y$ with $X$ has length five, so the functional is the unique projective one on $Y$ and $I_Z$ is a colength-one ideal inside $I_Y$. The Koszul resolution gives $\mathcal O_X(-3)[1]\to C\to I_Y$ with the unique nonzero connecting class up to scale. It is nonzero since $C$ is simple. Pulling back along $I_Z\to I_Y$ gives exactly this negative arrow by the surjection on missed values, or equivalently the fibre of $C\to I_Y\to k_p$. All maps $C\to k_p$ factor uniquely in this manner for this line.

It remains to check the skew matrices with their line contained in $X$. Here take $U=L$. There is a triangle
$$
 B_0[1]\longrightarrow C\longrightarrow I_L
 \xrightarrow{\beta} B_0[2].
$$
In fact the row $x^t$ gives $C\to I_L$. Its fibre has cohomology $\mathcal O_X(-3)$ in degree $-1$ and $\mathcal O_L(-5)$ in degree zero. This follows by restricting the ambient Koszul resolution, where the extra Koszul homology is the Tor from the quintic equation. The connecting class is nonzero. Locally the three generators can be put in the form $(a,b,0)$ for a regular pair, and the fibre reduces to the truncated resolution $[\mathcal O^2\to\mathcal O]$ with row $(a,b)$, which gives the generator. Globally the class lies in $\operatorname{Ext}^2(\mathcal O_L(-5),\mathcal O_X(-3))\simeq\mathbb C$. This identifies the fibre with $B_0[1]$. The arrow $\beta$ is nonzero by simplicity of $C$, hence spans $\operatorname{Ext}^2(I_L,B_0)$.

There are two disjoint possibilities for the mark on $C$.

1. It factors through $I_L$. Its fibre is the negative extension for $A=\ker(I_L\to k_p)$ and $B_0$. The restriction of $\beta$ stays nonzero by the isomorphism on the first tensor cohomology above. This gives exactly the additional negative point over each such marked ideal.
2. Its restriction to $B_0[1]$ is nonzero. This requires $p\in L$. At $p$ the matrix has zero value, so $\dim\operatorname{Hom}(C,k_p)=3$ whereas $\dim\operatorname{Hom}(I_L,k_p)=2$. The restriction onto $\operatorname{Hom}(B_0[1],k_p)=\mathbb C$ is surjective. In particular the final map in the displayed extension sequence is zero. Fixing the scale on the restriction, its lifts to $C$ form an affine space under $\operatorname{Hom}(I_L,k_p)$. Taking fibres gives exactly the lifts of $\beta$ to $\operatorname{Ext}^2(I_L,B_D)$, with the same translation action by the connecting homomorphism. These are the projective negative classes outside the subspace already used in the finite-image cancellation.

This identifies the remaining negative arrows, with their common complex germs, with all and only the marked skew matrices. Thus they restore precisely the zero-determinant part of the matrix count. The width term for the ordered lines remains separate.
