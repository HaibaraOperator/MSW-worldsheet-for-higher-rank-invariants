# The rank-two middle sector with three marks

[Coverage](COVERAGE.md) · [Calculation](CALCULATION.md) · [Generator](marked_square.py) · [Verifier](verify.py)

This note gives the argument for the three `S3` entries. It uses the fixed-polynomial interpretation and the generic hypersurfaces in [the main calculation](CALCULATION.md). All point counts are internal to that calculation. No chamber change or input curve series is used. The local geometry is a research argument subject to review.

| Model | $r$ | $d=k$ | $j$ | Power of $q$ | $\overline\Omega=\Omega$ |
|---|---:|---:|---:|---:|---:|
| X5 | 2 | 5 | 4 | $-19/12$ | 460,250 |
| X6 | 2 | 3 | 3 | $-3/4$ | 759,169,980 |
| X8 | 2 | 2 | 3 | $-5/6$ | 748,974,840 |

Write $k=H^3$, $S=H^0(\mathcal O_X(1))$, $s=\dim S$, $e=\chi_{\rm top}(X)$ and $h=h_{1,0}[3]$. Here $E=k/4+3$ and $\chi=2s-3$ is odd. There are no equal-polynomial splittings or integer-index corrections at this charge.

## The two hull types

Use the [two-mark argument](CALCULATION.md#marked-square-flag-s2). A slope-semistable Cohen–Macaulay hull has cost at most three. At costs zero and one the lists for a hull without sections are empty. At costs two and three the only possible profile consists of $(2,-2jw)$ for $0\le j<k$, with slack zero or one. The top plane bundle $A$ has no maps to the unit by the kernel argument there. After twisting each lower factor to slope zero its second Chern class is at most one. A semistable rank-two plane sheaf with those invariants has a section by Riemann–Roch and the vanishing of its second cohomology. Saturation and the quotient give rank-one ideals of degree zero. Thus both coordinate actions preserve $A$. Even the first possible exit, by a drop of $w$, would require a map to a degree-zero ideal. This contradicts semistability on $X$. So the hull has a section.

* A proper section is the unit of a hyperplane. Any positive gain in dimension one violates slope semistability and a finite enlargement is excluded by depth. The kernel of the finite modification on this unit must remove at least two points counted with length, since $s-1>(2s-3)/2$. Its primitive neutral quotient in the hull has cost at most one. A unit with a point removed cannot occur as that quotient of a CM extension by the unit, by the Ext calculation for two marks. This gives a linear square of cost zero.
* A full section gives the hull $D_C$ of a degree-$k$ CM curve on a quadric. The off-hyperplane gap is four. On a containing hyperplane $H_0$ the neutral primitive sheaf $K=I_{C/H_0}(1)$ has cost at most three. Costs one and two are excluded by the primitive test. The complete intersection gives the same linear square. The remaining possibility is the [primitive CM contribution of cost three](CALCULATION.md#neutral-primitive-reduction), with no points removed.

Write $U$ for the Euler number of hyperplane sections together with a length-three subscheme on the section. It is evaluated twice with different torus weights in `primitive_unit`. The signed count of the isolated primitive CM modules is
$$
C_0=h-(-1)^{s-1}U.
$$
Each has a projective choice of the curve of Euler number $s-3$, as in [the pencil calculation](CALCULATION.md#three-marks-on-a-linear-pencil-flag-q). The curve determines its unique hyperplane. Quadrics restrict onto it. On X5 one first prescribes the plane quartic restriction and then uses the plane equation to adjust the values on the meeting line. On the covers the plane cubic and conic graphs already have surjective plane restriction. Consequently the quadrics through the curve have dimension $m_2-k-3=2s-3$ as a vector space.

There is just one section of $D_C$ up to scale. A section of $\omega_C(-2)$ would, by duality, require a subcurve with characteristic at most minus twice its degree. Equivalently a nonzero map $\mathcal O_C(2)\to\omega_C$ induces an injection of $\mathcal O_{C'}(2)$ into $\omega_{C'}$ for its CM support $C'$, forcing $P(\deg C')\ge\deg C'$. For smaller degrees the inequality is strict in the other direction, and the full curve has lost three. By the quadric restriction, $h^2(D_C)=2s-4$ and $H^1(D_C)=0$. Thus the section lifts. The containing hyperplane lifts by the degree-one restriction used for the primitive calculation. This identifies the germs with the two smooth projective choices over the primitive germ.

For stability, any pure rank-one quotient receives the unit of its hyperplane from the full section. Its slope is at least $-1/2$. In the equality case the unit cannot enlarge just at points, so the kernel has characteristic $s-3$ and is harmless. The contribution with its sign is therefore
$$
M=(-1)^s(s-3)(2s-3)C_0.
$$

## The stability test on a square

The other hull has a linear presentation $\mathcal O_X(-1)^2\to V\otimes\mathcal O_X$ with $\dim V=2$. Take a quotient by a length-three module $T$. The generator map $V\to T$ has image $B$ generating $T$ as a module. The plane of columns $W$ lies in
$$
K_B=\ker(V\otimes S\longrightarrow T),\qquad \delta=\dim SB.
$$
Define a bad direction as a line in $V$ whose image generates length at most one in $T$. There is at most one, since two such directions cannot generate length three. The two conditions are

1. $W$ is contained in no $v\otimes S$ for a line $v\subset V$.
2. $W$ meets $v\otimes S$ trivially for a bad direction $v$.

The column plane already excludes a common kernel. The first condition excludes a common image and hence the remaining zero determinants. A proper rank-one quotient of the hull is generated, and in the slope equality case is a unit. The corresponding kernel is the line subrepresentation of the square. It must lose at least two marks, which is exactly the second condition. Saturating any destabilizing subsheaf in the hull gives the same test. The conditions apply also on reducible and doubled quadrics.

## Weights of the marked germs

We give details of the [surjectivity test](CALCULATION.md#local-sign-test-for-the-regular-marked-incidences) since the rank of ordinary linear evaluation can be smaller on the covers. All deformations below keep the reduced Hilbert polynomial fixed. If $\delta=3$, varying each column supplies every value. Otherwise use the following motions.

* For dependent generator vectors the module is cyclic. Normalize the generators to $(1,0)$. The two first-row entries are independent by the bad-direction test. On the configuration of an embedded algebra they cut out two independent normal directions in the ordinary ambient space. In each direction an arbitrary element of the algebra can be prescribed by an infinitesimal motion. This is the simultaneous pencil incidence.
* For independent generators of a cyclic module choose a unit and write $B=\langle 1,a\rangle$ on an ordinary affine chart. When $\delta=2$, ordinary coordinate multiplication preserves $B$. Let $\lambda$ annihilate $B$. Moving one ambient coordinate by $b\in T$ gives the missing component $\lambda(b(u+av))$ for the pair of coefficients $(u,v)$ of that coordinate in a column. If a nonzero combination of the columns eludes every such motion, all its coefficient pairs take values in the largest ideal of $T$ inside $B$. This includes the constant pair by the relation itself. That ideal has length at most one since $B$ contains a unit. The combination would vanish or violate the bad-direction test.
* A double simple at $p$ together with a simple at a distinct $p'$ has $\delta=2$ only at a common projection. Varying the relative projected coordinates gives the missing component on the simple at $p'$. A column combination with zero variation has coefficients in the kernel of evaluation at that summand, a bad direction. For a tangent summand and a simple at the same point the exceptional case is a vertical tangent. Vary its projected tangent components. The same argument uses the coefficient on the top of the tangent summand and the line in its kernel. The dual of the planar square-zero algebra has $\delta=3$, since a two-plane cannot be wholly vertical.

These ambient motions descend to a fixed general hypersurface. Indeed, on each smooth configuration stratum with frames, the relation equations have just been shown to be submersive. The equation of $X$ evaluates onto the embedded annihilator scheme, of length at most three. On an ordinary chart its standard monomials have weight at most the hypersurface degree, including a triple vertical fibre on X6. This assertion is needed only near configurations that lie on a monic hypersurface. Imposing that equation with its coefficients variable gives independent conditions. Generic smoothness on the strata gives simultaneous transversality for a general fixed equation. In $X$ the motions on the finite schemes lift to volume-preserving coordinate jets, by correcting the volume in a spare normal direction. All these embedding dimensions are at most two.

The two depth vanishings and the trace pairing in the local test now apply to the square, with its changes of frames. The smooth hull dimension after rigidifying scalars is $4s-7$. The six generator entries and six relations cancel. Removing the frame in the three-matrix trace chart adds an even dimension $3n^2-n^2$ for a module of length $n$ at each point. Its Milnor Euler number is zero. For a cyclic or dual cyclic module the commuting germ is smooth with even transverse Hessian rank, using the smooth length-at-most-three Hilbert charts. For a direct sum use a circle scaling the summands differently. The fixed trace is a sum on the diagonal blocks, with the same zero Milnor Euler number. Thus the stable **coarse** sign is $-1$ throughout. We subtract the square Euler number from $M$.

## Euler number of the squares

Here $t$ is the affine-line class, independent of the Fourier variable. Write $G(n)=[\mathrm{Gr}(2,n)]$ and $l=\dim S1$ for the rank of ordinary evaluation on a cyclic quotient, in an affine trivialization. The calculations in `triple_weights` cancel powers of $t-1$ exactly before taking Euler numbers. The groups used in the divisions below are products of general linear groups and split tori with unipotent parts, after dividing out common scalars. The residual actions are free by stability. One can perform the divisions over each fixed configuration, then integrate the resulting Euler numbers over the positions. This avoids any assumption about ordering the sheets globally.

**Dependent generators.** In the normalization $(1,0)$, projection to the first row gives a two-plane in the ordinary forms through the quotient. The second row is a graph in a $2s$-dimensional vector space, taken modulo scalar multiples of the first row. The zero class gives zero determinant and the remaining relative scalar acts by dilation. This gives
$$
G(s-l)[\mathbb P^{2s-2}].
$$

**Independent generators.** Choose the generating plane $B$ in $T$ and divide by $\mathrm{Aut}(T)/\mathbb G_m$. With no bad direction begin with $G(2s-\delta)$. With one bad direction take graphs over the quotient by its $(s-1)$-dimensional kernel, giving $t^{2s-2}G(s-\delta+1)$. In either case remove the common image planes
$$
\sum_{v\in\mathbb PB\ \mathrm{not\ bad}}G(s-m_v),\qquad m_v=\dim Sv.
$$
This sum means integration over the indicated projective lines of vectors. No plane is removed twice.

For a cyclic algebra of length three write $f$ for the number of support points. The class of generating planes is $b=1+t+t^2-f$ since the excluded planes are the maximal ideals. The divisor from the automorphisms is $(t-1)^{f-1}t^{3-f}$. The table lists the class $c$ of planes with a bad direction and the class $a$ of incidences of a plane with a direction generating length two. Write $D_n$ for the truncated polynomial algebra of length $n$ and $P$ for the local length-three algebra with square-zero radical of dimension two.

| Algebra | $f$ | $c$ | $a$ |
|---|---:|---:|---:|
| Three simples at different points | 3 | $3(t-1)$ | $tc$ |
| $D_2$ and a separate simple | 2 | $2t-1$ | $tc$ |
| $D_3$ | 1 | $t$ | $tc$ |
| $P$ | 1 | $t(t+1)$ | 0 |

For example, the socle directions at the two points in the second row leave $t-1$ and $t$ planes after excluding the maximal ideals. A length-two direction lies in exactly one maximal ideal and admits $t$ generating planes. For $P$ every generating plane meets the radical in one line.

At ordinary positions $\delta=3$, $m_v=2$ on the length-two directions and $m_v=l$ on the units. The independent numerator is
$$
(b-c)G(2s-3)+ct^{2s-2}G(s-2)-aG(s-2)-\big(b(t+1)-c-a\big)G(s-l).
$$
Add the dependent contribution after division. The baseline uses $l=3$. Passing to $l=2$ at fixed ordinary ranks adds 14 for $s=5$ and 5 for $s=4$, uniformly in the four types.

For the double simple plus a separate simple, $B$ is a graph of a nonzero functional. The factor before counting columns is $(t^2-1)/[\mathrm{GL}_2]$. For the tangent plus a simple at a single point there are $t^2$ complements to the radical and the automorphism divisor is $(t-1)t^3$. Both ratios are $1/(t(t-1))$. One direction is bad and the other $t$ directions generate length two. The limit is $(2s-3)\binom{s-2}2$. For the dual $P^*$ the $t^2$ choices cancel the automorphisms. No direction is bad and all directions generate length two, giving $\binom{2s-3}2-2\binom{s-2}2$.

| Type of $T$ | Euler number of positions | Baseline for $s=5$ | Baseline for $s=4$ |
|---|---:|---:|---:|
| Three separated simples | $\binom e3$ | 91 | 25 |
| $D_2$ plus a separate simple | $3e(e-1)$ | 49 | 15 |
| $D_3$ | $3e$ | 28 | 10 |
| $P$ | $3e$ | 13 | 2 |
| Double simple plus a separate simple | $e(e-1)$ | 21 | 5 |
| Tangent plus a simple at its support | $3e$ | 21 | 5 |
| $P^*$ | $3e$ | 15 | 8 |

The three punctual position factors come from a tangent direction, a curvilinear jet over its tangent direction, or a plane. The Euler number of cyclic positions with $l\le2$ is
$$
J=U-(s-3)p_3-4[k=3],\qquad p_3=\binom e3+3e(e-1)+6e.
$$
Indeed $U$ integrates $s-l$ on the Hilbert scheme and the full triple fibres, the only locus with $l=1$, are parametrized by $\mathbb P^3$ on X6. This accounts for one drop everywhere on $J$. The additional effects of projection follow.

## Coincident projections

On the covers $s=4$. Suppose $l=2$ on a cyclic module. A failure of $\delta=3$ requires $B$ to be a unit multiple of the length-two **subalgebra** $A$ spanned by the ordinary values. A length-two direction with $m_v=1$ also forces this situation for the ordinary algebra, since it is supported on a vertical pair. Put $D=G(s-1)-G(s-2)$. The change due to $\delta=2$ is
$$
\frac{t^{2s-2}D}{[A^\times]/(t-1)} .
$$
Indeed $B=A$ has one bad line and the units of $A$ form its stabilizer in the units of $T$. Subtract $D$ per incidence with an exceptional length-two direction after the same division by the units of $T$ modulo scalars.

* For a vertical pair and a third point at a different projection, $A$ is split. The exceptional incidence ratio is $t/(t-1)$, by picking a generator of the vertical pair and a plane through its line. The net change is the limit of $(t^{2s-2}-t)D/(t-1)$, equal to 10.
* For local $A$ the stabilizer divisor is $t$. For $D_2$ with a separate simple at the same projection, the length-two directions in question are a radical vector with nonzero simple component and nonzero radical component, up to scale. This gives $t-1$ choices, each with $t$ planes. For $D_3$ there are $t$ choices with $t$ planes. The normalized ratios are both one, cancelling the jump at $t=1$. For $P$ there is no length-two direction and the gain is 2. On $P^*$ exactly one direction then has $m_v=1$, cancelling that gain on the same plane locus.
* In the two remaining noncyclic types the exceptional positions are two different points with a common projection or a vertical tangent at a ramification point. Then $\delta=2$ and all nonbad directions have $m_v=1$. Both limits increase by 10.
* For $l=1$ on X6 use $\delta=2$ and $m_v=1$ throughout the cyclic count and put $l=1$ in the dependent count. The three weights for $f=3,2,1$ are $75,45,30$. Relative to the already adjusted $l=2$ weights these add $45,25,15$.

In the last integration let $f$ count the **distinct points in a cover fibre**, and $v$ the length-two subschemes of that fibre. Thus $v=1$ on X8 and $v=f$ on X6 by residual length one. Integrate over $\mathbb P^3$. The separated vertical pair contributes $10v(e-f)$, the noncyclic cases give $10(f(f-1)+[f<k])$, and on X6 add the triple increment for $f$. Using $\int f=e$ and $\int 1=4$ gives
$$
R_5=0,\qquad R_3=10e^2+60,\qquad R_2=40e.
$$

## Combination and check

Write $b_3=\binom e3$ with the polynomial convention for negative $e$. The square Euler number is
$$
A_5=91b_3+168e(e-1)+231e+14J,\qquad
A_k=25b_3+50e(e-1)+75e+5J+R_k\quad(k=3,2).
$$

| Model | $U$ | $C_0$ | $J$ | $M$ | $A_k$ | $M-A_k$ |
|---|---:|---:|---:|---:|---:|---:|
| X5 | −2,445,625 | 8,262,750 | 22,375 | −115,678,500 | −116,138,750 | 460,250 |
| X6 | −1,535,628 | 144,929,232 | −224,048 | 724,646,160 | −34,523,820 | 759,169,980 |
| X8 | −4,291,912 | 128,648,224 | −187,576 | 643,241,120 | −105,733,720 | 748,974,840 |

The verifier reads $h$ from the independently reproduced rank-one table and eliminates $U$ entirely. The expressions for $M-A_k$ reduce to
$$
-14h-63(b_3+e)-84e(e-1)
$$
on X5 and
$$
5h-20b_3-35e(e-1)-45e-R_k+20[k=3]
$$
on the covers. This checks arithmetic, grading and assembly. It does not independently establish the classification or sign arguments.
