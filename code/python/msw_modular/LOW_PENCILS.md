# Three losses on the linear pencil at ranks three and four

[Overview](README.md) · [Checks and counts](pencil_low.py) · [X5](../../../data/X5/modular/low_pencils.csv) · [X6](../../../data/X6/modular/low_pencils.csv) · [X8](../../../data/X8/modular/low_pencils.csv)

These five **conditional geometric inputs** have flag `LP`. The fixed-polynomial sheaf interpretation, the small-curve and primitive classifications in [the direct calculation](../fixed_msw/CALCULATION.md), duality of the index and the local Behrend-weight arguments below are assumptions for using the numbers. On the covers we use the cyclic deformation model, including its compatibility with the relative obstruction calculation on X6 and with the simple auxiliary complexes. These geometric steps need independent review. The code certifies the stated finite inequalities, Euler polynomials and arithmetic. It does not certify the geometric arguments. No GV/PT spectrum or change of stability condition is used.

| Model | $r$ | $d$ | $j$ | Power | Ordinary term | Complementary term | $\Omega=\bar\Omega$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| X5 | 3 | 5 | 6 | $-133/24$ | −706,282,500 | 0 | −706,282,500 |
| X6 | 3 | 3 | 5 | $-29/8$ | 2,542,540,680 | −180 | 2,542,540,500 |
| X6 | 4 | 3 | 6 | $-69/8$ | −5,763,092,208 | 1,450 | −5,763,090,758 |
| X8 | 3 | 2 | 4 | $-41/12$ | 2,657,937,048 | 97,680 | 2,658,034,728 |
| X8 | 4 | 2 | 5 | $-89/12$ | 5,520,330,792 | 727,272 | 5,521,058,064 |

Only the X6 rank-three charge admits a nonnegative-grade cover. Its $1/9$ term multiplies $\Omega_{1,1}[0]=0$. All grades are the unshifted CSV grades.

## Fixed polynomial and the two sections

Write $k=H^3$, $d=k$, $a=r-1$, $D=ka$, $m_r=h^0(\mathcal O_X(r))$ and $V_t=m_r-rt+P(t)$ with $P$ the upper bound on arithmetic genus minus one in [geometry.py](../fixed_msw/geometry.py). Use $F$ for the CM hull in the positive orientation on its determinant surface $P_r$. Its slope in degree units is $-kr/2+k/r$ and its characteristic is at least $V_k-3$. Put $G=\mathcal Hom_{P_r}(F,\mathcal O_{P_r})(1)$. In the opposite orientation the corresponding bound is $V_D-3$. Equal-slope issues are tested by `middle`. A section of $F$ cannot have proper surface support by the strict slope inequality.

Use the [filtered plane projection](../fixed_msw/CALCULATION.md#filtered-projection-for-small-ranks). If neither orientation has a section, discard a leading dual $(1,-1)$ and require the dual first-twist section bound to be at most the available loss. No profile survives for X8 or for X6 at rank three. The remaining profiles force at least five sections of $F(1)$ on X5 and at least two on X6 at rank four. Here and below the bounds use the CM hull and thus also allow point defects.

### The two evaluation kernels

Let $h$ be that lower bound, $K$ the kernel of $h$ independent sections and $J$ their image, of surface degree $s$. The kernel is reflexive with $c_1(K)=-sH$ and
$$
 H\operatorname{ch}_2(K)\ \ge\ s[k(r/2-1)-k/r].
$$

A first slope factor of degree zero gives a constant relation. On X5 a first factor of degree $-1$ has rank at least two, since $s\le3<h$. Use the linear Plücker test in the [projection argument](../fixed_msw/CALCULATION.md#filtered-projection-for-small-ranks). For a constant span the corresponding independent sections on a hyperplane could gain at most one curve degree by slope. The unit and the dual of a line ideal there have at most one section, by the negative canonical quotient on the line. In the varying-span case a fixed vector would be a constant relation. The remaining possibility gives a row of at least three independent linear forms, hence a map to $F$ of an ideal with at most a line in its base locus. On X6 the degree-$-1$ case is a linear relation on the two sections, giving an ideal of degree at most three. A finite base locus gives a section by depth.

For a curve intersection of degree $x>0$ the full-image loss is at least
$$
 rx+P(k)-P(x)-P(k+x).
$$
Only $k=3$, $x=3$ survives, at equality. The positive curve has degree six and maximal genus, so a hyperplane on it gives a section of $G$. For a proper image the gain is at most $x+s(k/r-k(r-s)/2)$. Only $(k,s,x)=(3,3,3)$ survives with gain zero. Equality in the characteristic bound $m_s+P(x)+C(k-ks+x)=34$ leaves the pencil ideal on the cubic support and the primitive quotient $\mathcal O_S(-1)$ on a hyperplane. In the surface dual twisted by one the dual unit lifts since $H^1(\mathcal O_S(-1))=0$.

For the other first factors enumerate the ordinary slope types and apply `refined_ch2` from [bounds.py](../fixed_msw/bounds.py). The X5 upper bounds exclude every type. On X6 only $s=4$ and semistable $U=K(2)$ remain, with $c_1(U)=0$, $0\le t=Hc_2(U)\le3$. Write $C=F(1)/J$ of curve degree $3-t$ and $\lambda=\chi(U)$. Rank-two reflexive self-duality gives $2\lambda=\ell\mathcal Ext^1(U,\mathcal O_X)\ge0$. We have
$$
 \chi(F(1))\ge19,\qquad \chi(J)=22-2t-\lambda.
$$
When $t=3$, $C$ is finite of length $2\lambda$, by the sequences of $K,J,F(1)$ and CM depth. Thus $\lambda\ge3$.

**Stable $U$.** We have $h^2(U(1))\le2$. Otherwise use three independent extension classes to form $0\to\mathcal O(-1)^3\to E\to U\to0$. Its $H\operatorname{ch}_2$ is $9/2-t\ge3/2$. Every slope of $E$ is at least $-1$, with equality for the last factor impossible since it would give a map to $\mathcal O(-1)$ and a dependence of the classes. Indeed at that slope the last semistable quotient is generated generically by $\mathcal O(-1)^3$, so independent generators identify its reflexive hull with a sum of these lines. A first factor of slope greater than $-1/2$ must have image of rank two in $U$, since an image of rank one has degree at most $-1$. The only possible such factors have image of degree zero, with kernel of rank zero or one and degree the negative of that rank. In the latter case its saturation in the three lines is a constant line. Projecting away that kernel gives a split extension off codimension two and hence globally by reflexivity, again contradicting independence. The only unstable possibility is therefore $(2,-1),(3,-2)$. [Koseki, Theorem 1.1](https://arxiv.org/pdf/2007.00044#page=2) excludes this split and the semistable $(5,-3)$, even before rounding.

Riemann–Roch now gives a nonzero section of $U(1)$ since $\chi(U(1))=8-t+\lambda$. There is no divisorial zero by stability. Its quotient is a twisted curve ideal $I_Y(1)$ with $Y$ pure by depth, degree $n=3+t$ and $p_a(Y)-1=n+\lambda$. In every case $n+\lambda>P(n)-\mathrm{section\_gap}(n)$. A hyperplane on $Y$ would give a section of $U$, a contradiction.

**Strictly semistable $U$.** A saturated unit leaves an ideal $I_T$ with $\chi(\mathcal O_T)=-\lambda$. For $t=3$ its section in $U^\vee$ already gives a section of $G$ since $C$ is finite. For $t\le2$ the genus bound excludes $t=1$ and forces $\lambda=0$ and local freeness at $t=0,2$. Consequently $C$ has no point submodule. In the dual sequence the only obstruction to a section of $U^\vee$ giving one of $G$ is its image in $R=\mathcal Ext^2(C,\mathcal O_X(-2))$, a quotient of $U^\vee$ since $F$ is CM. For $t=2$ this is a line sheaf with $\chi(R)=-\chi(C)-2\le-3$, so has no section. For $t=0$ one has $U=\mathcal O^2$, so $R$ is generated, of degree three and $\chi(R)\le-3$. Applying the genus bound to the successive cyclic images forces a single maximal pencil curve unit with no finite residue. Its one section cannot receive two independent sections. This finishes the alternative of the two sections.
## Ordinary incidence and its missed evaluations

When $F$ has a section the conjugate actual sheaf is $I_{W/P_r}$, with $W$ of degree $k$, $\chi(\mathcal O_W)=3-P(k)$. Conversely these sheaves are stable by the strict slope bound on every proper subsurface, and the unit map is unique up to scalar by depth. Use [three marks on a linear pencil](../fixed_msw/CALCULATION.md#three-marks-on-a-linear-pencil-flag-q). The curve part is a complete linear pencil with three modifications or one of the cost-three primitive residuals. On the latter the high restriction is onto already at $r=3$. On X5 the hyperplane computation reduces to quadrics through one line and a quotient of degree $-1$ on the other. On the covers use the plane cubic or conic restriction. On a pencil $I_C=(H,f)$, $H^2(I_W(r))=0$ since $r\ge3$ and the curve is a $(1,1)$ complete intersection. Thus the local projective-axis calculation of [PAIR_PROJECTION.md](../fixed_msw/PAIR_PROJECTION.md) applies to $I_W$ and $\mathcal O(-r)[1]$ with no degree-zero cross morphisms.

For the two projective axes of dimensions $h^0(I_W(r))-1$ and $h^1(I_W(r))-1$, the difference of the intrinsic weighted integrals is $(-1)^{V_k-4}(V_k-3)\nu(I_W)$, where $\nu$ denotes the Behrend function. This identity compares germs of auxiliary presentations at the same polynomial. It does not change the sheaf stability condition. With $p_i=e(\operatorname{Hilb}^i X)$ and $s=m_1$, the signed ideal integral divided by $(-1)^3$ is
$$
 A=\sum_{i=0}^3B_i p_{3-i},\qquad
 B_3=(-1)^{s-1}(s-3)\Omega_{1,0}[3]-\binom{s-2}2p_3+4[k=3].
$$
Here $B_0,B_1,B_2$ are the [unmodified pencil factors](FACTORS.md) with up to two marks, or $10,6e(X),3p_2$ on X5. Thus the contribution before adding back the negative axis is $(-1)^{V_k-1}(V_k-3)A$. The three values of $A$ in order X5, X6, X8 are $-32103750,-169502712,-204456696$. As a check the same expression recovers all 19 known higher-rank rows at loss three. These rows are not used to set $A$.

On X5 quadrics separate every length-three scheme. On X6 and X8 write $\pi:X\to\mathbb P^3$ for the projection and $z$ for the weighted coordinate. Let $Q=I_C/I_W$. A functional on $Q$ giving a negative arrow kills the multiples of both generators by all forms of degree $a$. Divide by the submodule on which the functional and all its translates vanish. The quotient identifies with the dual of the algebra $B$ of its scheme of support, of length at most three. In fact $B$ acts faithfully on the functional and its cyclic span is the entire dual of this quotient.

Trivialize by an ordinary linear form nonzero on this finite scheme. Ordinary polynomials through degree two span the entire ordinary image algebra in $B$. On X6 one also has $z$, so deficiency requires a full triple fibre. Indeed an ordinary subalgebra of dimension two plus $z$ already spans $B$, unless $z$ belongs to that algebra, in which case it generates nothing further. On X8, if the ordinary algebra is proper it has codimension one, since a full fibre has length only two. In both cases the two generator functionals are proportional. They span $B^*$ as a $B$-module, so either nonzero one gives a perfect pairing. On X8 the annihilator in $B^*$ of the ordinary algebra is a one-dimensional module over that algebra. Its nonzero generator is killed by a maximal ideal of the ordinary algebra. By perfection this ideal has zero image in $B$. Thus $B$ is precisely the fibre algebra, including at ramification.

Consequently a nonzero negative arrow amounts to a quotient $I_C\to\mathcal O_Z$ for a full fibre $Z=\pi^{-1}(p)$, followed on X8 by one more point modification of its kernel $I_{W_0}$. Both generators have constant ratios in the quotient. The Koszul relation fixes the ratio off the projected line and gives a projective line of choices on it. The functional is the top-coefficient pairing of the monic fibre algebra. There is only one projective functional for a fixed $W$ because two distinct fibres require length at least four, and on the same fibre the generator values on the common kernel determine the ratio. More explicitly, two independent ratios give a surjection onto two copies of the fibre algebra and again exceed the length. Conversely the indicated quotient gives the missed condition. In particular a further mark is allowed at the fibre or on the curve.

## Complementary presentation

Now suppose $H^0(F)=0$. For a full section of $G$ the hull is $F=I_{C'/P_r}(1)$, with $C'$ nonplanar of degree $D$. The [degree-ten quintic reduction](../fixed_msw/CALCULATION.md#quintic-degree-ten-flag-h) excludes this case on X5. The [sextic reductions](../fixed_msw/CALCULATION.md#sextic-degrees-six-and-nine-flag-j) give the full pullback of a nonplanar degree-$a$ curve $C_0$ of genus $-1$ or zero for $a=2,3$ respectively. On X8, write $p\ge q$ for the degrees of the ordinary and weighted layers. If $p>a$, the nonplanar estimate
$$
 P_0(p)-(p-2)+P_0(q)+4q<P(D)-3,\qquad P_0(x)=x(x-3)/2
$$
excludes the curve. Equal layers force a full pullback by purity. Hence the one loss beyond the [degree-four or degree-six ground family](../fixed_msw/CALCULATION.md#full-double-fibres-on-x8) must be a mark, since a change in Euler characteristic of a pulled-back curve is even.

For a proper section the support $T$ has degree $a$ and primitive remainder $S$. A saturation gain $x$ satisfies $0\le x\le a(k/2-k/r)$. Each positive $x$ fails the bound
$$
 V_D-3\le m_a-ax+P(x)+C(-x).
$$
At zero gain use [the primitive extension test](../fixed_msw/CALCULATION.md#sheaves-without-an-ordinary-section). A non-unit CM primitive at cost three has vanishing first cohomology in twist $a$, by the same skew-line or graph restriction as above. For the primitive unit a point quotient of length at most three must have a missed evaluation in degree $a$. Its dual is a cyclic quotient of $\mathcal O_T$ by CM depth. The resulting functional must be perfect, so the preceding finite-algebra test applies. No such quotient occurs on X5. On the covers it is exactly $Z$ over $p\in\Pi$ with $S=\pi^{-1}\Pi$, $Z\subset T$. The dual sequence is
$$
 0\longrightarrow\mathcal O_S(1-a)\longrightarrow F\longrightarrow I_{Z/T}\longrightarrow0.
$$
The pullback over $I_Z$ is nonsplit by depth. The Ext space is one-dimensional by the missed evaluation, with nonzero class pulled back from the point on the ordinary plane.

In both cases we get
$$
 0\longrightarrow \mathcal O(-a)\xrightarrow{\sigma} K=\pi^*K_0\longrightarrow F\longrightarrow0.
$$
Here $K_0=I_{C_0}(1)$ in the full case. In the proper case it is the nontrivial extension of $I_p$ by $\mathcal O_\Pi(1-a)$. This describes **every** nonzero determinant presentation. The degree of a residual curve after removing one hyperplane from the full case is at least $k$, strictly above $a(k/2-k/r)$. Smaller subsurfaces are excluded already by slope. In the proper case the primitive kernel has strictly lower slope. A subsheaf disjoint from it can threaten stability only by mapping to the quotient with full surface degree $a$ and losing at most $a(k/2-k/r)$ curve degrees. Pull this map back to an ideal $I_Y\subset I_Z$. Its curve part has degree less than $k$ and meets $Z$ in length at most that degree, by an ordinary hyperplane through $p$ avoiding the curve components. The available forms restrict onto this intersection, and finite torsion in $\mathcal O_Y$ supplies the remaining values. Thus $H^0(\mathcal O_Y(a))\to H^0(\mathcal O_Z(a))$ is onto. Resolving the hyperplane and using duality as in [the octic stability test](../fixed_msw/CALCULATION.md#the-stability-checks) shows that the nonsplit class remains nonzero over $I_Y$. This excludes the lift. All allowed determinants are stable, also after the one mark on X8.
## Closing the complementary family

Temporarily keep **all** projective $\sigma$, including those of zero determinant. In the two degrees the ordinary resolutions are
$$
\begin{aligned}
 a=2:\quad & 0\to U\otimes\mathcal O(-1)\to\Omega^1_{\mathbb P^3}(1)\to K_0\to0,\quad \dim U=2,\\
 a=3:\quad & 0\to\mathcal O(-2)^2\to\mathcal O(-1)^3\to K_0\to0 .
\end{aligned}
$$
For the first take a projective line of alternating forms in $\mathbb P^5$. The maps evaluate by contraction. Dependence of the two evaluated vectors means a form of the pencil kills the point. A secant of the Plücker quadric gives two skew lines and a tangent gives a doubled line with trivial nilpotent bundle. A contained line gives a point-plane flag and the proper extension. These are also obtained by grouping the last Koszul row in [the proper-boundary resolutions](../fixed_msw/CALCULATION.md#resolutions-at-the-proper-boundary). The three normal forms exhaust $\operatorname{Gr}(2,6)$.

For the second take matrices of linear forms spanning the target of dimension three and with every source line spanning at least two target dimensions. These are the stable four-arrow matrices of dimensions $(2,3)$. Independent maximal minors without common factor give the nonplanar cubic ideal by the minors resolution. A common linear factor forces the two columns to be proportional on its plane. Proportionality by constants there would leave a source line of span at most one. Otherwise both columns on the plane point along a fixed target line. The two remaining rows reduce to $(H,0),(0,H)$ and the top row to two independent forms modulo $H$, giving precisely the point-plane extension. Dependent minors force a dependent row, or a source line of span at most one, by applying the same rank-one test to a two-by-two submatrix. This also excludes identically vanishing minors.

The ordinary families are smooth of dimensions $l=4a$. The resolutions and [ordinary Ext calculation](../fixed_msw/CALCULATION.md#resolutions-at-the-proper-boundary) give simplicity and vanishing second Ext. The resolutions recover their defining spaces up to basis and the matrix deformations give the full ordinary tangent. We have $h^0(K(a))=W=V_D-k$, with no higher cohomology, by the same resolutions including the extra projection layers. For the first resolution $\Omega^1(2)$ is generated, so $K(a)$ is generated in both cases. For the cone $L=[\mathcal O(-a)\to K]$ in degrees $-1,0$, the class in $\operatorname{Ext}^1(L,\mathcal O(-a))$ is unique up to scalar and $\operatorname{Ext}^2(L,\mathcal O(-a))=0$ by CY duality. Thus the projective map chart gives the deformation germ, also over zero determinant. Simplicity follows either by lifting endomorphisms or from the cone sequence and the cross vanishings. On X8 the pullbacks have no extra tangents, by duality of the twist $-4$. On X6 the twist $-2$ contributes no first Ext for $a=3$ by the linear resolution.

### The transverse weight on the triple cover

For X6 at $a=2$ consider $\operatorname{RHom}(K_0,K_0(-2))$. With $A=\mathcal O(-1)$ and $B=\Omega^1(1)$ in the first resolution the diagonal blocks are acyclic by Euler sequences. The other two have single scalar groups $\operatorname{Ext}^2(B,A(-2))$ and $\operatorname{Ext}^1(A,B(-2))$. The remaining differential in total degrees one and two is $U\to U^\vee$ up to a determinant line. It is quadratic in the inclusion of $U$, by the two-step differential of the resolution. Equivariance makes it a scalar multiple of the wedge pairing on the two alternating forms. The scalar is nonzero by the absence of extra tangents on a skew pair, whose normals twisted down by two have no sections.

Use the cyclic chart with this relative complex for the transverse linearization. In nullity $b=1,2$ the first variation in the base surjects onto symmetric forms on the nullspace since the ambient wedge pairing is nonsingular. After splitting the nondegenerate quadratic directions the potential vanishes to second order on the ordinary family. In normal coordinates $t$ it has the form $t^\top Q(x,t)t$. The entries of the symmetric matrix $Q$ can be taken as independent coordinates by the first variation. The Milnor fibre has Euler number zero, for instance by the circle action of weights $1,-2$ on the normal and matrix coordinates with no fixed points at nonzero value. Thus the weights are $(-1)^{8+b}$. The tangent-line stratum has Euler number zero, since the normal isomorphisms on the doubled line form $\mathrm{PGL}_2$. Both the secant and the contained-line strata have positive weight. This gives weighted Euler number 15 for the full family of targets. The identification of the transverse linearization with the relative cyclic chart is part of the local hypothesis of `LP`.

### Why zero determinant restores exactly the missing axis

A zero determinant occurs only over a proper $K$ and factors into $\mathcal O_S(1-a)$ by a nonzero linear form $f$ modulo the plane equation $H$. This specifies the pencil $C=(H,f)$. Apply $\mathbb D=\operatorname{RHom}(-,\mathcal O(-r))[1]$ to the cone. The dual of the two-term row $(H,f)$ resolving the torsion part of the cone is $I_C$, by the Koszul sequence. The other part is $\mathbb D(I_Z)$, of cohomology $\mathcal O(-r)$ in degree $-1$ and a line on $Z$ in degree one. The connecting map is
$$
 I_C\longrightarrow I_C/(H)\ \simeq\ \mathcal O_S(-1)
 \longrightarrow \mathcal O_Z(-1).
$$
Indeed the row projects to the coefficient of $f$ modulo $H$ and the point-plane extension is the pulled-back generator, a unit on $Z$. Thus $H$ maps to zero and $f$ to a unit. Its kernel is $I_{W_0}$. The dual complex is the nonzero negative extension associated with this quotient. A split one would violate simplicity. Conversely the constant ratio specifies the unique $H$ in the pencil killed by the quotient and hence the flag and the map into the plane torsion. This proves the matching on the unmarked locus.

On X8 the additional quotient $I_{W_0}\to k_x$ is also a quotient of $\mathbb D L$ since its other cohomology is in degree $-1$. Its kernel in the derived sense pulls back the same extension to $I_W$, still nonzero since the functional survives restriction to $I_W$ as a cohomological functional on $H^1(I_W(r))$ via the surjection to $H^1(I_{W_0}(r))$. Thus the negative axis and the zero-determinant locus represent the same simple objects, also with a mark. The difference identity leaves the ordinary term plus the *whole* complementary family.

### One mark and the Euler polynomials

For X8 use a point quotient of the dual complex, including at zero determinant. A locally free resolution of $L$ appends the column of $\sigma$ to the displayed matrix. The variations at $x$ of the old columns are onto by generation of $\Omega^1(2)$ or the linear forms, and the last column lifts by $H^1(\mathcal O(a-1))=0$ in the first case or $H^1(\mathcal O(a-2))=0$ in the second. Frame changes do not affect the obstruction to lifting a quotient. After transposition these variations surject onto $\operatorname{Ext}^1(\mathbb D L,k_x)$ along every nonzero quotient. Also $\operatorname{Ext}^{0,1}(k_x,\mathbb D L)=0$ by the two-term bundle presentation in degrees $-1,0$. The [marked matrix tangent argument](../fixed_msw/CUBIC.md#the-marked-matrix-germ) then applies to the kernel, including the complexes. The germ is smooth of dimension $l+W+1$. The fibre Euler number is the corank of a square matrix, unchanged by transpose. We may therefore count quotients of $K$ at a fixed point first, then projective $\sigma$ killed by that quotient. Generation gives Euler number $W-1$ in this last step.

Let $M$ count targets with $b=0,1$ fixed point conditions. At $a=2$ the values are $15$ and $3\binom52=30$, by choosing a covector on the rank-three bundle and a two-plane in the kernel of evaluation. At $a=3$ use the affine-line variable $q$, Gaussian coefficients $G(n,i)$ and $p(n)=G(n,1)$. Fix a nonzero covector $c$ at the point when marked. For a target subspace of dimension $j$ let $v$ be the rank of $c$ on it, or zero without a mark. Its multiplicity is $G(3-b,j)$ for $v=0$ and $G(3,j)-G(2,j)$ for $v=1$. Put $z=4j-v$. Choose a two-plane in the $z$-space of allowed columns. Subtract
$$
 [p(j-v)p(4)+(p(j)-p(j-v))p(3)]p(z-1)
$$
from $G(z,2)$ for columns of tensor rank one. Two such column lines cannot occur at full target span, so counting the incidence once is sufficient after imposing full span. Apply subspace inclusion-exclusion with weights $(-1)^{3-j}q^{\binom{3-j}2}$, multiply by $p(3)^b$ and divide by the polynomial of $\mathrm{PGL}_3$. The free projective basis action admits the usual frame quotient here since the dimensions are coprime. The two exact polynomial quotients at one give $58$ and $117$.

The complementary term is therefore $(-1)^{l+W-1}WM$ on X6 and $(-1)^{l+W+1}(W-1)M e(X)$ on X8. Setting the number of marks back to zero on X8 recovers both earlier [unmarked corrections](../fixed_msw/CALCULATION.md#even-complements-on-the-double-octic-flag-g).
