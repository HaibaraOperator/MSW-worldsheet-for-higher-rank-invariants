# Longer neutral series from point and graph incidences

[Calculation](CALCULATION.md) · [First pair](CALCULATION.md#first-pair-of-nonzero-curve-degrees-flag-y) · [One mark](NEUTRAL.md) · [Implementation](pair_projection.py) · [Verification](verify.py)

The following argument gives 57 more neutral coefficients. It resolves the missed evaluations and the marked two-graph incidence together. It uses one Hilbert polynomial for the surface sheaf throughout. We use the local projective blowup calculation of [TWO.md](TWO.md#a-local-identity-for-auxiliary-variables). This type of local extension identity also occurs in wall-crossing arguments. We make no comparison between stability conditions, apply no formula for a jump of indices and use no GV or PT data. Both the geometric classification and the use of the critical charts are research arguments requiring independent review.

| Model | Ranks | New grades, inclusive | Added |
|---|---:|---:|---:|
| [X5](../../../data/X5/X5.csv) | 4–10 | $r+4$ through $2r+1$ | 35 |
| [X6](../../../data/X6/X6.csv) | 6 | 10 | 1 |
| [X6](../../../data/X6/X6.csv) | 7–10 | $r+4$ through $2r-1$ | 18 |
| [X8](../../../data/X8/X8.csv) | 9–10 | $r+4$ through $2r-5$ | 3 |

Write $m=m_r$, $N$ for the number of rigid graphs from the [Grassmannian count](geometry.py), $e=e(X)$ and
$$
 \sum_{n\ge0}p_n z^n=\prod_{a\ge1}(1-z^a)^{-ae}.
$$
For $n=j$ in the indicated intervals, also including $r+2,r+3$, put $b=n-r-2$. We obtain
$$
 \boxed{\displaystyle
 \overline\Omega_{r,0}[n]=(-1)^{m-1}
 \left[(m-n)p_n+(m-n-r)N^2\sum_{u=0}^b\binom{u+3}3p_{b-u}\right].}
$$
The terms $b=0,1$ agree with the earlier counts of the separate jump strata. For $b=2$ the sum in the correction is $p_2+4e+10$. All new terms have zero multicover contribution, checked independently by lattice division.

| Model | $r$ | $d$ | $j$ | Power of $q$ | $\Omega=\overline\Omega$ |
|---|---:|---:|---:|---:|---:|
| X5 | 10 | 0 | 21 | $-1249/6$ | 6,724,531,820,646,572,159,314,180,000 |
| X6 | 10 | 0 | 19 | $-247/2$ | 301,948,250,339,263,045,482,569,664 |
| X8 | 10 | 0 | 15 | $-260/3$ | 346,718,542,493,861,111,500,819,440 |

## Two types of sheaf

Use the [map test](CALCULATION.md#fixed-charge-map-test) at $d=0$. The only signatures are the untwisted full images of degrees $(0,0)$ and $(1,1)$, at minimum costs $0$ and $r+2$. The test is applied at each grade, including the two overlapping grades. In the first case the CM hull is the surface unit. Thus the sheaf is the ideal $I_{Z/P}$ of a length-$n$ subscheme on a surface $P$ of degree $r$. The equation gives a nonzero map
$$
 \mathcal O_X(-r)\longrightarrow I_Z .
$$
The determinant recovers $P$ and the inclusion in its unit is unique up to scalar by depth.

In the second case use the [intersection and sum with the unit](CALCULATION.md#separating-the-two-cases) inside the common total quotient module of the CM hull and the unit. The intersection is $I_{L/P}$ and the hull of the sum is $D_U=\mathcal Hom_P(I_{U/P},\mathcal O_P)$, for rigid graphs $L,U$. We have $D_U/\mathcal O_P=Q_0=\omega_U(-r)$. For the sheaf $F$ itself the intersection is $I_{W/P}$, where $A=I_W\subset I_L$ has finite colength $\ell$. Its image in $Q_0$ is $Q=Q_0(-D)$ for an effective divisor $D$ of length $t$ on $U$. Consequently
$$
 0\to A/\mathcal O_X(-r)\to F\to Q\to0,
 \qquad \ell+t=b .
$$
These definitions take account of a possible defect already in the sum with the unit. They impose no disjointness of graphs and marks. The proper-support slope comparison of the [first pair](CALCULATION.md#separating-the-two-cases) is strict throughout. In the second case the CM hull has no section since $H^0(Q_0)=0$ and the intersection has no unit section. The types are disjoint.

### Recovering the presentation

For fixed $U,D$ form the complex
$$
 T_D=[\mathcal O_X\to\mathcal O_U(D)],\qquad
 B_D=R\mathcal Hom_X(T_D,\mathcal O_X)(-r),
$$
with the unit in degree zero and the section cutting $D$. This is an auxiliary way to specify a line and its divisor. Its use requires no invariant of a moduli space of pairs. The two triangles needed below are
$$
 \mathcal O_X(-r)\longrightarrow B_D\longrightarrow Q[-1]
   \xrightarrow{\delta_D}\mathcal O_X(-r)[1],
 \qquad
 B_D\longrightarrow B_0\longrightarrow (Q_0/Q)[-1]\longrightarrow B_D[1].
$$
The connecting class $\delta_D$ corresponds to $Q\hookrightarrow Q_0$ by duality on $U$. In particular $B_0$ is the twisted dual of $I_U$.

The required arrows are $B_D\to A$ whose restriction to $\mathcal O_X(-r)$ is a nonzero equation $P$. For clarity, projectivization is on the whole arrow, including the lifts. Its cone is a sheaf with the exact sequence above. The lift forces $P|_U=0$ by applying the unit inclusion $A\to\mathcal O_X$ to the obstruction $P\delta_D$. Pushing the extension along $A/(P)\to\mathcal O_P$ identifies its class with the inclusion $Q\to Q_0$. Indeed the boundary from $\operatorname{Ext}^1_X(Q,\mathcal O_P)$ to $\operatorname{Ext}^2_X(Q,\mathcal O_X(-r))$ is injective by codimension two, and the pushed class goes to $\delta_D$. Hence the sheaf embeds in $D_U$ and is pure. Its intersection with the unit is exactly $A/(P)$.

Conversely, the class of the displayed sequence for $F$ has this same boundary, so the two successive extensions give the arrow by taking cones. This is the triangle of the composition $\mathcal O_X(-r)\to A\to F$, whose composition is zero. More explicitly the fibre of $A\to F$ has cohomology $\mathcal O_X(-r)$ and $Q$ in degrees zero and one with connecting class $\delta_D$. The same construction works with the CM hull in place of $F$, then with $\ell=0$.

The vanishing below gives $\operatorname{Hom}(I_{L'},F^{**})=\operatorname{Hom}(I_{L'},I_L)$ for every graph $L'$, with the double dual taken on the support. A map on the right is scalar multiplication by extension to double duals on $X$. Hence $L$ and the map from its ideal are unique, including at $L=U$. The finite modification of the intersection is recovered from $F$ itself. Alternatively $\operatorname{Hom}(A,F)=\mathbb C$ by the same vanishing. We have a single presentation up to the indicated scalars. The construction is valid on constructible strata, taking the flattening strata of the intersections and images. The local weight used at a point below allows deformations to leave these strata.

### The arrow spaces

For an ideal $A$ as above,
$$
 R\operatorname{Hom}(B_0,A)=R\Gamma(A\otimes I_U(r))
$$
is concentrated in degree zero. The ordinary tensor suffices because $I_U$ has a resolution of length one and $A$ is torsion free. First take $A=I_L$ and apply the [unmarked tensor calculation](CALCULATION.md#the-family-with-two-curve-ideals), valid since $r\ge kw-1$. Next let $K=I_L/A$. The map from sections of the unmarked tensor to $H^0(K\otimes I_U(r))$ is onto. Indeed $I_U$ is generated in degrees through $w$ and sections of $I_L(r-w)$ generate all values on the quotient $K$.

To see this last assertion, the ordinary linear generators can be multiplied by forms of degree $r-w-1$, which separate every module of length at most $b$ by the [monomial bound](CALCULATION.md#small-curve-ideals-flag-i). For a module lift on the cyclic submodule of each generator and add the lifts. This finishes X5. On X6 the quotient by these generators is the elliptic residual twisted by $-2$, and on X8 it is the conjugate graph twisted by $-4$. The remaining degree on them is $r-2w$. Ambient restriction is onto since the curves are weighted complete intersections. The respective tests are $b<2(r-4)$ and $b\le r-7$. This includes a mark supported at an intersection. In taking the kernel of the map to $K\otimes I_U(r)$ a possible Tor term is finite and adds no higher cohomology.

Duality now gives $\operatorname{Ext}^a(A,B_0)=0$ for $a<3$. By the second triangle,
$$
 \operatorname{Ext}^{a}(A,B_D)=0\quad(a<2),
 \qquad
 \operatorname{Ext}^2(A,B_D)=\operatorname{Hom}(A,Q_0/Q).
$$
In the other direction $\operatorname{Ext}^{a}(B_D,A)=0$ for $a<0$ by the first triangle, using $\operatorname{Hom}(Q,A)=0$. The two spaces
$$
 X_+=\operatorname{Hom}(B_D,A),\qquad X_-=\operatorname{Ext}^2(A,B_D)
$$
have dimension difference $m-2(r+1)-\ell-t=m-n-r$ by duality and the triangles. In the unit case the corresponding spaces are $H^0(I_Z(r))$ and $H^1(I_Z(r))^*$, of dimension difference $m-n$.

## A bound on missed point evaluations

We will need the following stronger assertion than a bound on the expected support dimension. Every nonzero functional on $H^0(\mathcal O_Z(r))$ killing the ambient values factors through $Z\cap L$ for a unique graph line $L$, even when $Z$ is nonreduced and has other points.

Work in an affine chart containing the finite support, trivialize the twists and call the functional $\lambda$. Divide the algebra of $Z$ by the ideal of all $a$ with $\lambda(au)=0$ for every $u$. The resulting algebra $R$ has a perfect multiplication pairing. The corresponding subscheme has length at most $n$. It suffices to show that this subscheme lies on a graph. A nonzero functional on an algebra generated by ordinary coordinates and killing polynomials of degree at most $v$ requires length at least $v+2$. Indeed the images grow by at least one at every step until saturation.

### Ordinary coordinates

For a perfect quotient of length at most $2r+1$ in ordinary projective space the subscheme must be collinear. Here is an induction valid for finite schemes. At $r=1$ the image of the linear forms has dimension at most two. If the span is larger than a line, choose a hyperplane through a length-two subscheme, not containing the whole scheme. Multiplication of the functional by the equation gives a nonzero functional on the residual, with perfect pairing after dividing by the annihilator of the equation. The length is at most $2r-1$, and the new functional kills degree $r-1$. The residual thus lies on a line by induction and has length at least $r+1$. A hyperplane through that line missing part of the original scheme would have a residual of length at most $r$, which is impossible. Intersecting all such hyperplanes proves the claim.

This suffices on X5 since $r+2>5$ forces the line onto the quintic. On a cover write $B\subset R$ for the subalgebra of the ordinary coordinates, $z$ for the extra variable of weight $w$ and $\lambda_j(f)=\lambda(z^j f)$ on $B$. Use $0\le j<k$ by the monic equation.

* If the first nonzero component occurs at $j>0$, its multiplication pairing on $B$ has rank at least $r-wj+2$. Lift a basis of this perfect quotient to $B$ and multiply it by $1,z,\ldots,z^j$. The block pairing is zero below total exponent $j$ and nonsingular on the antidiagonal. Hence $\dim R\ge(j+1)(r-wj+2)>n$ in our ranges.
* Therefore $\lambda_0$ gives a perfect ordinary quotient of dimension at least $r+2$, lying on a line by the ordinary argument. For a linear equation $h$ of this line, $hB$ lies in the radical of the pairing restricted to $B$. If $h\ne0$ in $R$, some component $\lambda(hz^j\,\cdot)$ is nonzero with $j>0$. Its rank is at least $r-wj+1$, and at most $\dim hB$. In a perfect ambient pairing, a restricted radical of dimension $a$ needs $a$ additional directions outside $B$. Thus $\dim R\ge r+2+2(r-wj+1)>n$. It follows that all the equations of the line vanish in $R$.

### The pencil over a line

Now the perfect quotient defines a subscheme $Y$ on the full pencil curve $C$ above the projected line. This complete intersection has $\omega_C=\mathcal O_C(2)$, with surjective ambient restriction. By duality the functional gives a nonzero map $I_{Y/C}\to\omega_C(-r)$. A map generically nonzero on every component is injective and forces length at least $k(r-2)$, greater than $n$.

For the generic covers the only reducible possibilities are a graph and its residual. On X6, splitting into three degree-one sheets would require the three polynomial coefficients on the line, of total dimension $3+5+7=15$, to come from three quadratics with nine parameters, even allowing the four parameters of the line. This also excludes a multiple component. On X8 a double root along the line is excluded by the nine branch coefficients. The remaining X6 residual is integral of genus one, with equation quadratic in the weight-two coordinate. The two X8 components are graphs.

A map supported generically on just one component $E$ factors through $I_{Y\cap E/E}$ and lands in $\omega_E(-r)$ by the inclusion of the annihilator of the other component in the dualizing sheaf. Indeed the kernel of restriction has zero generic image and the target is pure. The length must be at least $r\deg E-2g_E+2$. This excludes the elliptic component since $n<2r$. The surviving component is a graph line $L$. Every equation of $L$ kills the map and thus kills the functional by naturality of duality. Perfection gives $Y\subset L$, with length at least $r+2$. This length exceeds $kw$, so the graph is unique. Equivalently its ordinary projection is fixed and the sheet polynomial of degree $w$ is fixed by its restriction there.

## Local weights at fixed charge

We explain why the two incidence calculations can be added before resolving individual singular marks. In either presentation use the two simple objects $A,B[1]$, where the unit case has $A=I_Z$ and $B=\mathcal O_X(-r)$. There are no negative maps or degree-zero cross maps by the vanishings above. For the unit case this uses $H^2(I_Z(r))=0$. For $B_D$ the diagonal is smooth of dimension $t$. Indeed the map $T_D\to\mathcal O_X$ lifts uniquely up to scale across deformations, since the Hom space is scalar and the first Ext vanishes by $H^1(\mathcal O_U(D))=0$. Its cone is the rigid sheaf $\mathcal O_U(D)$, with first Ext zero by the graph normal bundle and genus zero. This leaves the projective section cutting $D$. The complex is simple, since the endomorphisms of the unit and the line sheaf are scalars compatible with a nonzero section and there is no homotopy ambiguity. More explicitly a map $T_D\to\mathcal O_U(D)[-1]$ is zero by purity of the target sheaf and finite support of $H^1(T_D)$. The same cohomological degrees rule out negative self maps.

Use the [analytic cyclic model](https://arxiv.org/pdf/2306.00771#page=34) as in the [local weight comparison](CALCULATION.md#local-weight-comparison). For fixed diagonal objects the two off-diagonal blocks are $X_+,X_-$ above. All terms involving a block contain both blocks, in equal numbers. Along either nonzero axis the full critical germ, after removing the free relative scalar, gives the deformation germ of the indicated extension object. This follows by the strictly triangular twist of the minimal model. The scalar units are the only degree-zero maps and there are no negative maps. In particular the resulting simple objects have an intrinsic local weight, even for auxiliary complexes. One can work on the simple locus of [Lieblich's moduli of complexes, sections 4.2–4.3](https://arxiv.org/pdf/math/0502198#page=25), with the common scalar removed. This also gives constructibility on the algebraic families being integrated. The comparisons below identify the same objects and hence the same germs.

For completeness, take the germs at both projective axes with the transverse blocks included. Write $p,q$ for the block dimensions and $\nu$ for the intrinsic Behrend weight. The difference between the projective integrals, positive axis minus negative axis, is
$$
 (-1)^{p-q-1}(p-q)\nu_A\nu_B .
$$
Indeed, pull the potential back to the line bundle over the product of the two projective spaces by writing the matrix of products of the blocks as a decomposable tensor. This resolves both projections. The exceptional fibres at the two zero sections have Euler numbers $q$ and $p$. Proper direct image of nearby cycles, as in the [local blowup identity](TWO.md#a-local-identity-for-auxiliary-variables), gives difference $p-q$ times the reduced fibre contribution of the diagonal function. If one block is zero the same formula follows directly from the other projective space. The diagonal function is a sum, so the reduced contributions in the convention $1-\chi$ multiply. The [critical-locus sign](https://arxiv.org/abs/math/0507523) has $p+q-1$ additional coordinates, giving the displayed parity. We have not treated a singular incidence as a smooth projective bundle.

The positive axis includes zero equations in the two-graph presentation. To get the actual surface incidence, add the negative auxiliary integrals to the displayed expression and subtract those positive terms with zero determinant. These corrections cancel, as follows.

### Finite image

At zero determinant, a nonzero positive arrow factors uniquely through $Q[-1]$. Its class is
$$
 \operatorname{Ext}^1_X(Q,A)=\operatorname{Hom}_X(Q,\mathcal O_W),
$$
by codimension two. Write the map as $f$. The cone of the arrow has a triangle
$$
 \mathcal O_X(-r)[1]\to E\to C_f\to\mathcal O_X(-r)[2],
 \qquad C_f=\mathcal O_X\times_{\mathcal O_W} Q ,
$$
with connecting map $C_f\to Q\to\mathcal O_X(-r)[2]$ from $\delta_D$. This is the cone of a composition, with a harmless choice of sign for the last arrow.

If the image of $f$ has finite nonzero length $v$, write $Q'=\ker f=Q_0(-D')$, $A'$ for the inverse image of $\operatorname{im}f$ in $\mathcal O_X$. Then $A'$ has colength $\ell-v$ in $I_L$, and $D'$ has length $t+v$. The auxiliary complex is the negative arrow for $A',B_{D'}$ specified by
$$
 A'\twoheadrightarrow Q/Q'\hookrightarrow Q_0/Q'.
$$
Indeed $C_f$ is also the fibre product of $A'$ and $Q$ over $Q/Q'$. Its kernel over $A'$ is $Q'$ and the restriction of the connecting class to $Q'$ is $\delta_{D'}$. Thus $E$ fits in $B_{D'}[1]\to E\to A'\to B_{D'}[2]$. The boundary class is the displayed map by the second triangle for $B_{D'}$. One may verify this by projecting to $\operatorname{Ext}^1(A',Q')$, where it is the pullback of $Q_0\to Q_0/Q'$. That projection is injective since $H^1(A'(r))=0$, by the marked evaluation above.

Conversely every nonzero negative arrow in the two-graph presentation is such a map. Take its image, necessarily $Q/Q'$ for a unique intermediate subsheaf of $Q_0$ on the smooth line. Its kernel is $A$ and its identification of $Q/Q'$ with $A'/A$ recovers $f$. All these maps are projective choices, so the inverse does not require choosing a scale. In particular this cancellation includes arbitrary collisions of the finite quotients.

### Generic image

For the remaining positive arrows of zero determinant the map $f$ is generically nonzero, so $L=U$ and $f$ is injective. Then $C_f=I_Z$ for a finite $Z$, since $I_Z$ is the inverse image of $fQ$ in $\mathcal O_X$. Projection to $\mathcal O_L$ is injective on $fQ$ by purity. Hence
$$
 I_W=I_Z\cap I_L,\qquad Q=I_{Z\cap L/L},\qquad
 |Z\cap L|=r+2+t,\qquad |Z|=r+2+t+\ell=n .
$$
Here the identification of $Q$ with an ideal on $L$ is induced by $f$. The complex $E$ is now the negative auxiliary arrow for the unit presentation. Under duality its class is the functional on $\mathcal O_Z(r)$ obtained from
$$
 H^0(\mathcal O_Z(r))\longrightarrow H^0(\mathcal O_{Z\cap L}(r))
 \longrightarrow H^1(I_{Z\cap L/L}(r))
 \xrightarrow{\ \delta_D\ }\mathbb C .
$$
The last arrow is pairing with the section cutting $D$, by duality on $L$. This follows by dualizing the connecting map of $C_f$ above. The two preceding arrows are onto, so the functional is nonzero.

Conversely a nonzero negative arrow for the unit factors through a unique $Z\cap L$ by the [point bound](#a-bound-on-missed-point-evaluations). Ambient forms of degree $r$ span all forms on $L$, so the functional specifies a unique projective section in the final pairing. Using the entire intersection, which may be longer than the minimal quotient supporting the functional, recovers exactly $D$ and $W=Z\cup L$. In particular no multiplicity is assigned for a choice of smaller divisor. These identifications and the finite-image identifications are algebraic on strata of constant ranks. Their weights agree by the common complex $E$. This cancels every auxiliary integral with its actual sign.

## Evaluation and verification

For the unit the weight on the point ideal integrates to $(-1)^n p_n$. For fixed $L$ and $\ell$, the [two charts of the line](CALCULATION.md#local-weights-at-the-isolated-curves) give
$$
 \int\nu_A=(-1)^\ell\sum_{u=0}^\ell(u+1)p_{\ell-u}.
$$
This uses the finite enumeration in [line_ideals.py](line_ideals.py) only through $\ell=9$. It includes free points away from $L$. The divisor integral of the smooth $B_D$ is $(-1)^t(t+1)$. Multiplying by the two widths $m-n$ and $m-n-r$ with the corresponding signs above gives the formula, using $\sum_{v=0}^u(v+1)(u-v+1)=\binom{u+3}3$. The two graph choices are ordered and include the diagonal.

The [verifier](verify.py) obtains $N$ independently from the primitive line coefficient and expands the point product directly by the binomial theorem. It checks the formula with the four line factors against every new rational coefficient. It also checks the projection against 28 earlier coefficients from the separate [first pair](CALCULATION.md#first-pair-of-nonzero-curve-degrees-flag-y) and [one-mark](NEUTRAL.md) calculations. At the next grade the [degree-two pair](TWO_PAIRS.md) becomes possible, except on X6 in rank six where a primitive kernel and a complementary curve survive the numerical test first. We do not infer vanishing from a failed bound.
