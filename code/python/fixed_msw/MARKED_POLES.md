# Marked pencil poles on the sextic and the double octic

[Coverage](COVERAGE.md) · [X6](../../../data/X6/X6.csv) · [X8](../../../data/X8/X8.csv) · [Calculation](marked_poles.py) · [Checks](verify.py)

We find nine further terms of the neutral series by allowing point defects on both sides of a pencil presentation. We keep the surface polynomial fixed. We use the [local comparison of Milnor fibres](PAIR_PROJECTION.md#local-weights-at-fixed-charge), an extension identity also encountered in wall-crossing arguments. No indices in a different chamber, stability jumps, GV numbers or PT numbers enter this calculation. The geometric and deformation arguments below require independent mathematical review.

| Model | $r$ | $d$ | $j$ | Power of $q$ | $\Omega=\overline\Omega$ |
|---|---:|---:|---:|---:|---:|
| X6 | 7 | 0 | 16 | $-313/8$ | −623,163,892,605,354,842,635,584 |
| X6 | 8 | 0 | 19 | $-59$ | −147,528,322,400,408,706,064,499,328 |
| X6 | 9 | 0 | 21 | $-687/8$ | −6,442,658,459,424,789,786,850,791,060 |
| X6 | 10 | 0 | 23 | $-239/2$ | −209,943,044,316,569,121,125,026,546,752 |
| X8 | 8 | 0 | 13 | $-133/3$ | 829,881,011,280,587,308,772,096 |
| X8 | 9 | 0 | 15 | $-249/4$ | 254,911,318,591,524,882,327,179,856 |
| X8 | 9 | 0 | 16 | $-245/4$ | −3,218,067,876,905,361,980,326,716,416 |
| X8 | 10 | 0 | 17 | $-254/3$ | 49,789,055,813,453,167,117,737,240,968 |
| X8 | 10 | 0 | 18 | $-251/3$ | −506,906,858,812,265,988,171,762,534,144 |

## Formula and range

Put $m=m_r$, $n=j$, $k=H^3$, $f_x=rx-2P(x)$, where $P(x)$ is the upper bound for the genus minus one. The [support test](CALCULATION.md#fixed-charge-map-test) gives precisely the untwisted full signatures $(x,x)$ with $0\le x\le k$ and $f_x\le n$. Thus $f_0=0$, $f_1=r+2$, $f_k=k(r-2)$, with $f_2=2r$ on X6. The pencil pair on X6 occurs with one mark in ranks seven and eight, without a mark in rank nine, and is absent at this grade in rank ten. In X8 its marking budget is one or two. No new CM curve of degree $k$ enters at these losses by the [pencil bound](CALCULATION.md#three-marks-on-a-linear-pencil-flag-q).

Write $p$ for the coefficient sequence of $\prod_{a\ge1}(1-z^a)^{-ae(X)}$, $N$ for the graph multiplicity and $A_x=p*B_x$ for convolution in the extra loss. Then
$$
 \boxed{\displaystyle
 (-1)^{m-1}\overline\Omega_{r,0}[n]
   =\sum_{\substack{0\le x\le k\\ f_x\le n}}
      (m-n-rx)\sum_{j'+t=n-f_x} A_x(j') B_x(t).}
$$
The intrinsic signs of the two objects have been divided by $(-1)^{j'}$ and $(-1)^t$, respectively. The remaining projective sign gives the common sign since $rx+f_x$ is even. The lists of $B_x$ used here are

* $B_0(t)=[t=0]$, $B_1(t)=N(t+1)$. On the ideal side use the [finite chart enumeration](line_ideals.py) through length eleven.
* $B_k(0)=6$, $B_k(1)=3e(X)$ and on X8 $B_k(2)=p_2+8$. The ideal side follows from the [pencil ideal calculation](CALCULATION.md#the-ideal-chart-at-a-pencil-curve). The pole side is proved below.
* On X6, with $C$ the [graph conic multiplicity](SEXTIC_PAIRS.md#presentations-and-widths) from the primitive trace and $H_2=\binom N2$, use
$$
 (B_2(0),B_2(1),B_2(2),B_2(3))
  =(N,-C,H_2-2C,-3C+4H_2+2N).
$$
  On the pole side the smooth elliptic residual has zero divisor integral at every positive length, since its symmetric powers fibre over the elliptic Picard variety with projective fibres. Its divisor germ is smooth as in [the degree-two calculation](TWO_PAIRS.md#the-degree-two-tensor-and-weights). Use a smooth conic with at most two marks, two skew lines with at most one mark or a minimal ribbon without marks. The [conic and ribbon argument](QUINTIC_PAIRS.md) applies here too. The ribbon contributes its smooth one-dimensional family per line with a minus sign before division by the sign of loss three. On the ideal side use [the small curve calculation](CALCULATION.md#small-curve-ideals-flag-i).

Use the [intersection and pole presentation](PAIR_PROJECTION.md#recovering-the-presentation). Write $A=I_W\subset I_R$ for the ideal of the intersection, with CM part $R$, and $Q\subset\omega_U(-r)$ for the image on the pole $U$. Both curves have degree $x$. The sum of the two finite colengths and the two genus deficits is $n-f_x$. The test $2x<ka(r-a)$ on every proper support of rank $a$ and $2P(y)<ry$ through degree $x$ gives the same slope and section bounds as [before](TWO_PAIRS.md#recovering-the-three-presentations). To exclude a competing presentation take the larger pole degree first. The second cohomology vanishing for a competing CM ideal against the pole follows as in [the sextic calculation](SEXTIC_PAIRS.md#presentations-and-widths). The only additional generator bound needed is five for an unmarked minimal ribbon at $r\ge8$. Indeed the graph generators have degrees through two, and the quotient by their square lifts in degree five by the sextic conormal relation. All generator twists are at least three, so the first cohomology of the competing curve vanishes, even for a pencil. Thus the two ideals and the pole image are recovered uniquely on the corresponding strata.

## The pencil with a divisor

Let $P$ be the complete intersection over a line in the ordinary three-space. It may be singular or reducible. Since $\omega_P=\mathcal O_P(2)$, write
$$
 Q=I_{D/P}(2-r),\quad
 F=\mathcal Hom_P(I_{D/P},\mathcal O_P),\quad
 T=[\mathcal O_X\to F],\quad
 B_{P,D}=R\mathcal Hom_X(T,\mathcal O_X)(-r).
$$
Here $D$ is a finite subscheme of length $t$. This includes non-Cartier ideals. The inversion uses duality for maximal CM modules on a Gorenstein curve. At $t=0$ write $B_P$. The inclusion of $Q$ in $\omega_P(-r)$ is the boundary class of the triangle for $B_{P,D}$ as in the [graph presentation](PAIR_PROJECTION.md#recovering-the-presentation).

We verify that the local deformation space on this side is the relative Hilbert scheme of the $D$ over the Grassmannian. First the map $T\to\mathcal O_X$ extends uniquely up to a unit over a deformation. Off the original finite defect a deformation is a flat rank-one sheaf, with its canonical map to the determinant. The determinant is trivial since $H^1(\mathcal O_X)=0$. For the extension across the defect use the untwisted dual of $T$. Its cohomology sheaves are $\mathcal O_X$ in degree zero and $I_{D/P}(2)$ in degree one. Thus local hypercohomology supported at the finite set vanishes in degrees zero and one by depth. This persists by the small-extension triangles over an Artin base. Restriction gives an isomorphism on degree zero, proving the assertion. The map has flat sheaf cone by the fibre criterion and gives the deformed sheaf and section. On the special fibre the only automorphisms preserving the section are trivial by purity. Simplicity and the absence of negative self maps follow as in [the local weight argument](PAIR_PROJECTION.md#local-weights-at-fixed-charge), using the finite cokernel and the pure target.

For either pencil equation, lift it through a small extension of the base. Its action on the sheaf gives, in the small kernel, a map $F\to F(1)$. All such maps are multiplication by linear forms on the pencil in these ranges. Indeed, evaluation at the unit injects this Hom into $H^0(F(1))$ by purity. If linear forms separate $D$, duality applied to $I_{D/P}(1)$ shows $H^0(F(1))=H^0(\mathcal O_P(1))$. The only remaining case is a length-two fibre of the double cover. This is Cartier on $P$, so $\mathcal End(F)=\mathcal O_P$ directly. Adjusting the two lifts now cuts out the unique pencil containing the deformed sheaf, with the basis of equations arbitrary. On this flat family of Gorenstein curves, dualizing the deformed sheaf and section gives a flat ideal with flat finite quotient. For this last assertion, the positive sheaf Exts on a fibre vanish by the CM condition, so duality commutes with the small extensions, and the dual map is injective on the fibre. Biduality gives the inverse construction.

The ground space is $\operatorname{Gr}(2,4)$. At one point the flag is a $\mathbb P^2$ bundle on $X$, of dimension five. For two points on X8 the flag is the blowup of $\operatorname{Hilb}^2 X$ along the double fibres, a copy of $\mathbb P^3$. Away from the fibres the projected line is unique. At a fibre choose the basis $1,z$ in the length-two algebra with $z$ the cover coordinate. Write $x_i=a_i+b_i z$ in the three affine base coordinates and $z^2=c+dz$. The branch equation solves uniquely for $c,d$ locally at $b=0$, since the derivative of the two equations with respect to $c,d$ there is the identity. The line datum is the direction $[b_1:b_2:b_3]$, with all directions allowed at $b=0$. This proves the smooth blowup description including ramification. Its dimension is six and its Euler number is $p_2+(3-1)4$. These smooth germs give exactly the pole signs and factors above.

## The point functionals

Consider the unit presentation. Use the [perfect quotient](PAIR_PROJECTION.md#a-bound-on-missed-point-evaluations) $Y$ of length at most $n$, write $R_Y$ for its algebra, $B$ for the ordinary subalgebra and $\lambda_j(b)=\lambda(z^jb)$, $0\le j<k$. We claim that the quotient lies on one pencil or on a smooth graph conic on X6.

When $\lambda_0\ne0$ and its perfect ordinary quotient lies on a line, the bound $r+2+2(r-3)>n$ kills the transverse radical as in [the ordinary projection](PAIR_PROJECTION.md#ordinary-coordinates). If $\lambda_0=0$ on X8 then the pairing of $\lambda_1$ on $B$ is perfect, since its radical pairs trivially with all of $B+zB$. Also $\dim B\le\lfloor n/2\rfloor\le2(r-4)+1$. Hence $B$ lies on a line. On X6, if $\lambda_0=0$ but $\lambda_1\ne0$, then $\dim B\le r+1$ and the pairing of $\lambda_1$ has rank at least $r$. Its perfect quotient lies on a line. For an equation $h$ of that line, $hB$ has dimension at most one, too small for a nonzero $\lambda_2(h\,\cdot)$ which would require $r-3$ values. Thus $h=0$ on $Y$. If only $\lambda_2$ survives its pairing is perfect on $B$, and $3\dim B\le n$ by the block pairing. Again $\dim B\le r-2$ forces collinearity in degree $r-4$.

### The extra conic length on X6

The remaining case is a noncollinear $\lambda_0$ quotient. It lies on a conic by the [ordinary bound through length $2r+3$](QUINTIC_PAIRS.md#a-point-bound-at-the-two-extra-lengths). Its length is at least $2r+2$. The pairing on $B$ has no radical since a radical of dimension one would require two more directions in $R_Y$. If $R_Y$ exceeds $B$ by one dimension, then $\dim B=2r+2$. In this case write $z=z_0+u$ with $u\perp B$. The degree $r-2$ values on the conic have codimension five in $B$, as in [the equality argument](SEXTIC_PAIRS.md#projected-point-functionals). The five quadrics therefore constitute their orthogonal complement, and $z_0$ is quadratic. Both $\lambda(z^2)$ and $\lambda(z_0^2)$ vanish, so $\lambda(u^2)=0$. The complementary line is nondegenerate, forcing $u=0$. Since $z$ and $B$ generate, we have $R_Y=B$.

At length $2r+2$ the same equality argument lifts the ordinary conic. At length $2r+3$ with a smooth conic $C_0$, use duality on $C_0\simeq\mathbb P^1$ for the three functionals killing degrees $r,r-2,r-4$. They are represented by sections $s,s_1,s_2$ of $\omega_{C_0}(Y)$ twisted respectively by $-r,2-r,4-r$, of degrees $1,5,9$ on the projective line. On $Y$ these sections satisfy $s_1=zs$, $s_2=z^2s$ by the residue pairing, and $s$ generates there by perfection. Thus $s_1^2=s s_2$ globally since its degree is ten. The simple zero of $s$ divides $s_1$, making $z$ the restriction of a quadratic. Substituting into the sextic gives a section of degree twelve vanishing on $Y$, hence on all of $C_0$.

For a reducible or doubled conic take the residual to a component line in the plane. The residual to either factor has length at least $r+1$ and lies on the other line. Both lengths are at most $r+2$, since the intersection contains the other residual. In degree $r-1$ the [graph bound](PAIR_PROJECTION.md#a-bound-on-missed-point-evaluations) now applies. For distinct lines this contradicts skewness of distinct graph projections on the generic sextic. For a doubled line let $L$ be the resulting graph. All linear equations of the projected line times $I_L$ kill $Y$. The quadratic generator of $I_L$ leaves a residual of length at most $r+2$ since $Y$ contains at least $r+1$ values on $L$. In degree $r-2$ the same graph bound applies and the graph must be $L$ again. Hence $I_L^2$ kills $Y$. Sections in degree $r$ reach the full conormal $\mathcal O_L(r+1)^2$ by the sextic relation. They separate the remaining at most $r+2$ values of $I_L\mathcal O_Y$, contrary to perfection unless $Y$ lies on $L$. This completes the point argument.

### From functionals to full images

On a pencil, duality on the entire intersection of the original point scheme $Z$ with the pencil gives a map of its ideal into $\omega_P(-r)$. If this is generically nonzero on one component alone, pass to that component $U$ and the target $\omega_U(-r)$ by annihilating the other component. If it has full generic support take $U=P$. For a smooth graph conic take the conic for $U$. In all cases restriction of ambient forms to $U$ is onto in degree $r$. The map on $I_{Z\cap U/U}$ is injective by purity and determines a unique finite-colength image $Q$. Its colength is $|Z\cap U|-r\deg U+2P(\deg U)$ for a maximal-genus curve, with the corresponding genus adjustment on a graph conic.

The ordinary projection fixes the pencil line or the smooth conic. For a graph conic the lift is unique by the length bound. On a split pencil the generic support of the dual map distinguishes the alternatives. Replacing the perfect quotient by the entire intersection precomposes the dual map with a generically invertible inclusion, preserving the generic support. The inverse-image construction of [the generic arrow](PAIR_PROJECTION.md#generic-image) gives $A=I_Z\cap I_U$ and the same auxiliary complex. The proof uses only purity and duality, so $Q$ may be a noninvertible ideal times the dualizing bundle. This matches all full generic images. Two skew pairs would need loss at least four on X6, so they supply no additional full or partial images here.

## Tensors against the full pencil

For a pole on a graph or on a sextic elliptic residual use the entire pencil $P=U\cup S$ containing the pole. The point of this choice is that the reverse maps to its complementary component $S$ can be handled before splitting off any finite images. First we need
$$
 H^{>0}(A\otimes I_P(r))=0 .
$$
In the unmarked case this follows from the two linear generators and the quadratic Koszul relation, with unrestricted sections on the intersection curve in twists $r-1,r-2$. If $K=I_R/A$ has length $\ell$, it suffices that $I_R(r-1)$ evaluate on $K$. A Tor term supported at the marks has no higher cohomology. For a pencil against a pencil there are at most two marks on X8 or one on X6. Products of linear generators have multipliers of degree $r-2$, enough by the [monomial bound](CALCULATION.md#small-curve-ideals-flag-i).

* At a graph pair take $b=n-r-2$. On X8 the linear entries use degree $r-2$ and the conjugate graph has twist $r-5$, enough for $\ell\le b\le r-4$. On X6 we have $\ell\le b\le r+1$, with $b<2(r-3)$ on the elliptic residual. The linear entries evaluate directly for $\ell\le r-1$. For $\ell\ge r$ a miss using a linear entry requires at least $r$ values on a graph by the graph bound at degree $r-2$. The [unique graph argument](CHARGED_PAIRS.md#finding-a-unique-graph) applies. Indeed after using at least $r$ values only one can remain, separated even after multiplying the residual generator by a graph generator. The missed functional is therefore on the restriction to that graph. On $R$ itself the conormal in twist $r-1$ is $\mathcal O_R(r)^2$, reached by the sextic relation. On a different graph $L$ the projections are skew, and all sections of $\mathcal O_L(r-1)$ are reached.
* The only exception just left requires $\ell=b=r+1$ on that disjoint graph $L$ and no pole mark. It gives $0\to I_{R\cup L}\to A\to\mathcal O_L(-r-1)\to0$. In this case work directly with the unmarked pole $U$. The tensor with $I_{R\cup L}$ has vanishing higher cohomology by the graph relations through six on the two lines. Thus $\operatorname{Ext}^2(A,B_U)=\operatorname{Hom}(I_U,\mathcal O_L(-1))=0$ by disjointness or the positive conormal, with lower groups zero as well. No partial image on $S$ can give this exception. Such an image would require $R=U$ as shown below, and then $L$ is disjoint from the entire pencil.
* For a sextic elliptic pole the extra loss $c=n-2r$ is at most three. If $R$ is elliptic, lift the linear entries with multipliers of degree $r-2$ and the remaining entries on the residual graph with twist $r-5$. These separate all $\ell\le c$ values. For a graph conic or a skew pair the generating degrees are at most two and there are at most two marks. A minimal ribbon has none.

For any other sextic degree-two pole work directly with its ideal. Use [the tensor presentation](TWO_PAIRS.md#the-degree-two-tensor-and-weights) with relations through six for a conic, an elliptic residual or a skew pair. For a skew pair the ordinary quadrics are the products of the two sets of linears, with the usual cubic relations, and the weight-two coordinate is interpolated by one quadratic since the projections are skew. The sextic equation adds a relation of degree six. Involving a minimal ribbon forces the other curve to be elliptic, so present the elliptic ideal and restrict to the unmarked ribbon. The latter has unrestricted sections at twists at least five by the conormal sequence, and vanishing first cohomology in positive twists. Otherwise products through degree six separate the at most $c-1$ marks with multipliers of degree $r-6$. This proves the required higher vanishing for these direct tensors. The estimates with the pole generators omitted also give $H^1(A(r))=0$, including the disjoint exception by the exact sequence.

## Partial images on a split pencil

For a proper pole component $U$ put $Q_U\subset Q_{U,0}=\omega_U(-r)$ for the finite modification, and $Q_P=\omega_P(-r)$. There is a natural inclusion $Q_{U,0}\subset Q_P$. By duality and the divisor triangle we have
$$
 B_{U,D}\longrightarrow B_P\longrightarrow M[-1]\longrightarrow B_{U,D}[1],
 \qquad M=Q_P/Q_U,\qquad
 0\to Q_{U,0}/Q_U\to M\to\mathcal O_S(2-r)\to0 .
$$
The preceding vanishing and threefold duality give $\operatorname{Ext}^a(A,B_{U,D})=0$ for $a<2$ and
$$
 \operatorname{Ext}^2(A,B_{U,D})=\operatorname{Hom}(A,M).
$$
Thus the finite-image reverse maps are exactly the maps into $Q_{U,0}/Q_U$. They are matched by [the finite image correspondence](PAIR_PROJECTION.md#finite-image). The same reasoning for the two-pencil pair uses the intermediate submodule between $Q$ and $Q_P$ rather than addition of divisors. Such a submodule is again an ideal times $\omega_P(-r)$ and is determined by its quotient. This includes non-Cartier marks.

For a map $g:A\to M$ nonzero generically on $S$, we first prove $R=U$. Passing to the torsion-free restriction to $S$ loses at most $\ell$ values from that of $I_R$. For instance a map to a line bundle extends from the modified restriction to the unmodified one after adding an effective divisor of degree at most $\ell$ on the smooth component $S$.

* For a graph pole on X8 any different graph $R$ is $S$ itself with positive conormal, or meets $S$ in at most one point. Even adding $b\le r-4$ does not reach the required $r-2$. On X6 a different graph has projection skew to that of the elliptic $S$ and $b<2(r-2)$.
* For the elliptic pole on X6, $S$ is a graph. Any different elliptic residual is disjoint. A graph conic has contact at most two and $\ell\le c-1$, with $2+c-1<r-2$. A skew pair either contains $S$ with positive conormal or is disjoint. A minimal ribbon has no marks and on its supporting graph its restricted ideal has splitting $\mathcal O(2)\oplus\mathcal O(1)$ by [the ribbon calculation](RIBBON_PAIRS.md#a-missed-line-quotient-on-x5). These alternatives exclude a nonzero map to $\mathcal O_S(2-r)$.

Now set $A'=\ker g$ and let $Q'\subset Q_P$ be the inverse image of $\operatorname{im}g$ in $M$. Since $R=U$, $A'$ is contained in $I_P$ with finite colength by purity of the reduced pencil, and $Q'$ has finite colength in $Q_P$. We have a partial-image map
$$
 f: Q'\longrightarrow Q'/Q_U\simeq A/A'\longrightarrow\mathcal O_X/A'
$$
supported generically on $S$. The sum of the new colengths is $n-k(r-2)$ by additivity of Euler characteristics. Conversely two pencils with a shared component have the same projected line and agree. For a partial image take $Q_U=\ker f$, a finite-colength submodule of $Q_{U,0}$ by the annihilator description. Take $A$ to be the inverse image of $\operatorname{im} f$ in the unit. This recovers the map $g$ and its marking data. Both constructions respect projectivization and are algebraic on the constant-rank strata.

Finally let $J=Q'/Q_U$. The triangle $B_{U,D}\to B_{P,D'}\to J[-1]$ comes from the two inclusions in $Q_P$. The positive zero-equation arrow factors through $J[-1]\to A'$, whose cone is precisely $A$. The composition triangle identifies its cone with the negative auxiliary complex $B_{U,D}[1]\to E\to A$ having boundary $g$, since the triangle for $J$ is the pullback of that for $M$ along $J\to M$. Hence their intrinsic local weights coincide. This matches all the partial images, even when the finite defects lie at a contact. Together with the finite and full-image cases this proves the displayed signed sum.

## Verification and endpoints

The [verifier](verify.py) obtains the ordinary factors of degrees two and three directly from the lower losses in the charged tables, with their signed projective widths removed. It then squares each ordinary series and removes one copy of the point series. Including the graph and unit summands this checks each of the nine rows and seven earlier overlaps. All nine new rows have zero multicover term.

At rank seven on X6 and rank eight on X8 further support signatures enter at the next grade. At higher ranks X6 would require loss four in the degree-two pair, including shared components of skew pairs. On X8 the third pencil loss allows conics and requires a new check of the length-three pole germ. These grades are left open by this argument.
