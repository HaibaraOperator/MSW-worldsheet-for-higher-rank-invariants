# Two marks in degree three on X8

[Repository guide](../../../README.md) · [Conventions and geometric arguments](CALCULATION.md) · [Calculation](middle_octic.py) · [Checks](verify.py)

This note concerns the two rows with flag `V`. It uses the same genericity, reduced Hilbert polynomial and local Calabi–Yau deformation conventions as [the main calculation](CALCULATION.md#evaluation-at-a-fixed-polynomial). The local arguments here are research results subject to review. The code checks arithmetic, dimensions and polynomial identities. It cannot certify the geometric proof. Neither GV/PT counts nor a change of stability enter any step.

| $r$ | $d$ | $j$ | $V_d$ | $\chi=V_d-2$ | $D=2r-d$ | $J=V_D-1$ | $n=V_d+2$ | $\overline\Omega$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 3 | 3 | 5 | 13 | 11 | 3 | 12 | 15 | 97,289,707,264 |
| 4 | 3 | 6 | 26 | 24 | 5 | 22 | 28 | −216,419,364,608 |

Here $n$ is the dimension of the ground CM family. $X$ is the double octic, $\pi:X\to\mathbb P^3$ its projection, $L$ a graph line, $\ell$ its projection, and $L'$ its conjugate. Write $F_0$ for the positive CM hull, $G=\mathcal Hom_P(F_0,\mathcal O_P)(1)$ for its complementary hull on the support $P$. The difficulty is that all forms multiplying the generators of the ground ideal are ordinary. No derivative in the sheet direction can be prescribed by these coefficients.

## What is counted

The [ordinary cubic module](CALCULATION.md#the-ordinary-cubic-module) and [graph matrix](CALCULATION.md#the-graph-matrix) give the only possibilities without a section of either hull. In the complementary matrix description one presents **$G$**. In the additional families with a section of $G$ one presents **$F_0$**. Stability, and in rank three the reduced-constant test at a slope tie, always refer to the positive sheaf.

A positive proper section in rank four violates the slope test. In rank three the quadratic unit would still have characteristic at least $10-2=8>2\chi/3$ after both marks. In a full positive presentation the slope upper bound on a degree-$t$ support is $t-2r+3/t$. The only possible equality for $1\le t<r$ is a hyperplane in rank three. The primitive inequality gives characteristic at most three there, less than $\chi/3$. Thus the [graph and pencil calculation](CALCULATION.md#cm-curves-and-their-deformations) applies on the positive side. Its ground ideal and supports can be written
$$
 I_C=(H)+fI_L,\qquad P=H A+Y f g,
$$
where $H,Y$ are the two ordinary normals to $\ell$, $f$ is linear modulo $H$, $A$ has degree $r-1$, and $g$ degree $r-2$ modulo $H$. Here and below one may work with redundant polynomial lifts to have independent affine coefficient variables and remove the resulting smooth factors. In particular $f$ is nonzero modulo $H$ and $g$ may be zero.

With no positive section and a proper complementary one the saturation allowance $(r-1)(1-3/r)$ is zero or $3/4$. Thus the primitive kernel is $I_{L/S}(3-r)$ on a hyperplane $S$. The [primitive extension test](CALCULATION.md#the-two-cm-families) in these twists uses $D_{L/S}(r-2)$, where $D_{L/S}$ is the surface dual of $I_{L/S}$. A single canonical miss gives the first matrix. At loss two the two alternatives are the canonical divisor on $L$ and the whole vertical fibre in $S$ off $\ell$. Indeed a functional required by depth must pair its finite algebra perfectly. Off a fibre the unit multiples separate the pair, forcing that unit to have zero image. On a fibre over $\ell$ its image is killed by the conjugate graph equation. It would have to vanish, since it is in a single summand or the socle. The quotient killing the unit is on $L$ and cannot be a full fibre. This is the [vertical extension argument](CALCULATION.md#the-three-extra-families) with the corresponding twists. The primitive CM degree-one part admits no intrinsic loss. The two classes for a canonical divisor of length two come from the two linear sections on the line after division by its quadratic equation.

For a full complementary section use the degree-three [pencil](CALCULATION.md#cm-curves-and-their-deformations) or the [degree-five classification](CALCULATION.md#degree-five-on-the-double-octic-flags-j-and-g). A full section without a positive one requires a nonplanar curve. At cost one the targets and sources for $F_0$ are
$$
\begin{array}{c|c|c}
r& B & E\\ \hline
3 &\ker[\mathcal O^2\to\mathcal O_L(1)]&\mathcal O(-1)\oplus\mathcal O(-2)\\
4 &I_L\oplus\mathcal O(-1)&\mathcal O(-2)\oplus\mathcal O(-3).
\end{array}
$$
There is one further mark on $\mathrm{coker}(E\to B)$. In the first row the graph map is a basis of linear forms. These are the [first cubic](CALCULATION.md#a-fixed-target-with-two-linear-values) and [first graph matrices](CALCULATION.md#first-complementary-graph-matrices-flag-g). In rank four require a nonzero first linear entry $H_1$ and a nonzero first quadric modulo $H_1 I_L(1)$ as there. This includes the proper case with the first quadric a multiple of $H_1$ by a form nonzero on $L$. Require nonzero determinants throughout.

At cost two the source stays the same and the new coprime targets are
$$
 \ker[\mathcal O^2\to\mathcal O_L(2)],\qquad
 \ker[\mathcal O\oplus\mathcal O(-1)\to\mathcal O_L(1)] .
$$
The entries are two coprime quadrics, or a coprime linear and quadratic. The second case is the [coprime-target calculation](CALCULATION.md#stability-and-deformations-of-the-new-target). In the first case the linear column has both entries through $\ell$, since two coprime quadrics have no linear relation on $\ell$. A proportional column gives the proper case. Indeed take $(0,H_1)$ in a row basis. Projection of the target to the first coordinate lands in the ideal of the quadratic divisor of the second graph entry on $L$. Modulo the column its kernel is $I_{L/S}$, and the extension class is the first graph entry restricted to the divisor. Changing the first entry by a multiple of the second does not change it. Thus the same presentation includes every generating class. Independent linear entries give the pencil case. As in the coprime-target proof, the inclusion in the double dual lifts since $H^1(\mathcal O_L(2))=0$. Linear and quadratic multiples span all the required values on $L$, so $\operatorname{Ext}^{0,1,2}(B,E)=\operatorname{Ext}^1(E,B)=0$ for this target as well. The affine column charts modulo the bases therefore give the full smooth germs. The projections of the first column and the same extension test recover the data in the proper case.

The extra degree-five skew and ribbon cases in rank four and the vertical extension in both ranks are treated below. There is no positive saturation gain. A proper nonsplit class cannot split on a finite-colength subsheaf by depth of the kernel, since restriction to such a subsheaf is injective on the first Ext against it. At rank three the kernel has characteristic three. At rank four it has strict slope. Smaller-degree pieces of the degree-$(r-1)$ unit are strictly below the required slope, and losing a curve degree on this unit already gives strict inequality. In the full complementary case the bound for a subobject on a degree-$t$ part of $\mathcal O_P(1)$ is $2+t-2r$ before subtracting the residual curve loss. For $t=r-1$ a residual degree of at least one follows from nonplanarity, and for $t<r-1$ this bound suffices. Thus the preceding tests also suffice for stability after any allowed mark.

## Germs with neither section

Here are details completing the two profile tests in the main calculation. In either case the full-rank image of the weight-four action on the upper half is necessary. This image together with the upper half is invariant because the supplementary ordinary coordinate commutes with the weight-four action, whose square is ordinary. In rank three an image of rank one or two has degree at least $-5$ or $-10$, respectively, by the quotient bound on $E(-4)$ in the [ordinary cubic module](CALCULATION.md#the-ordinary-cubic-module). Together with degree $-2$ on the upper half, either case violates slope $-5/2$. In rank four use the [graph matrix bound](CALCULATION.md#the-graph-matrix). In rank three the scalar on $V(-4)$ cannot vanish because the other summand in the domain has rank one. Elimination of the invertible block gives a single linear cokernel in each case. A projection centre off the support suffices.

Conversely start with the ordinary module presented before imposing the graph row. The exact sequence with its graph quotient and the twisted dual recover the plane bundles used in the stability tests. To see this, in rank four the projected ordinary bundle for the displayed matrix before the graph modification is $\mathcal O\oplus\mathcal O(-1)^3$, by the resolution and splitting on the plane. In rank three use $\mathcal O\oplus V$ as above. Thus the upper bundle of the positive extension is $E=\mathcal O(-1)^3\oplus\mathcal O(-2)$ or $E=V\oplus\mathcal O(-1)$, respectively. Put $j_*=r+1$. The lower bundle is the extension of $\mathcal O_{\ell_{\rm pl}}(-j_*)$ by $E(-4)$, where $\ell_{\rm pl}$ is the projected line in the plane. The extension column on the resolution of this line has an invertible entry in the summand $\mathcal O(-j_*-1)$ because the map to the graph was nonzero on the unit. This follows also by plane duality applied to that row. Cancellation gives the indicated $\mathcal O(-5)^4$ or $V(-4)\oplus\mathcal O(-4)$. The plane extensions between the upper and lower bundles split by the Euler sequence. In the cubic stability test an invariant rank-two top block at the maximum degree is precisely $V$, since $\operatorname{Hom}(V,\mathcal O(-1))=0$. It corresponds to a linear annihilator of the dual unit, which the resolution excludes. For a maximal-degree line in each block the characteristic bound is $\chi(\mathcal O(-1))+\chi(\mathcal O(-4))=3$ on the plane. In particular no finite-colength modification of that pair can threaten stability.

For the full germ in both cases let $B=I_L\oplus\mathcal O(-1)^2$. The sources are $\pi^*T_{\mathbb P^3}(-3)$ in rank three and $\mathcal O(-2)^3$ in rank four. The graph is rigid, and the off-diagonal first Ext of the two target summands vanishes by the ideal sequence and duality. Both sources are rigid, by the Euler sequence and projection in the tangent-bundle case. For either source $E'$,
$$
 \operatorname{Ext}^{0,1,2}(B,E')=0,\qquad
 \operatorname{Ext}^1(E',B)=0 .
$$
For the first source the only restriction needing verification is $\Omega^1(3)$ on $\ell$. The alternating rows times linear forms give all eight values, consisting of two linear and two triples of quadratic coefficients. On the pullbacks the remaining cohomology follows from $\pi_*\mathcal O_X=\mathcal O\oplus\mathcal O(-4)$ and the Euler sequence. Thus the quotient presentation lifts uniquely up to bases. The Hom dimensions are $12+2\cdot6=24$ and $3(7+8)=45$. The dimensions of the source groups are 1 and 9, and that of the target group is 9. Restoring the common scalar gives dimensions 15 and 28. Duality on CM objects exchanges the two orientations also in families. The signed contributions per graph are therefore $-88$ and $+922$ from the two [cubic](CALCULATION.md#the-determinant-integral) and [quartic](CALCULATION.md#two-counts-of-the-linear-rows) determinant counts.

## Extra unmarked kernels

At the vertical extension let $p\in\Pi\setminus\ell$, where $\Pi$ is the plane of $S$, and $Z=\pi^{-1}p$. As in the [extension over the point ideal](CALCULATION.md#the-rank-one-sheaf-of-the-complementary-section) the class pulled back to $I_Z$ is the unique nonzero one up to scale. It is nonzero by depth and one-dimensional since the constant image in the two evaluations has codimension one. Write
$$
 0\to I_{L/S}(3-r)\to K\to I_Z\to0,\qquad
 0\to\mathcal O(1-r)\to K\to F_0\to0 .
$$
Every nonzero projected equation of the lower support may be used. For $r=4$ the [alternating kernel](CALCULATION.md#an-alternating-resolution-with-one-fixed-row) also covers the skew and ribbon cases. Only the proper row with nonzero value on plane torsion is allowed since there is no gain. The six-dimensional germ for $K$ and the four ordinary rows are unchanged. The cubic column in $K$ has
$$
 h^0(K(3))=4\cdot10-4\cdot4+1-3=22,\qquad h^1(K(3))=1,\quad h^{\ge2}(K(3))=0 .
$$
The one additional reverse direction is essential.

Here and in rank three we describe the smoothing explicitly. In rank four choose a basis so that the graph map on the four linear generators of the ambient ordinary resolution uses the first row alone. The presentation before applying the graph kernel is
$$
 \mathcal O(-3)\xrightarrow{(X,0)}
 \mathcal O(-2)^4\oplus\mathcal O(-3)
 \xrightarrow{(M,Q)}\mathcal O(-1)^4 ,
$$
where $X$ is a coordinate basis. The entries in the first row vanish on $\ell$. Choose $Q=DX$ with $D$ linear and its first row through $\ell$, possible by ordinary generation of the quadratic line ideal. Change the two arrows to $(X,\epsilon)$ and $(M-\epsilon D,Q)$. This preserves the graph map, remains exact before the final quotient and gives flat cokernels by the fibre criterion. The composition with the graph row is zero, so taking its kernel also gives a flat family. Cancellation at $\epsilon\ne0$ leaves a linear square followed by the same graph quotient. Neither hull has a section. Indeed the positive module has none by the negative generator degrees and on twisting by three its second cohomology vanishes, giving the other assertion by duality. Simplicity and stability persist by openness. The cyclic chart with $K$ and the shifted column has tangent dimension at most $6+22-1+1=28$ as in the [middle quartic](CALCULATION.md#the-two-resolution-limits-of-linear-squares). The smoothing to the 28-dimensional family gives equality and smoothness.

In rank three put $A=I_{L/S}$ and $B_0=I_Z$. They are simple with no cross Hom, and have smooth deformation spaces of dimensions 1 and 6. The former moves the plane through $L$, and the latter moves the length-two scheme. This follows from the primitive graph calculation and the ideal sequence of a length-two complete intersection. In detail, the primitive ideal deforms with its unique extension to $I_L$ by $\mathcal O(-1)$, since $H^1(I_L(1))=H^2(I_L(1))=0$. The length-two ideal lifts its inclusion in the unit since $H^2(I_Z)=0$. We have $\dim\operatorname{Ext}^1(B_0,A)=1$ and $\dim\operatorname{Ext}^1(A,B_0)=4$ by the preceding defect and $\chi(B_0,A)=3$. In the seven-dimensional family for the factors a nonzero first extension persists precisely on the smooth three-dimensional incidence of a plane through $\ell$ and a fibre in it off $\ell$. This holds scheme-theoretically. In the ideal sequence the boundary is a generating functional, so the equation of the plane must kill the whole algebra. The restrictions of ordinary linear forms must have rank one, cut out by the three projected differences in the monic fibre chart. There is also the one plane equation on the projected centre. Conversely these four conditions give the generating functional up to scale, also over small extensions. Hence the four reverse equations have full differential rank. In the cyclic extension chart the four independent equations remove four transverse variables together with their reverse partners. This gives a smooth three-dimensional germ for $K$.

One concrete resolution for this $K$ starts with the nonsplit extension of $I_p$ by $\mathcal O_\Pi$ on ordinary three-space. With $h,x,y,t$ coordinates, $\Pi=(h)$ and $p=(h,x,y)$, use the generators $H',X',Y',v$ of degrees $1,1,1,0$ and relations
$$
 h X'-xH',\quad hY'-yH',\quad yX'-xY'-t^2v,\quad hv .
$$
The syzygy has entries $-y,x,h,t^2$ up to signs. Map to $\mathcal O_L$ by taking $v$ to one. The other entries solve $yX'-xY'=t^2$ on $\ell$ with $H'=0$. Since $p$ is off $\ell$, $x,y$ restrict to a basis and the solution exists. Its kernel is the indicated extension by $I_{L/S}$ after pullback. Indeed pushing back out recovers the nonsplit class. Change the generators using $v$ so the map uses only $v$. The resolution gives
$$
 h^0(K(2))=3\cdot4+10-3-4-3=12,\quad h^1(K(2))=1,\quad h^{\ge2}(K(2))=0 .
$$
The last one-dimensional cohomology is the kernel of the three linear entries on top cohomology. Thus the cyclic tangent bound at the column is $3+12-1+1=15$.

Adjoin the quadratic column $Q$ to the four relations. Perturb the syzygy by putting $\epsilon t$ in that new position. Express $tQ$ in the four entries of the old syzygy and subtract $\epsilon$ times these coefficients in the four old columns. On the three linear generators the fourth coefficient is constant. On the $v$ row take it zero and the other three coefficients through $\ell$, since $Q_v\in I_\ell(2)$ and $I_\ell I_p$ contains every form of degree at least two vanishing on both when $p\notin\ell$. To see the last assertion choose coordinates with $I_\ell=(a,b)$ and $I_p=(b,c,d)$. The degree-one common generator $b$ times each coordinate belongs to the product. At a general column the projected quadric has nonzero differential at $p$, so at least one constant is nonzero. Cancel this entry of the fourth column. The four linear syzygy entries now span all ordinary coordinates, giving the cubic presentation with graph row. Both sections vanish by that presentation and its dual, or by $H^2(F_0(2))=0$ on the deformed family. This is a 15-dimensional smoothing. It gives the lower dimension bound also at every special column by taking the closure of the general locus. Thus the cubic proper case has the same sign as the unsectioned locus.

## Counting the incidence correction directly

Here is a second count starting only with the ordinary positive term, transported from rank ten in [verify.py](verify.py). All multiplicities below are unsigned Euler integrals per graph, so the Euler characteristic $e=-296$ retains its own sign.

| Contribution | Cubic | Quartic |
|---|---:|---:|
| First matrix with a mark, before deleting zero determinants | $44(2e+2)+32$ | $32\cdot21e+880$ |
| Punctual and vertical restorations | 36 | 36 |
| One mark on the moved positive curve | 2 | 2 |
| Coprime target | 32 | 114 |
| Extra unmarked kernels | 18 | 82 |
| Neither section | 88 | 922 |
| Sum | −25,752 | −196,876 |

* In the first cubic target the two columns have vector dimensions 5 and 12 after shifts, and the integrated number of generator directions is $2e+2$. At a regular mark one loses a dimension in each column. Both losses disappear at the unique missing direction on $L'$, including the strict direction over a contact. The excess is $2(5\cdot12-4\cdot11)=32$.
* In the first quartic target use the [marked first matrix](CALCULATION.md#the-two-incidence-counts). The mark killing the graph ideal gives $3\cdot5\,e$, and a nonzero value on the ideal away from the conjugate transform gives $(5+3\cdot4)e$, before the high column. The latter column now has rank 22 and one regular condition. On the conjugate transform the free ratio has Euler number zero away from zero. At zero both conditions disappear and one gets $2\cdot4\cdot5\cdot22=880$.
* The zero-determinant locus in each first target is over the six ground choices, with a projective line of multipliers. For the cubic, a dependence requires the linear pair to consist of two multiples of one plane through $\ell$. Then a zero determinant makes the quadratic pair the same constant vector times a quadric through $\ell$. Modulo the linear column the latter chooses a linear form through $\ell$ on the plane. The remaining projective vector is the multiplier on $L$. In the quartic use the zero-determinant description in the [deletion calculation](CALCULATION.md#the-deleted-and-restored-marked-counts). In both cases the same deletion leaves two punctual restorations per ground choice. More explicitly, off $L$ the deleted integrated mark is twice the ideal generator number $\mu$, and on the line it is $6-j_0$ with $j_0$ the rank of the two normal equations of the ground flag there. Over $L$ the canonical and arbitrary marks after the diagonal correction give $\mu+4$, where $\mu=3-j_0$. This leaves one per point of $L$, as in the cited calculation. On the high side the graph is the conjugate one. The same argument applies since conjugation preserves the ordinary flag.
* For clarity, on the high side the values of $H$ and $fI_\ell$ span every nonvertical pair except for the canonical misses on the conjugate graph. Indeed both sets of ordinary multiples separate those pairs. Over a full fibre off $\ell$ the ideal is locally $(H,f)$. The constant ratios give one additional direction away from the projected pencil and two on it. Over $\ell$ write the local graph ideal as $(u,y)$ with $uv,y$ ordinary normals, $v$ cutting the other lift and $H=uv D+y E$. In the fibre algebra write $h,U,V'$ for the images of $H,fy,fu$. Then
$$
 uU=0,\qquad f h=E U+Dv V'.
$$
The tested images are $h,U,v V'$. Both $U$ and $vV'$ are multiples of $v$. If $h$ is also such a multiple, surjectivity forces $V'$ to be a unit and the single deficiency is exactly the canonical one already counted. Otherwise failure requires $U=vV'=0$ and $f=0$. With $h=1$ we then have an affine line of choices for $V'$. These formulas hold at a branch double point as well. On two distinct lifts take the usual equivalent presentations on each sheet, using $(u,y)$ with $u$ invertible on the other sheet. Thus the further vertical excess is $e(\mathbb P^3\setminus\ell)+e(\mathbb P^1)=4$, including the case when the pencil projects to $\ell$. Combining with the punctual restoration gives $6(2+4)=36$.
* The first moved positive pencil has restrictions to $L$ equal to a scalar times a fixed basis. The nonzero-scalar locus has Euler number one by affine lifts, while at zero the two independent normals give $\mathrm{PGL}_2$ of Euler number zero. Its only lost generator for a single high mark is the missing graph direction on $L'$, by the same linear-column evaluation. This gives two.
* The coprime cubic base consists of pencils of quadrics on the line without a common root, of Euler number $3-2=1$. The linear column gives four choices and the quadratic has rank eleven after shifts. When the first is proportional there are $2\cdot2$ choices, each deleting $7-4=3$ zero determinants. This gives $44-12=32$. The quartic count gives $2(3\cdot21-2\cdot3)=114$ by the coprime-target argument.
* The extra cubic kernel has two plane choices, one point choice off $\ell$ in the plane and nine quadric choices through the point. In rank four the skew and ribbon bases together have Euler number two, with 22 cubic columns each. The proper incidence has $2(22-3)$ choices, deleting the three-dimensional torsion space $H^0(I_{L/S}(2))$. This gives 82.

With the common sign checked below, multiply by $(-1)^n\,29{,}504$ and add the ordinary terms $96{,}529{,}920{,}256$ and $-210{,}610{,}735{,}104$ respectively. This reproduces the [two-orientation cubic](CALCULATION.md#combining-the-orientations) and [quartic](CALCULATION.md#the-two-section-orientations) sums without using any coefficients outside the direct calculation.

## Smoothing one missed equation

Use the [cyclic chart for a point modification](CALCULATION.md#the-intersection-with-the-marked-family). On the first complementary matrix at a mark killing the graph direction in rank four one has the ordinary canonical pairing. In rank three, near $L$, split the graph map locally into a free direction and the ideal direction. In each column the free value and the two ordinary normal coefficients vary independently. Indeed the linear column has one free restriction scalar and two independent normal lifts in each entry, while the quadratic column has the linear multiples of the corresponding restriction and independent normal lifts. The rank-three mark may use a generator of either direction. If its ideal value is zero the two free values evaluate. Otherwise use the blowup of the graph as in the [conjugate calculation](CALCULATION.md#a-marked-matrix-at-the-conjugate-graph). The two strict sections and the remaining free value give a vector $x$ of length three, with two equations $Mx=0$. This is a free two-by-three matrix in either rank. In rank four the second column is now ordinary as well. The rank-one reduction is a pairing of rank four. The rank-zero reduction uses the same two-row minor ideal as in the cited calculation.

For a moved positive curve use the transpose of the presentation with the two linear values on the graph, whose columns are of degrees one and $r-1$. In local frames the equations at the mark are
$$
 s_1 b+s_2 a=0,\qquad yx+v(P_1 b+P_2 a)=0,\qquad
 -ux+T_1 b+T_2 a=0 ,
$$
with $(u,y)$ the graph ideal. Here the normal components are written in the ordinary frame $uv,y$. The $s_i$ are the free components. Near an unramified point on the conjugate lift one uses $u$ a unit. Off that lift and the graph the column entries evaluate. With $a=b=0$ use $x=1$ and the two normal translations. The remaining equation is the canonical rank-four pairing in $s_i,a,b$. For a unit among $a,b$ the free and last normal components evaluate and the remaining equation is the rank-four pairing using $y,x,v,P_1 b+P_2 a$. These coordinates remain independent at simple contact. At an unramified point of $L$ the coefficient $v$ is a unit. The canonical smoothings on either side use the [coprime deformation](CALCULATION.md#one-mark-on-the-first-matrix). For the linear pencil one multiplies the first pair on the line by the linear equation of the missed point and varies one of the resulting quadrics to remove the common root. The columns through the special quotient extend by the same restriction calculation. More explicitly, before multiplication the liftable column conditions are membership in the original kernel and vanishing of its free entry at that point. These have the same ranks as evaluation against the moving coprime pair in degrees one and $r-1$, since the original kernel has an arbitrary free value there. If the presentation is the transpose, take the relative dual as described below.

### A marked first matrix at the other lift

Here the smoothing is **to the locus with neither section**, of dimension $n$. Work at a general point of the missed locus, away from contacts. All the local rank-one loci just used are dense up to their rank-zero limits by the freely varying coefficients. The argument below uses an ordinary point $p\in\ell$ and the mark on $L'$ above it. The graph row of the ordinary two-generator module is a surjection to $\mathcal O_L(h)$, with $h=1$ in the pencil case and $h=0$ for the quartic graph matrix. At the marked point the missed functional is the corresponding row at the other lift. Thus in the ordinary module replace the generator it uses by $I_p$. On the graph divide the induced row by the equation of $p$ on $\ell$, giving a surjection to $\mathcal O_L(h-1)$. Taking its kernel after pullback is exactly the marked sheaf. The two halves of the original point condition account for one mark and the one degree on the graph. This description also follows immediately by restricting to the two disjoint local sheets.

For the pencil take the linear column $(m,-l)$ where $m$ cuts $p$ on $\ell$ and $l(p)\ne0$, with row $(l,m)$ on the line. Use coordinates $X=(m,h_1,h_2)$ for $I_p$, where $h_1,h_2$ cut out $\ell$. For the second column $(Q,G)$ subtract a multiple of the first so that $G(p)=0$. Singularity of the determinant at $p$ is exactly $dQ(p)=0$ in these coordinates. This is the general missed condition, since away from $L$ the linear column has an invertible entry and the mark is the unit on an ordinary hypersurface. Resolve $I_p$ by the three Koszul columns with syzygy $X$. Write $Q=mD_0+h_1D_1+h_2D_2$ with all $D_i$ vanishing at $p$. Cancel the pivot of the linear column at the generator $m$. The remaining target is $\mathcal O\oplus\mathcal O(-1)^2$ and the graph row uses just the unit. The last column has entries $G+lD_0,D_1,D_2$ up to signs. Its first entry is through $\ell$. We can arrange that its differential at $p$ also vanishes, by changing $D_0$ by multiples of $h_i$ and compensating in $D_i$ by multiples of $m$. This uses $l(p)\ne0$ and keeps $D_i(p)=0$.

In rank three the presentation before the graph kernel now has four quadratic columns with a syzygy $(X,0)$. The fourth column is a combination $D X$ with the first row of $D$ through $\ell$. Indeed an ordinary form through $\ell$ with zero first jet at $p$ belongs to $I_\ell I_p$, by these coordinates. Change the syzygy to $(X,\epsilon)$ and the first three columns to $M-\epsilon D$. This gives the required cubic with neither section. In rank four the last column is cubic and the syzygy starts in degree three, so the same change cancels the last column and gives the required three quadratic columns. In both cases the graph quotient stays fixed. These arguments take place over an open chart of the general singular flag. Its closure includes proportional linear columns, by the independent coefficient tests above.

For the first quartic graph matrix the original target is instead $I_L\oplus\mathcal O(-1)$. Resolve the first ordinary generator by $I_p$ as before, now with $X=(m,h_1,h_2)$ and graph row on the generator $m$. At a general rank-one miss use the nonzero lower entry of the quadratic column to make the lower cubic entry vanish at $p$. The top cubic through $\ell$ is singular there by the rank-one condition. It lifts through $h_1,h_2$ with both coefficients vanishing at $p$. The syzygy is $(X,0,0)$, with the first four columns linear and the last quadratic on the target $\mathcal O(-1)^4$. Its last column vanishes at $p$ and can be chosen zero in the row $m$. Add $\epsilon$ in the last syzygy slot and compensate on the first three columns, keeping that row through $\ell$. Cancellation gives the linear square with a graph quotient to $\mathcal O_L(-1)$ used above. In particular both sections disappear.

When the presentation being smoothed represents the complementary marked ideal, dualize the family relative to its support with the indicated twist. The relative dual is flat over the disc by torsion freeness over the parameter. Its central fibre injects into the dual of the unmodified CM hull by base change for the dual triangle. The discrepancy is supported at the mark and has length one by the polynomial, since a point has zero ordinary dual and first Ext into the surface unit. At the general conjugate mark the positive hull is cyclic there, making this kernel unique. At a canonical mark the ambient unit lifts and the proper quotient killing it is the canonical one as in the [graph deformation](CALCULATION.md#the-intersection-with-the-marked-family). Thus the same smoothings work for the transpose. Each one-mark singular stratum of transverse rank four has dimension $n+3-4=n-1$. Its smoothing to dimension $n$ proves the regular sign by the single reverse argument, and the two-row argument extends this to rank zero.

### A whole fibre away from the line

At a general missed vertical pair away from $\ell$ the support is singular over its projection $p$ and the mark removes the whole fibre. This time resolve the point in the ordinary presentation of $I_{(H,f)/P}(1)$ and keep the quotient to $\mathcal O_L$ unchanged, since $p\notin\ell$. One linear pivot again cancels. For clarity, choose the generator removed at $p$ by taking the value of the ideal there, so the corresponding entry of the relation column vanishes at $p$ and the other is nonzero. Generically the vanishing linear entry is nonzero on $\ell$. The row after cancellation therefore uses the unit up to linear row shifts. Subtract a multiple of the relation to make the lower entry of the other column vanish at $p$. Singularity gives zero first jet of the upper entry just as before. After lifting through $I_p$ and cancelling, the new column vanishes at $p$ and the unit entry is through $\ell$. Since $p$ is off $\ell$, the product-ideal identity in the cubic proper calculation applies directly. The same syzygy deformation gives the family with neither section, and the relative dual gives the full positive modification. Its degree-two discrepancy consists of one point on each sheet by the ordinary construction away from the graph, or simply by symmetry near the two lifts. The transverse rank is six. Here the singular dimension is $n+5-6=n-1$, again one less than the smoothing dimension.

## Ground family with two marks

Use the positive presentation from [the middle quintic](CALCULATION.md#the-forward-equations-with-two-marks), now with the ordinary forms above. In a contact frame write $H=uv D+yE$, $Yg=uv R+yT$. For generator values $a,b,x$ the equations are
$$
 f b+A a=0,\qquad yx-vD b+vR a=0,\qquad ux+E b-T a=0. \tag{1}
$$
In a smooth-plane frame take $H=y$ and adjust the other normal to $uv$, absorbing the change into $A,g$. This gives
$$
 yx+vga=0,\qquad ufx-Aa=0. \tag{2}
$$
In a singular-plane frame take $H=uv+yE,\ Y=y$, with the harmless rescaling by units understood. At simple contact the two sheet equations are independent. Off the graph and its conjugate use $Hb-Yga=0$ and $fb+Aa=0$ up to a change in $b$.

We detail the reductions, since a proof with a freely varying sheet derivative for $A$ would fail here. In the cyclic charts the potential to first order in the reverse variables is the sum of those variables times the independent equations, after removing regular pairs. At the split module add the trace determinant. We use the [point calculation](CALCULATION.md#the-point-equations-and-the-single-reverse-direction) and the [formal comparison](CALCULATION.md#a-cyclic-double-point-with-two-missed-values) of the main notes. The following convention specifies the use of a general smoothing in a reduction. At order $j\ge2$ in the reverses, terms in the derivatives of the displayed model are removed by changes at order $j-1$ in the forward coordinates and order $j$ in the reverses. For a trace determinant the forward changes at order $j-1$ must preserve it. Arbitrary changes of the trace coordinates at order $j$ remove multiples of its minors. A test of the remaining coefficient on a general reverse line amounts to writing the reverses as a common parameter times a direction. After dividing the part linear in that parameter by it, remove the nondegenerate transverse pairs. If the reduced critical value is identically zero, its next coefficient vanishes on the critical locus of the model in that direction. This follows by substitution, since the variations of the already stationary coordinates make zero first-order contribution. The argument works after every finite change of variables, locally on the general stratum. A vanishing on a dense open is used only with the explicit ideal reductions below. They apply also to completed rings, by completion of the homogeneous identities or by the given substitutions. The formal cyclic charts are used to compare completed critical schemes, with the same étale and Milnor Euler argument as in the main calculation.

### Different projections and nonvertical cyclic pairs

For a unit $a$ the first row in (1) evaluates by $A$, and the other two are the relations for the complementary graph ideal with normalized first value. When $a$ is zero in the residue field and $b$ is a unit, use the variations of $f$ and the strict plane chart. On $L$ a zero plane normal requires the singular contact. There the transverse displacement and the plane parameter are independent. Off the graph and its conjugate the plane incidence uses the plane parameter, and at a node the nonzero tangent paired with the Hessian gives the next value. In the other cyclic chart put $x=1$ and eliminate the two normal coordinates at $a=b=0$. One is left with $fb+Aa=0$. The ordinary first jets evaluate on a nonvertical pair. For the low linear form a derivative normal to the plane may be obtained by the redundant lift, with the compensating change of the other generators. Equivalently, if the only nilpotent value is that of $b$, its first displacement is in the plane by $Hb=Yga$ and (1) linearized at the canonical point. The centered length-two algebra calculation then gives the single rank-four test, or a full pair on the line. In the latter test $f$ and $A$ supply all values even on a double divisor. For $g$ on the opposite side the two first jets are available already in degree one.

At two pure misses of one kind the [cyclic double-point argument](CALCULATION.md#a-cyclic-double-point-with-two-missed-values) applies. For the pencil, both forms of the pencil vanish on the line at a double miss. With $c$ the equation of the divisor use the graph row $(\epsilon a',c)$ for a coprime quadratic $a'$. At zero the free generator loses the two values on the divisor. A high column through the limit lifts since the restriction to the line of its free entry is divisible by $c$, and one adjusts the other entry by the corresponding multiple of $a'$. This works in the transposed chart by relative duality as above. For the quartic complementary side use the [linear and quadratic coprime limit](CALCULATION.md#two-marks-in-the-ordinary-family) with $a'$ linear. Thus the same-side smoothings are to dimension $n$.

At a single miss the singular locus with a free remaining mark has dimension $n+1$ and the smoothing has dimension $n+2$. It is dense among the flags where just this equation is missed. For distinct projected points all required ordinary values separate. A regular second point may be moved off the curve in the regular incidence. Indeed its possible excess projective fibre has dimension at most one on a curve and at most two at the isolated common normal zeros on the graph. The centered-pair chart gives the same density for a nonvertical double point. The case where the other equation also becomes critical is treated next.

### Opposite misses at distinct projections

For a point on $L$ and a point on $L'$ the two singular tests are $f(p)=A(p)=0$ and $g(q)=A(q)=0$. With distinct projections these give two independent rank-four pairings. Their joint singular set has dimension $n+6-8=n-2$. We need the joint smoothing, since a direction without a sheet derivative may have zero mixed obstruction.

At a general such pair let $l$ cut out $p$ on $L$, write $f|_\ell=\lambda l$, and choose an ordinary linear form $B$ independent of $l$ on $\ell$. Write $A=lZ+C$ where $C$ is through $\ell$ and $Z$ is of degree $r-2$. Since $l(q)\ne0$ and $A(q)=0$, one has $Z(q)=0$. We can arrange $dC(q)=0$ by changing the two normal derivatives of $Z$ there. This is possible even for a linear $Z$. Use
$$
 H_\epsilon=H+\epsilon\lambda B,\qquad
 P_\epsilon=H_\epsilon A-\epsilon B f Z+Y f g .
$$
The pencil $(H_\epsilon,f)$ has graph map $(\epsilon B,l)$ in a line frame. At zero its kernel loses exactly the single value of $H$ at $p$ and the displayed support lifts through the family. For general nonzero $\lambda$ the pencil separates from the graph. The support remains singular at $q$, since the correction to $P$ is $\epsilon B(\lambda A-fZ)$, with both value and first jet zero there. Its dual with the second point retained is a marked first family, singular at the conjugate mark. The preceding one-mark calculation therefore puts the general two-miss flag in the closure of the CM family of dimension $n$. In the local two-point chart neither reverse can stay zero on that family, since the corresponding point defect would persist.

This dimension statement suffices also for the formal argument. For two independent pairings $Q_1,Q_2$ with reverse variables $s,t$, pure higher terms can be removed modulo mixed terms by the single smoothing, with the second equation imposed. Its quadric ideal is reduced. In a mixed term remove multiples of the eight transverse variables by shifting the paired variables with a factor $s$ or $t$. This leaves $sQ_1+tQ_2+stJ(s,t,b)$ where $b$ consists of $n-2$ spectator variables. On the open set with both reverses nonzero all eight transverse variables must vanish. A component of dimension $n$ there forces the residual critical value to vanish identically. Thus the mixed term too is removable. The argument at a general pair gives the full reduction by density on the smooth common singular locus. The weighted model has zero potential on its circle-fixed part.

### Vertical pairs with a common generator

First work off $\ell$. For a unit $a$ take the ratio $b=c+d\xi$ in the fibre algebra, with $1,\xi$ a basis. The three ordinary position differences and $d$ give a vector of length four. Use a second normal nonzero at the projected centre. The two constant equations eliminate the values of $g,A$ and the remaining equations are a free two-by-four matrix on this vector. Its last column comes from the values of $H,f$ and the remaining columns from ordinary first jets. This also follows by using the lifted $g$ and absorbing multiples of $H$ into $b,A$. The only singular ranks are one and zero. The [matrix calculation](CALCULATION.md#the-two-resolution-limits-of-linear-squares) applies with the full-fibre smoothing above. If $b$ is a unit with $a$ zero in the residue field, the two distinct normals of the linear pencil give the two transverse motions when $a$ is zero throughout. At a nonzero nilpotent ratio the constant values of $g,A$ supply the differences. For separate lifts with distinct ratios the independent equations already use the two constants in each row. This covers the case where the two units occur on different sheets.

Over $\ell$ first suppose $a$ is a unit. Normalize it to one. In the [full fibre identity](CALCULATION.md#the-full-fibre-at-the-graph) use the opposite graph, $g$ for the varying plane form, and $b$ for the image denoted there by $\beta$. In that notation the first equation after scalar elimination is $xc-y(g_1-jG)=0$ and $b_1=c+lG$. Since $g_1$ is a combination of $t_1,l$ with free coefficients, the remaining linear entry in $A+fb$ gives exactly the following equations after renaming variables:
$$
 Q_1=P c+W B\cdot b',\qquad Q_2=F c+C\cdot b',\qquad b'=(t_1,j,l).
$$
Here $P,W$ are the constant ordinary normals, $F$ is the constant entry of $f$ and $B,C$ are free triples. The third coefficient needed for $B$ comes from $G$, and the three for $C$ from the ordinary first differences of $A$ after its constant is eliminated. The ratio coordinate $c$ may be nonzero. Even at $g=0$ the two derivatives vary. The graph identity uses no inversion of a plane coefficient and includes a singular plane at a branch double point.

We give the reduction of $sQ_1+tQ_2$ because the factor $W$ prevents treating all entries as independent. In positive reverse degree the derivatives dispose of
$$
 sc,\quad s B\cdot b',\quad sW b',\quad tc,\quad t b',\quad
 sP+tF,\quad sWB+tC .
$$
Terms containing $b'$ can remain only with pure $s$. They are tested on $P=W=c=B\cdot b'=C\cdot b'=0$, where general $b'\ne0$ gives a single miss with one free point. The two scalar products form a reduced complete intersection with dense $b'\ne0$ by dimension. Thus these terms are removed, also using $sP=-tF$ and $Q_2$.

At $c=b'=0$ eliminate every $tF,tC$. At order $j$ this leaves a pure $s^j$ term and terms $s^{j-i}t^i$ for $i>0$ with coefficients independent of $F,C$. In the chart $t\ne0$ substitute $(F,C)=-(s/t)(P,WB)$. This is generically the full-fibre smoothing away from $\ell$, with transverse rank six after eliminating one regular equation. Distinct positive powers of $t/s$ must vanish separately. The pure coefficient therefore belongs to the ideal of the proportional rows. Explicitly its generators are
$$
 P C_i-W F B_i,\qquad B_i C_k-B_k C_i.
$$
One can verify this by mapping $F,C_i$ to $Pz,WB_i z$ respectively. Interchange the $B,C$ indices and then replace $P C_i$ by $WF B_i$ to identify monomials with the same image. We also have vanishing at $P=W=0$ with arbitrary $F,C$, by the single-miss test above, including the closure at $b'=0$. Thus the second set of minors is needed only with a factor $P$ or $W$. Their multiples by $P$ follow from the first set, and their multiples by $sW$ are removed by $sWB+tC$. The first set times $s$ is removed by these same relations. This proves reduction at every order. Assign weight one to both reverses and minus one to $c,b'$, with the other variables fixed.

Next suppose $x$ is a unit and $a$ is not a common unit. In (2) put $x=1$. Take the ordinary coordinates $X=uv,y,t_0$ with $t_0$ along the line, and write $v=u+\rho$, $X=w+ju$, $t_0=t+du$ in the algebra. The normalization of the coefficient of $u$ in $v$ is by a unit near the fibre as in the [quintic calculation](CALCULATION.md#the-forward-equations-with-two-marks). At unramified lifts one can extend the line value of the covering coordinate so that $X$ is transverse to $y$ before this normalization. At a smooth plane over a contact, transversality follows from the branch equation. Put $a=p+qu$. The first equation eliminates $y$ and the linear coefficient of the second eliminates $f_0$. With subscripts for entries in $1,u$, the remaining equation is
$$
 p A_0+w(q A_1-f_1)=0,\qquad
 -y_1=(p+jq)g_0+\big[jp+(w+j(j-\rho))q\big]g_1 .
$$
Here $f_1,g_1$ are combinations of $d,j$ and $A_1$ is a combination of $d,j,y_1$. These identities follow from $u^2=w+(j-\rho)u$ and are checked in `short_grade_identities`. Absorb the multiple of $p$ in $A_0$. This gives
$$
 p A'+w(dB+jC)=0 .
$$
At a common zero of $B,C$ the two are independent coordinates. For $q\ne0$ this follows from the two derivatives of $A$. For $q=0$ both derivatives of $f$ would have to vanish together with its value, impossible on the ordinary plane. In a singular-plane frame at the contact the equations instead give $y=vb$ and $u+Eb=ga$. If $a$ is a nonunit and $x=1$, then $g$ is a unit, since $b$ lies in the socle and $E$ has zero value there. Substitute for $a$, leaving $u A/g+b(f+EA/g)=0$. This is the same scalar calculation with $b$ as the ratio and $A/g$ now supplying the two free derivatives. At the contact $E=0$ the coefficient of these derivatives is a unit. A chart using only $b$ as unit at a branch fibre is impossible by (1), since either the first-order coefficient of $v$ or the constant of $E$ precludes it.

The gradient ideal of the scalar model is the intersection of $(p,A',w,dB+jC)$ and $(p,A',d,B,j,C)$. At a regular value of the factor $dB+jC$ use only the first test. Generically the two components give a single miss and an ordinary vertical miss off $\ell$. Their transverse ranks four and six correspond to smoothings to $n+2$ and $n$. Thus the same reduction gives the regular sign. Opposite weights on $p,A'$ and on the two derivative pairings suffice.

### Opposite lifts with different units

On two distinct lifts above $\ell$, if neither $x$ nor $a$ is a common unit, the assignment with ambient value on $L$ and canonical value on $L'$ is regular by the separate variations of $g,A,y,f$. For the other assignment put $x=1$ on $L$ and $a=1$ on $L'$ in (2). Near the two lifts respectively set $\lambda=v a$ and $\mu=u x$. Write $X_p,X_q$ for the two values of the ordinary normal $uv$ and $d$ for the difference along the line. The four equations are
$$
 y_p=-\lambda g_p,\quad X_p f_p=\lambda A_p,\qquad
 y_q\mu+X_q g_q=0,\quad A_q=\mu f_q .
$$
Eliminate $y_p,A_q$ and set $B=X_p-\lambda\mu$, $T=X_q-\lambda\mu$ and $Y=y_q+\lambda g_q$. Taking the first differences of $A,f,g$ in the three ordinary coordinates and absorbing a multiple of $\lambda$ into $f_p$ gives the exact remaining equations
$$
 Q_1=Y\mu+T g,\qquad Q_2=B f+\lambda(YF+TE+dD).
$$
Here $g=g_q$, and $F,E,D$ are free from the ordinary first differences of $A$. The substitutions, including signs of the differences, are checked in `short_grade_identities`. Put $z=(Y,T,d)$, $v'=(F,E,D)$ and $w'=(\mu,g)$. There is an additional mixed term. The model is
$$
 W_*=sQ_1+tQ_2+stD. \tag{3}
$$

To compute its coefficient take $\lambda=Y=T=d=\mu=g=B=f=0$ in these local coordinates. The earlier smoothing with $(\epsilon B_0,l)$ on the graph, now with $p,q$ at the same projection, still applies to the first point. Here $B_0$ is an ordinary linear form nonzero at the point, and the scalar $\lambda_0$ in $f|_\ell=\lambda_0 l$ is unrelated to the local ratio. Take $A=lZ+C$ with $C$ through $\ell$. On the other lift the missing equation $H b-Yg a=0$ acquires at first order the value $B_0 Z$ up to a unit, since the support becomes $H_\epsilon A+f(Yg-\epsilon B_0Z)$ with $H_\epsilon=H+\epsilon\lambda_0B_0$. There is no first-order contribution from varying the marked ratio or point at this singular equation. On the common locus $Z$ is the line derivative of $A$ in the $l$ coordinate, hence $D$ up to a unit. The deformation parameter is a reverse parameter to first order. Indeed the graph image ideal in the family is $(\epsilon B_0,l)$ with reduced point defect, as in the [relative-dual test](CALCULATION.md#a-mark-of-each-kind-at-distinct-points). This uses no division by $\lambda_0$ and remains true when the pencil already contains $\ell$. Rescale $D$ and inversely rescale $d$ to normalize the unit, preserving $Q_1,Q_2$.

Here is the formal verification that no further term changes the weight. At each reverse order use the derivatives of $sQ_1+tQ_2$, including
$$
 sY,\ sT,\ tB,\ tf,\ t\lambda z,\ t(z\cdot v'),\
 t\lambda D,\ s w'+t\lambda(F,E) .
$$
Replace factors $s w'$ by the indicated $t$ terms. For pure $s$ the test is at $Y=T=\mu=g=0$ with $B f+\lambda dD=0$. This last equation defines a domain and the general flag has just one miss. For pure $t$ first use $\lambda=0$ with $Y\mu+Tg=z\cdot v'=0$. This is a reduced complete intersection with dense $(Y,T)\ne0$, again a single miss. Thus the remaining pure $t^j$ term is divisible by $\lambda$ and may be reduced modulo $z,D$. In a mixed term set $Y=T=B=f=0$ and use $\lambda d=\lambda D=dD=0$. The coefficient no longer needs $w'$.

At $d\ne0$ the two-miss smoothing at different projections tests the mixed terms. At $\lambda\ne0$ use $Y=T=d=D=0$ and $w'=-(t/s)\lambda(F,E)$ with $st\ne0$. This is generically the full fibre away from $\ell$, since the ordinary normals there are $X_p=X_q=\lambda\mu$ and $y_p=y_q=-\lambda g$. All these tests also work at higher orders with the normalized $stD$ in (3). When $\lambda$ is a unit shift $d$ by $s/\lambda$. When $d$ is a unit shift $\lambda$ by $s/d$ and compensate on $w'$ by a multiple of $t(F,E)/d$. In the single $t$ test one of $Y,T$ is a unit, so $tD$ is absorbed in $Q_1$ by a change in $w'$. Thus the model itself has zero reduced critical value on the test charts.

For the vertical test divide the order-$j$ coefficient by $t^j$. The mixed terms have strictly positive powers of $s/t$, whereas the remaining pure coefficient after substitution for $w'$ has only nonpositive powers. The latter must vanish on the proportional vectors $w',(F,E)$, whose minor times $t\lambda$ is already removable by the displayed derivatives. Together with the $d\ne0$ test this leaves only terms of the form $stD$ times a series. At order two its coefficient was computed above. At higher order rescale $D,d$ inversely by a unit with constant one to remove it, without changing either forward equation. This proves (3). For example take weights $2,2$ on $s,t$, $-4$ on $D$, $2$ on $d$, zero on $\lambda$, $-1$ on $B,f,Y,T,\mu,g,F,E$. Every monomial has weight zero and the fixed potential vanishes.

At a point of (3) with $d$ or $\lambda$ nonzero the shifts above and the corresponding regular transverse charts give the same conclusion. If $D$ is a unit at a joint miss, give it weight zero and use weights $-1,1$ on $s,t$, zero on $\lambda,F,E$, $-1$ on $Y,T,d$, two on $\mu,g$, and $-1/2$ on $B,f$, doubling the weights to make them integral. The fixed potential again vanishes. The two missing equations at $d=D=\lambda=0$ are the case needing the full reduction.

## The split module at a double mark

Use lower entries $L_0$, diagonal differences $d_0$ and upper entries $z_0$ for the three coordinate matrices as in the [split chart](CALCULATION.md#the-split-length-two-module). In this section abbreviate them to $L,d,z$ and put $\Delta=\det(L,d,z)$. Commutators are the derivatives of $\Delta$, so first-order expressions below can be computed modulo them.

First dispose of the one-equation cases. Off the projected line, the two distinct generator values force $H=g=f=A=0$ and all four values vary. For independent $b,a$ near the line the [second split chart](CALCULATION.md#the-split-pair-in-degree-five) uses the constant gradient of the strict plane. Only the values of $A,f$ are needed in the last row. For $b,x$ independent and $a=0$ the plane must be singular at a contact. After eliminating the three point translations, plane parameter and constant of $f$, the residual equation has gradient the two plane derivatives of $f$ and zero sheet entry, plus the product of the other ambient value and a free scalar coming from $A$. This is the last split chart in degree five with the sheet coefficient zero. Its gradient is nonzero since the plane form is linear, nonzero and vanishes at the point. Thus the constant-vector split proof applies. This covers a neighborhood of each such point. For $x,a$ independent on an unramified lift, one sheet equation is a unit. One row then evaluates, and the other is the constant-gradient case or has a free three-gradient from the ordinary derivatives of $A$ in an étale frame.

### The two equations at a contact

Let $x=e_1,\ a=e_2$. We use ordinary coordinates $t_0,y,X=uv$ and sheet coordinate $u$ with $v-u$ a parameter along the line. In a smooth-plane frame the difference $v-u$ itself may be taken as $t_0$ near a simple contact. Use the indices $1,2,3$ on the trace triples for $t_0,y,u$. If necessary scale the two sheet equations by the same unit or use an ordinary normal with unit coefficient. In a singular-plane frame write $H=X+yE$ with $Y=y$. This uses the branch equation minus its restriction to the line for $X$, and the simple zero of the graph value of the covering coordinate for $t_0$.

After two regular eliminations in (2), or four in (1), the potential to first order in the two reverse entries is
$$
 W_0=\Delta+s(L_2+pq)+t(z_1 C_1+z_2 C_2+p z_3 K+\alpha\beta). \tag{4}
$$
In particular the coefficient of $z_3$ cannot be varied as an independent third coordinate. Here are details of the reduction.

* For (2) put $p=v_{22}$, $q=g_{22}$, $\alpha=u_{11}$. Eliminate $y_{11}$ and $A_{22}$. The first remaining component is $L_y+L_v g_{12}+pq$. Shear $y$ by $v g_{12}$ simultaneously on all three trace vectors. This preserves the determinant. The other component is $A_{12}-u_{21}f_{12}-\alpha f_{11}$, using the commutator of $u,f$. Every ordinary upper entry is a combination of $z_1,z_y$ and
$$
 X_{12}=\alpha v_{12}+p z_3 .
$$
Take $g$ on the plane in $t_0,X$. Thus $g_{12}$ also lies in the ideal $(z_1,\alpha,p z_3)$, and after the shear the second component has the asserted form. The values $\beta,C_1,C_2,K$ are free from the value of $f$ and the three ordinary derivatives of $A$.
* For the singular frame write $b=(b_1,b_2)$. The rows are $y e_1-vb$, $u e_1+Eb-g e_2$ and $fb+A e_2$. Eliminate the first components of the first two and the second components of the last two. Shear $y$ by $-b_1 v$ and take $p=v_{22}, q=-b_2, \alpha=b_1$. The last remaining component is $A_{12}+b_2 f_{12}+b_1f_{11}$. Take $f,g$ on the plane in $t_0,y$. We have $u_{11}=g_{12}-E_{11}b_1-E_{12}b_2$. Substitution in $X_{12}=u_{11}v_{12}+p z_3$ puts $X_{12}$ in $(z_1,z_2,\alpha,p z_3)$, since the coefficient to be inverted is one at the split point. Again $f_{11}$ and the three derivatives of $A$ vary independently after the constant equation. This proves (4).

The linear coordinates used in the two paired products are independent. In the first frame $u_{11}$ and $v_{22}$ use the two independent sheet motions. In the second the unsolved sheet motion and the two entries of $b$ are free. All coefficient changes above are invertible at the split point. If one scalar in either pairing is a unit the corresponding regular elimination applies.

### Formal reduction of (4)

Write $C=(C_1,C_2,pK)$. At order $j\ge2$ in $s,t$ we are allowed multiples of the two forward equations and all the minors of $(L,d,z)$. Further removable terms are generated in positive reverse degree by
$$
 sp,\quad sq+t z_3 K,\quad t\alpha,\quad t\beta,\quad
 tz_1,\quad tz_2,\quad tp z_3,
$$
$$
 s L_2,\quad s L_i+t C_2 z_i\ (i=1,3),\quad
 s d_2,\quad s z_2,\quad t C_1 z_3,\quad
 t(d\cdot C),\quad t(L\cdot C).
$$
The first line uses the scalar derivatives. For the second use the first equation together with $sp$, the two simultaneous elementary shears in coordinate two, shifts of $L$ along $d,z$, a shear in coordinate one, and shifts of $z$ along $d,L$. Each listed change involving a trace vector preserves the determinant. They can be used one at a time with variable coefficients. Products of such changes affect the next orders only. In particular terms containing $s L_3$ or $sq$ may be passed to higher powers of $t$.

1. For pure $s^j$ set $p=q=L=d_2=z_2=0$. The remaining ideal is generated by $d_1 z_3-d_3 z_1$ and $z_1 C_1+\alpha\beta$. It is prime by the two-vector parametrization and adjoining the pair $\alpha,\beta$ with given product. Its general member has a distinct one-point miss and a regular second equation. After transverse elimination it has zero reduced critical value by the one-mark smoothing. Hence the pure coefficient is removable.
2. For pure $t^j$ set $\alpha=\beta=z_1=z_2=0$. First put $z_3=0$. The remaining conditions are
$$
 L\times d=0,\qquad d\cdot C=L\cdot C=0,\qquad L_2=-pq .
$$
This ideal too is prime. Put $L=a h,d=b h$ and impose $h_1 C_1+h_2 C_2+h_3 pK=0,\ a h_2+pq=0$. With $p$ inverted eliminate $q$, obtaining a domain. At $p=0$ the two relations still have codimension two, so this complete intersection has no component or embedded associated prime on $p=0$. Taking degree zero for weights $1,1,-1$ on $a,b,h$ gives exactly the four indicated conditions by extracting $a$ or $b$ in multiples of the first relation. Generically there is a single miss and the other equation evaluates. Vanishing there leaves only $t^j z_3$ times a coefficient, which may be reduced modulo $p,C_1,L_1,L_2,d_1,d_2$ by the listed changes and minors.
3. For mixed terms the reductions leave coefficients in $d_1,d_3,z_3,C_1,C_2,K$ modulo $d_1C_1,d_1 z_3,C_1z_3$. In fact $t(d\cdot C)$ and $sp,s d_2$ give the first product. At $d_1\ne0$ the general test with $C_1=z_3=0$ gives the opposite misses at distinct projections. The reverse directions are arbitrary. For the displayed model this can be seen by subtracting multiples of $d$ from $L,z$ to eliminate the two transverse pairs of $\Delta$. The only mixed correction is a multiple of $st pK/d_1$, removable by shifting $q$. The longitudinal coefficient of $z$ is free via $C_1$. Thus the reduced critical value of the model on this test is zero. It follows that only multiples of $z_3$ or $C_1$ can remain in the mixed coefficients.
4. For $z_3\ne0$, eliminate two transverse pairs by subtracting multiples of $z$ from $L,d$. The reduced model is exactly
$$
 s(L_3 z_2/z_3+pq)+t(z_1 C_1+z_2 C_2+p z_3 K+\alpha\beta).
$$
Use $st\ne0$. At zero reverse scale take $p=\alpha=\beta=z_1=z_2=d_1=d_2=L_1=L_2=C_1=0$ and
$$
 L_3=-(t/s)z_3 C_2,\qquad q=-(t/s)z_3 K .
$$
This is generically a pair of distinct lifts of a full fibre off the projected line. In fact the two ordinary differences vanish. In the first frame the ordinary centre $y$ has value $-z_3 q$ and in the second it is $-z_3 q$ up to the sign of the frame. The eigenvalues separate generically. The two generator values generate the cyclic quotient, and the proportionality in the displayed conditions is the missing direction of the vertical matrix. The full-fibre smoothing applies. The reduced model itself has zero critical value by the displayed elimination. Divide the tested order by $t^j$. The mixed multiples of $z_3$ have only positive powers of $s/t$, whereas the remaining $t^j z_3$ term has only nonpositive powers. The former vanish. The latter is divisible, beyond $z_3$, by $L_3 K-q C_2$, the proportionality minor. Its multiple by $t z_3$ follows from $s L_3+t C_2 z_3$ and $sq+t z_3 K$.
5. The only possible remainder is $st C_1 R$. It can be removed exactly. Put $b_*=1-Rd_3$ and $M(v)=(b_*v_1+R d_1 v_3,v_2,v_3)$. In (4) substitute
$$
 L'=M(L)+t C_1 R e_2,\qquad d'=d/b_*,\qquad z'=M(z).
$$
The determinant changes by $t C_1 R(d_3 z_1-d_1 z_3)$. The change in $t C_1 z_1$ cancels it, leaving precisely $st C_1 R$. This is invertible even in degree two and is checked in `short_grade_identities`. Higher-order versions approach the identity in the reverse filtration. This completes the induction.

Use weights two on $L,z$, minus four on $d$, minus two on $s,t$, zero on $p,C_1,C_2,K$, two on $q$ and one on $\alpha,\beta$. The fixed potential is zero. The number of eliminated pairs is even in ambient dimension, and the extra trace coordinates at a split point change dimension by four compared with the cyclic calculation. Thus the Behrend sign is the regular sign throughout. This gives the two coefficients in the initial table and completes the check of the short degree-three sectors.
