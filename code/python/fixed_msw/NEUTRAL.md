# The neutral coefficient at grade r + 3

[Repository guide](../../../README.md) · [Coverage](COVERAGE.md) · [General assumptions](CALCULATION.md) · [Generator](pairs.py) · [Numerical checks](verify.py)

This note treats 16 further entries of the $d=0$ series. The [rank-seven boundary on X8](OCTIC_SEVEN.md) also involves pencil pairs and is treated separately. The geometric arguments are research calculations for independent review. The calculation uses one Hilbert polynomial throughout. It has no curve-invariant inputs and uses no change of stability.

| Threefold | Ranks | Absolute Fourier grades $j=r+3$ |
|---|---:|---:|
| X5 | 4–10 | 7–13 |
| X6 | 5–10 | 8–13 |
| X8 | 8–10 | 11–13 |

Write $n=r+3$, $m=h^0(\mathcal O_X(r))$, $M=m-2(r+1)$ and $h=M-n$. Use $e=e(X)$, $N$ for the number of degree-one graphs and $p_n$ for the coefficient of $q^n$ in $\prod_{j\ge1}(1-q^j)^{-je}$. The formula in the normalization of the [data tables](CALCULATION.md#lattice-and-first-allowed-grade) is
$$
 \boxed{\displaystyle
 \overline\Omega_{r,0}[n]=(-1)^{m-1}
 \left((m-n)p_n+(M-1)(e+4)N^2\right).}
$$

The first term counts the point modifications with the expected number of independent conditions. The second includes both the excess when evaluation fails and all sheaves with two positive curve degrees. Their combination simplifies because a repeated graph and two disjoint graphs give the same total after restoring the evaluation excess. The two sources of this equality are computed separately below.

## Cases at this polynomial

The [signature test](bounds.py) in [marked_correction](pairs.py), with a [separate reduction for X6 in rank five](CALCULATION.md#further-reductions-at-ranks-four-to-six), permits exactly the full signatures of degrees $(0,0)$ and $(1,1)$, with minimum losses $0$ and $n-1$. The same slope and absence-of-sections arguments as for the [first pair](CALCULATION.md#separating-the-two-cases) give disjoint cases and stability. The first is a surface ideal $I_{Z/P}$ with $P$ of degree $r$ and $\operatorname{length}Z=n$. The second has a pair of rigid lines $L,U$. In this note a line includes a graph on a cover. Their normal bundles are $\mathcal O(-1)^2$. Neither line can spend a unit of genus. There is either one mark on a CM pair or one unit of colength in the sum of the CM sheaf and the surface unit. Here CM means Cohen–Macaulay.

The charts use the [two ideals](CALCULATION.md#the-family-with-two-curve-ideals), their dimensions and higher vanishing. In particular $r\ge kw-1$ and $r\ge 2w$, where $k=H^3$ and $w$ is the extra coordinate weight. For $L=U$, multiplication of the tensor ideal gives $I_L^2$ with kernel $\mathcal O_L(2)$ before twisting. The dimensions of the tensor space, its kernel and its image are $M,n,h$. The product supports generate the full quadratic normal fibre at each point, since $I_L$ is generated through degree $w$. The conormal is also generated on global sections in twist $r$ by the ambient normal sequence with relation of twist $r-kw$. We use these facts also for nonreduced divisors on the line.

For local weights we use the same [analytic cyclic deformation chart](https://arxiv.org/abs/2306.00771) and [critical-locus weight](https://arxiv.org/abs/math/0507523) as in the main calculation. At a nonzero arrow remove its free relative scalar. Setting the reverse variables to zero gives the ordinary incidence, and the terms linear in those variables give its equations. This follows by the strictly triangular twist of the two-object model. The forward equations describe deformation of the arrow, and cyclicity pairs their obstructions with the reverse variables. In the applications below there are no negative maps, the degree-zero maps of the collection are scalars, and the diagonal germs are smooth. We use only critical germs of the stated sheaves and their presentations. The common sign will be $\epsilon=(-1)^{m-1}=(-1)^{M-1}$.

## Two different graphs

For distinct, disjoint lines the CM space has support dimension $M-1$. One mark off both curves gives Euler number $M-1$ over the marked point. On either curve it gives $M+(M-2)$ by the extra generator when both normal coefficients vanish. The [regular point equations](CALCULATION.md#two-positive-curve-degrees-with-one-unit-of-slack) apply. The contribution per ordered pair in units of $\epsilon$ is
$$
 (e-4)(M-1)+4(2M-2)=(e+4)(M-1).
$$

On X8 the conjugate lines over the same base meet in four transverse points. These are the only intersections of distinct graph lines on the general models at hand. The same [contact calculation](CALCULATION.md#a-mark-at-the-contact) as on X6 applies. In coordinates $L=(y,z)$ and $U=(x,z)$ the product again supplies all four coefficients, by $r\ge8$. A contact gives $M+2(M-2)$ before including the CM sheaf with a defect in the sum. Its extra family adds one in the same sign. For the latter argument replace the elliptic $E$ by $U$. The moving marked curve still has one smooth parameter, since $H^1(\mathcal O_U(p))=0$ and the section picks out the point. In the dual triangle the quotient is now $\omega_U(-r-p)$, and the restriction space in the forward calculation is still $I_L\otimes\mathcal O_U(r+p)$. Its torsion has length one at each contact and its free term has degree $r+1-4$. Thus all higher vanishing, the two missed directions, the simple rank drop and the two local weights in the [extra-family calculation](CALCULATION.md#weights-on-the-contact-and-its-extra-family) are unchanged. The sum per ordered pair is
$$
 e(M-1)-4(2M-2)+4\big(M+2(M-2)+1\big)=(e+4)(M-1).
$$

## The repeated graph

Fix $L=U$, a nonzero $P\in H^0(I_L^2(r))$ and a lift to the tensor product. Write $D_L$ for the dual of $I_{L/P}$ on the surface. There is a splitting
$$
 D_L/I_{L/P}=\mathcal O_L\oplus\mathcal O_L(1-n).
$$
Indeed, the lift gives the projection to the first summand by the unit quotient, and the second is $\omega_L(-r)$. Changing the lift varies the splitting by $H^0(\mathcal O_L(n-1))$.

An ordinary CM pair $F_0$ is the kernel of the unit projection. An extra CM pair with one unit of colength in the sum has quotient $\mathcal O_L(p)$ by the same depth argument as at a transverse contact. The unit maps to the section $s_p$ cutting $p$. In the splitting the other entry is a section $\lambda$ of $\mathcal O_L(n)$ and must satisfy $\lambda(p)\ne0$. All these pairs, including the marked limit, have a uniform description by the inverse image of
$$
 \mathcal O_L(-n)\ \xrightarrow{(\lambda,-s)}\
 \mathcal O_L\oplus\mathcal O_L(1-n),\qquad s\in H^0(\mathcal O_L(1)).
$$
The pair of sections is taken up to common scalar. The arrow is injective as a sheaf whenever it is nonzero and has flat cokernel in families. For $s\ne0$, let $p$ be its zero. If $\lambda(p)=0$ both entries have a common factor, and this is the canonical one-point modification of the ordinary CM pair with splitting changed by $\lambda/s$. For $s=0$ the inverse image is the surface ideal of the divisor of $\lambda$ on $L$. This last limit will be used in the ordinary point calculation.

### One mark on the repeated graph

Off $L$ the integral over supports and lifts is $M-1-n=h-1$ in the common sign. At a point of $L$, write $L=(x,y)$ and
$$
 P=x(ax+by)-y(cx+dy).
$$
The generators $u=x,v=y,w$ of $F_0$ satisfy
$$
 yu-xv=0,\qquad xw=cu+dv,\qquad yw=au+bv .
$$
At the mark use their projective values. The last two equations impose independent conditions when $(u,v)\ne0$ since the three quadratic coefficients and the splitting value vary freely. One point motion supplies the first relation. The Euler number including all tensors is $M+2(M-2)$, from the canonical quotient and a projective direction with an affine value of $w$. On the deleted determinant-zero tensors $a=d=0$, $b=c$. A noncanonical value then imposes just one condition, vanishing of the splitting value at the point. The deleted number is $n+2(n-1)$. Their difference is $3h-2$.

At the canonical value set $w=1$ and eliminate $x,y$. The remaining equation is a binary quadratic form in $u,v$ with coefficients depending on the point and support. Its initial quadratic part is the quadratic normal form $P_2$ of $P$ at the point. The cyclic potential has one remaining reverse variable $s_0$ multiplying a factor with this restriction at $s_0=0$. The extra family above supplies a smooth critical graph over $s_0$ and all the $M$ support, lift and point parameters. To check transversality, work where $s=s_p$ and vary $t=\lambda(p)$ at the canonical value. Locally the new generator of the inverse image is $s_p w-t$ after a change of splitting. Modulo $F_0$ its derivative is a unit in $\mathcal O_L$. If the deformation were induced by moving the marked ordinary pair, it would have the same fixed determinant. A change of splitting gives a derivative divisible by $s_p$. A difference of lifts of the inclusion in $D_L$ gives a map from the marked sheaf to $D_L$, which extends across the mark to $F_0$ by depth and again gives a multiple of $s_p$. This proves transversality.

Translate the two remaining variables by the critical graph. As in the [elliptic contact proof](CALCULATION.md#weights-on-the-contact-and-its-extra-family), the factor and its first derivatives in these variables vanish on the graph. The potential is thus $s_0$ times a binary quadratic expression with analytic coefficients. At rank two split the form, at rank one split off a square and take the other coefficient as a coordinate, and at rank zero take all three coefficients as coordinates. The necessary derivatives are supplied by the quadratic normal fibre. In each resulting form a circle with weights $-2,1,1$ on $s_0,u,v$ preserves the potential with no fixed point on the Milnor fibre. Its Euler number is zero. The ambient dimension $M+3$ gives sign $\epsilon$. Consequently the marked integral for a repeated graph in units of $\epsilon$ is
$$
 (e-2)(h-1)+2(3h-2)=(e+4)(h-1)+2.
$$

### Weight of the extra CM pairs on the repeated graph

Here the signed integral is **zero**. We justify the weight before using the punctured vector space of supports. As in the contact calculation take
$$
 A=I_L,\quad T_p=[\mathcal O_X\to\mathcal O_L(p)],\quad
 B_p=R\mathcal Hom_X(T_p,\mathcal O_X)(-r)
$$
with the first term of $T_p$ in degree zero. The smooth diagonal motions of $A$ and $B_p$ are respectively zero and the motion of $p$ on $L$, by rigidity and $H^1(\mathcal O_L(p))=0$. The negative and degree-zero tests follow as in the elliptic case. The forward complex is $R\Gamma(I_L\otimes^{\mathbf L} T_p(r))$. In restricting $I_L$ to $L$ one now has ordinary conormal $\mathcal O_L(1)^2$ and first Tor $\mathcal O_L(2)$. This follows by the two-generator resolution. Thus after the point twist the Tor contributes $H^0(\mathcal O_L(n))$ to the forward arrow space. The restriction
$$
 H^0(I_L(r))\longrightarrow H^0(N^*_{L/X}(r+p))
$$
is the full conormal map followed by multiplication by $s_p$. Its kernel has dimension $h$ and its cokernel dimension two. There are $M+1=h+n+1$ forward and two reverse variables by duality. There are no higher forward obstructions or cross maps of degree zero or below. In particular the arrow $A\to F$ for the cone is recovered up to scalar.

After choosing splittings, the forward vector is $X_0=(P,\lambda)$ with $P\in H^0(I_L^2(r))$ and $\lambda\in H^0(\mathcal O_L(n))$. For $P\ne0$ its cone is exactly the inverse image above with $s=s_p$. One way to see the identifications is to use the triangle
$$
 \mathcal O_L(-n)[-2]\longrightarrow\mathcal O_X(-r)\longrightarrow B_p .
$$
A lift of $P$ to the tensor square gives the ordinary two-ideal map, to which one precomposes the map from $B_p$ induced by the point section. This gives the canonical mark. The difference of two lifts is in $\operatorname{Ext}^1(\mathcal O_L(-n),I_L)=H^0(\mathcal O_L(n))$, by the unit sequence of $L$. Pushing this extension to $I_{L/P}$ adds the first component $\lambda$ of the displayed inverse image. Equivalently the extra generator is $\lambda-s_p w$ with the products by $x,y$ read off from the three local relations.

Use the cyclic chart of $A\oplus B_p[1]$ near a nonzero arrow as before. The forward space is a vector bundle over $p$, since every forward vector lifts for every displacement. Hence there is no term linear in the two reverse variables $Y=(Y_1,Y_2)$ in suitable linear coordinates over the point disc. There is no diagonal potential. By vertex rescaling the quadratic part in $Y$ is $Y^{\mathsf T}H_p(X_0)Y$ with entries homogeneous quadratic in $X_0$.

At $t=\lambda(p)=0$ the tangent dimension at the canonical mark is $M+3$, the whole ambient dimension in this second chart. Its Hessian is zero. Thus $H_p=tK_p$ with $K_p$ a linear matrix. On $t=0$ the rank of $K_p$ equals the rank of the quadratic normal form $P_2(p)$. Indeed the first chart has cubic initial part $s_0 P_2(u,v)$ by the critical graph argument. The second has $tY^{\mathsf T}K_pY$ at the given point. Ranks zero, one and two give respectively no quadratic equations of the critical germ, the two independent equations from a linear factor times a square, and the three from a product of three independent linear factors. These numbers agree in isomorphic minimal germs. In particular the linear map $K_p$ on $t=0$ factors through $P_2(p)$ and induces an isomorphism on the three-dimensional space of binary quadratic forms. This follows by comparing its kernel with that of the surjective normal evaluation. The comparison extends by linearity to $P=0$ on $t=0$, since the kernel of normal evaluation has positive dimension.

We also need $K_p(0,\lambda)=0$ when $t\ne0$. This can be checked on the cone of the determinant-zero arrow solely to determine the quadratic polynomial. This auxiliary complex is excluded from the count. Its two cohomology sheaves in degrees $-1,0$ are $\mathcal O_X(-r)$ and $I_Z$ for $Z=\operatorname{div}\lambda$ on $L$. In fact the extension of $\mathcal O_L(-n)$ by $I_L$ is the pullback of the unit sequence along $\lambda$. The connecting class in $\operatorname{Ext}^2(I_Z,\mathcal O_X(-r))$ is nonzero, since the nonzero triangular arrow has only scalar endomorphisms. That group is dual to the two missed values on $Z$.

For clarity, we bound its tangent dimension directly.

* The curvilinear $Z$ has $3n$ motions. Lifting a chosen connecting class imposes at most $2(n-1)$ linear conditions. Indeed on a first-order base the dual class is a functional killing degree-$r$ evaluation. The only obstructions are its values on the first-order restrictions of sections of $I_Z(r)$. They factor through the two conormal entries on the line, each of dimension $n-1$, because $H^0(I_Z(r))=H^0(I_L(r))$ and squares contribute no derivative. The projective connecting class itself moves in one further direction. These deformations inject into the tangent of the complex since the flat cohomology and its connecting class are recovered by truncation, up to scalar.
* The $h$ determinant directions in the original forward chart are independent of these. In a deformation of a two-term cohomology object the first-order differential from degree $-1$ cohomology to degree zero cohomology vanishes when both cohomology sheaves deform flatly. For a variation of the forward map this differential is $\mathcal O_X(-r)\xrightarrow{\dot P}I_L\hookrightarrow I_Z$ by the cone, and all $h$ variations are available.

This gives at least $3n-2(n-1)+1+h=M+3$ tangent directions, the full ambient number. The Hessian vanishes, proving the assertion. Consequently $K_p$ depends only on the normal evaluation of $P$, for **every** $t$.

Set $t=1$ projectively. The three entries of $K_p$ are independent linear coordinates in the affine support variables. Terms of order at least three in $Y$ can be absorbed in these three coordinates, since the rank of their coordinate differential is three. At a fixed matrix rank the Milnor weight thus depends only on that rank by linear congruence of binary forms. For fixed $p$ and remaining $\lambda$ the nonzero $P$ lie in a punctured vector space. Each rank locus is invariant under free scalar multiplication of $P$, with a projective quotient. Its Euler number is zero. This proves the claimed vanishing of the CM integral.

## Where point evaluation jumps

In the surface ideal chart the expected contribution is $\epsilon(m-n)p_n$, as in the [ordinary calculation](CALCULATION.md#restriction-on-the-ordinary-ideal-chart). We determine exactly when the support dimension increases and then verify the sign there.

If a nonzero functional on $\mathcal O_Z$ kills all weight-$r$ values, divide out its annihilator for the multiplication pairing. This gives a subscheme of length $\ell\le n$ with a perfect pairing and the same vanishing. Work in a common affine chart. In a weighted standard monomial basis on a cover, a monomial using the sheet variable to degree $j>0$ has weight at most
$$
 wj+\lfloor n/(j+1)\rfloor-1\le n-3
$$
for $1\le j<k$, by divisor counting and the monic cover equation. On the quintic use ordinary coordinates. A mixed ordinary monomial of degree at least $n-2$ has at least $2(n-2)>n$ divisors. Thus a missed monomial requires $1,t,\ldots,t^{n-2}$ for one ordinary coordinate $t$ and $\ell\ge n-1$.

At $\ell=n-1$ the last-power argument from the first-pair proof places the scheme on a graph. At $\ell=n$ write $b(j)$ for the dimension of values up to weight $j$ in this algebra. The perfect pairing gives $b(j)+b(r-j)\le n$. For $j=1$ and, on a cover, $j=w$, the powers of $t$ give lower bounds $j+1$ and $r-j+1$, summing to $n-1$. Any extra coordinate of weight $j$ outside the span of $1,\ldots,t^j$ raises **both** bounds. Indeed $r-j\ge j$. If the coordinate is in the larger span, multiply by a power of $t$ bringing its actual degree up to $r-j+1$ within weight $r-j$. The indicated power is still independent. This contradicts the inequality. We obtain a graph in this case too. Its equation on the hypersurface has degree at most $kw<n-1$, so it is a line on $X$.

Two different lines cannot contain length-$(n-1)$ divisors of $Z$, since their common length would have to be at least $n-2>4$. For each line there are two possibilities.

* $J_1$ consists of $Z$ containing a divisor $G$ of length $n-1$ on $L$, with $Z$ not entirely on $L$. There is one missed value. Indeed any two independent functionals would both factor through the same $G=Z\cap L$, whose deficiency is one. An extra point off the line gives $n(e-2)$. At a point $p$ of $G$ the quotient of $I_G$ is a projective plane minus the one direction extending the divisor in the line. The choices of $p,G$ have Euler number $2(n-1)$. Thus $\chi(J_1)=n(e-2)+4(n-1)$.
* $J_2$ consists of the length-$n$ divisors on $L$. There are exactly two missed values and $\chi(J_2)=n+1$.

Both lie in the smooth $3n$-dimensional point chart. For $J_2$ the scheme is curvilinear. For $J_1$ it is locally planar including at the extra point. One can use the smooth Hilbert scheme on the plane and one free normal function on the finite algebra. The local equations of that assertion in the only noncurvilinear case appear below. Also $J_1$ is smooth of dimension $n+2$. It is the open part of the one-point extension of the universal divisor on $L$. The latter space is the blowup of $X\times\operatorname{Sym}^{n-1} L$ along the smooth universal divisor, by its regular sequence of three generators. Off $J_2$ the divisor is recovered in families by intersecting with $L$ on the constant-length locus.

### One missed value

The last incidence equation after solving the independent evaluations vanishes along $J_1$ for every remaining support parameter. Its normal linear coefficients vary over the whole conormal of dimension $2n-2$. For the extra point off $L$ this is ordinary evaluation of the two conormal entries on $G$, corrected at the extra point using a square in the ideal of $L$. Here $H^0(\mathcal O_L(r+1))$ has dimension $n-1$. The last functional gives the perfect pairing taking the coefficient of degree $n-2$ modulo the divisor polynomial.

We give the verification at an extra point over $G$. Choose $t$ on $L$ with $p$ at zero, $a$ the multiplicity in $G$ and $x,y$ normal coordinates. After choosing the nonzero normal direction, the local ideal of $Z$ is
$$
 (y,x^2,tx,t^a-bx)
$$
for a scalar $b$. Write $C,A,B$ for the images of the last three generators under a tangent homomorphism to $\mathcal O_Z$. The two plane syzygies give
$$
 tC=xA,\qquad b C-t^{a-1}A+xB=0.
$$
Modulo $x$, the data are $C=c t^{a-1}$, $A(0)=bc$, with $c$ and the remaining coefficients of $A$ free. Indeed the last relation fixes just the constant of $B$ once those conditions hold, including for $a=1$. The image of $y$ is arbitrary. These are all syzygies needed by the two-column presentation of the plane ideal. The two plane equations leave $2(a+1)$ tangent dimensions and the free $y$ image supplies $a+1$. The schemes are limits of a divisor and a separate point by the blowup description, so this also proves smoothness.

A support in $I_Z(r)$ has linear entries $\alpha x+\beta y$ along $L$ with $\alpha(p)=0$. The conormal supplies all values of $\beta$ on $G$ and all $n-2$ values of $\alpha$ subject to that one condition. At $p$ the latter pair with $A$ through $\alpha/t$. The still free value $c$ is tested independently by the coefficient of $x^2$. Multiplication by a unit in the local residue pairing has no effect on independence. This proves the claimed rank and shows the singular supports form a projective bundle over $J_1$. Off $L$ these are precisely $P\in I_L^2(r)$ also containing the extra point. At a collision the quadratic coefficient in the specified normal direction has to vanish instead.

Thus the incidence has a nondegenerate pairing of $2n-2$ pairs transverse to the singular locus. Apply the [one-missed-value argument](CALCULATION.md#the-jump-and-its-sign). For completeness the singular base has dimension $(n+2)+(h-2)=n+h$. The extra family of ordinary CM pairs with one mark off the line has dimension $M+1=n+h+1$. It limits to every singular support over the open locus off the line by taking the ordinary pair quotient with unit scaled to zero, its other entry cutting out $G$, and retaining the extra mark. This is the first-pair smoothing with a disjoint point. The family has no surface ideal presentation for nonzero scale, since its hull differs from the unit. It forces the residual potential after splitting the pairs to be zero by dimension, also over the collisions by irreducibility. More explicitly the potential is a reverse variable times the pairing plus a residual function of that variable and the singular base. Off zero reverse variable the critical equations set all paired variables to zero, leaving exactly $n+h+1$ variables. A critical family of that dimension makes the residual function constant. The circle on the pairs now gives Milnor Euler number zero, so the local sign is $\epsilon$.

## Two missed values

This is the case $Z\subset L$. Every support through $Z$ contains $L$. If its conormal is nonzero then the two residual equations have independent differentials. Indeed a linear dependence would multiply the conormal by a nonzero linear form to vanish on $Z$. The product has degree at most $n-1$ and must be zero. Thus the remaining singular locus consists of a divisor $Z$ and a support in $\mathbb P H^0(I_L^2(r))$.

Use the cyclic chart of $\mathcal O_X(-r)[1]$ and $I_Z$ at the nonzero support arrow. The reverse directions are dual to $H^1(I_Z(r))$, of dimension two. The diagonal chart of $I_Z$ is smooth and that of the other object is a point. The cross vanishings follow from $H^{\ge2}(I_Z(r))=0$. After the independent evaluations, the potential $f$ vanishes for zero reverse vector, and its linear terms in the vector give the two remaining equations. The ambient dimension is $m-1+2n+4$ including the two reverse entries.

Blow up the zero reverse vector, writing it as $\rho$ times a projective direction. We compute the Milnor Euler number after pullback. This is sufficient since the centre is in the zero fibre, the map is an isomorphism off it and nearby cycles commute with proper direct image. See [Sabbah, lecture 3, p. 19](https://ananddeopurkar.org/seminars/mhm/sabbah_notredame1305.pdf#page=25). The pulled-back potential has the form $\rho g$.

### Normal form in a fixed direction

Choose an affine coordinate $t$ with all relevant points finite and write $D$ for the monic polynomial of $Z$. The two functionals are
$$
 \ell_s(a)=[t^{n-1}](s(t)a(t)\bmod D),\qquad \deg s\le1 .
$$
Use $s=t-p$ for the chosen direction, changing the affine chart as needed. In a neighbourhood of a given divisor and support one can take these bases along the singular locus and extend them to holomorphic coordinates. In particular at $\rho=0$, $g$ is the corresponding combination of evaluation equations.

The mixed normal pairing between the displacement of the divisor off $L$ and the conormal coefficients of the support has $2(n-1)$ independent pairs. For each of the two normal coordinates the displacement is in $\mathbb C[t]/D$ and the conormal ranges through degrees at most $n-2$. Multiplication by $s$ is injective on the latter space modulo $D$. The one-dimensional kernel on the displacement side has generator
$$
 u_p(t)=\frac{D(t)-D(p)}{t-p}.
$$
Apply the Morse lemma with parameters to $g$ in the paired variables. The possible normal-normal quadratic terms do not change the invertibility of this block since the conormal-conormal block is zero. Denote the two remaining displacements by $\delta=(\delta_1,\delta_2)$. On $\rho=0$ the residual quadratic form in $\delta$ is
$$
 -D(p)\,P_2(p)(\delta,\delta).
$$
Indeed $P_2$ consists of the quadratic normal coefficients of the support, of degree $r+2=n-1$. For any $A$ of degree at most $n-1$ one has
$$
 \ell_s(Au_p^2)=-D(p)[t^{n-1}](A u_p\bmod D)=-D(p) A(p).
$$
In the last identity subtract $A(p)$ and use that the divided difference has degree at most $n-2$. Normal coordinates can be taken from local trivializations of $\mathcal O_L(-1)^2$. Terms of degree two coming from solving the independent support evaluations lie in the space already killed by $\ell_s$. The conormal adjustment in splitting the mixed pairing contributes nothing on its displacement kernel. The routine `neutral_normal_checks` in [verify.py](verify.py) tests both residue identities on every monomial at 308 divisors and directions, using all root multiplicities at lengths 7 through 13.

### Removing the residual constant and linear terms

For each $Z$ and $P$ use the inverse-image family of the [repeated graph](#the-repeated-graph), with $\lambda$ cutting $Z$ and both entries of $s$ free. Its two tangents map isomorphically to the reverse space. Here is a check independent of the choice of bases in that space.

At $s=0$ the sheaf $F$ is $I_{Z/P}$. The first variation of its map into $D_L$, projected to $D_L/\mathcal O_P$, is the restriction
$$
 F\longrightarrow\mathcal O_L(-n)
 \xrightarrow{-\dot s}\mathcal O_L(1-n).
$$
The first arrow is onto by construction. A deformation in the incidence would admit a lift to the surface unit. The determinant is fixed, so the difference of this lift and the given map, divided by the first-order parameter, would be in $\operatorname{Hom}(F,D_L)$. All such maps extend from $F$ to $\mathcal O_P$ by depth and land in the unit, since $H^0(\mathcal O_L(1-n))=0$. This is impossible for $\dot s\ne0$. The ordinary incidence is precisely the zero reverse chart, so the two tangents give the asserted isomorphism.

Consequently after the first blowup the strict transform of this family projects locally isomorphically to the parameters $Z,P,p,\rho$ at $\rho=0$. For $\rho\ne0$ it is critical and has potential zero. Its paired coordinates vanish after splitting, and the residual part of $g$ and its first derivatives in $\delta$ vanish along the graph. The identities extend to $\rho=0$. Translate $\delta$ by this graph, which is zero at $\rho=0$. Thus the potential is
$$
 \rho\left(\sum_{a=1}^{2n-2} x_a y_a+g_1(\delta,Z,P,p,\rho)\right),
 \qquad g_1\in(\delta_1,\delta_2)^2.
$$
The circle scaling the two sides of each pair oppositely preserves the fibre. Its Euler number equals that of the fixed locus, with potential $\rho g_1$. This uses the Euler characteristic of an invariant small Milnor representative. In particular it applies without assuming that the remaining singularities are isolated.

### The second blowup

Blow up $\delta=0$, writing $\delta=\sigma v$ with $[v]\in\mathbb P^1$. The pulled-back residual potential is $\rho\sigma^2 G$ and
$$
 G\big|_{\rho=\sigma=0}=-D(p)P_2(p)(v,v).
$$
Again the centre is in the zero fibre. If both factors are nonzero this is a unit times the two exceptional factors. When just one vanishes, $G$ is a coordinate independent of $\rho,\sigma$. The divisor value has a free constant coefficient and the quadratic coefficient is free at its zero by generation of the square ideal.

Suppose both factors vanish. They are two independent coordinates. The Morse lemma with parameters splits $G$ as a product of two coordinates plus a residual function of all other parameters, including $\rho,\sigma$. We check that the latter function vanishes. After the first splitting there are
$$
 n+(h-1)+1+1+2=n+h+3
$$
ambient variables. The second blowup preserves this dimension. The two-coordinate splitting leaves $n+h+1=M+1$ parameters. This is exactly the dimension of the marked ordinary CM pair family off $L$.

To check that this family approaches the required exceptional directions, first take a simple root $p$ of $D$ and put $G_0=Z-p$. Move the last point normally away from $L$ in direction $v$ and denote it by $q$. Vary $P$ in $I_L^2(r)$ so that $P(q)=0$. This is possible through the specified limiting support, since after division by the square of the motion parameter the equation has initial value $P_2(p)(v,v)=0$ and a free support derivative. For nonzero motion the configuration $G_0+q$ is a singular one-missed-value incidence. Its smoothing by an ordinary CM pair with a mark off $L$ was constructed above.

There is only one possible limiting projective reverse direction at a point of that one-missed-value incidence. In the two-equation chart the common kernel of the transposed differential is a line, since exactly one evaluation is missed and the last incidence equation is singular. Equivalently the missed functional is supported on $G_0$. As $q$ returns to $p$, its limit is $\ell_{t-p}$, the residue functional on $Z$ killing the last point. The first displacement of the moving point, zero on $G_0$, is proportional to $u_p v$ since $p$ is simple. Projection to the two unsplit normal coordinates therefore gives direction $[v]$. One may first take the smoothing limit for each $q$ and then let $q$ return. For $q$ close to $p$ but off $L$ the unsplit displacement is nonzero, so the second blowup does not change this first limit. This proves that the exceptional point is in the closure of the critical family with both $\rho,\sigma$ nonzero. It also covers nonsimple roots by density. Indeed $D(p)=0$ is smooth with the other roots free, and $P_2(p)(v,v)=0$ is a projective hyperplane condition independent of them. The proper transforms preserve the dimension of the family off the centres.

On the locus with $\rho,\sigma\ne0$ the critical family has $G=0$ and $dG=0$. The paired variables of the first splitting and the two split coordinates of the second vanish. Its dimension $M+1$ equals the remaining ambient dimension. Hence the residual function of the second splitting vanishes identically as a germ. In particular the local potential here has form $\rho\sigma^2 U V$.

In every case a nonzero Milnor fibre of the final monomial has Euler number zero, since at least two coordinate factors vanish at the point. Applying proper direct image for the second blowup, then the circle reduction and the first blowup, gives zero Milnor Euler number in the original chart. Its parity gives $\epsilon$. This completes the local weight calculation at both sizes of jump.

## Combining the contributions

In units of $\epsilon$ the excess over the independent point count per graph is
$$
 \chi(J_1)+2\chi(J_2)=n(e+4)-2.
$$
The repeated-graph integral was $(e+4)(h-1)+2$, with no further contribution from the extra CM pairs. Adding and using $h+n=M$ gives $(e+4)(M-1)$, just as for each ordered pair of different graphs. There are $N^2$ ordered pairs including the diagonal. This proves the formula at the top of the note under the stated geometric assumptions. The [joint incidence calculation](PAIR_PROJECTION.md) treats longer neutral prefixes and recovers this formula on the overlap.
