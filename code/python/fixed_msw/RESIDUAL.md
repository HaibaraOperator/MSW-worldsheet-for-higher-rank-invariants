# A marked pencil and a residual curve on X6 and X8

[Repository guide](../../../README.md) · [Coverage](COVERAGE.md) · [General assumptions](CALCULATION.md) · [Calculation](pairs.py) · [Checks](verify.py)

This note concerns the next term after the [first pair of positive degrees](CALCULATION.md#first-pair-of-nonzero-curve-degrees-flag-y). It gives the local explanations for eleven entries of type `Y`. The calculation is for independent mathematical review. It uses no numerical curve-invariant inputs and keeps the reduced Hilbert polynomial fixed.

| Threefold | $k$ | $d=k-1$ | Ranks | Loss $i=r-1$ |
|---|---:|---:|---:|---:|
| X6 | 3 | 2 | 5–10 | 4–9 |
| X8 | 2 | 1 | 6–10 | 5–9 |

Set $n=i=r-1$, $V=m_r-rd+P(d)$ and $M=V-2n$. Let $N$ be the number of degree-one graphs and $e=e(X)$. Write $p_j$ for the Euler number of the length-$j$ point scheme of $X$. With the [ordinary small-curve factors](CALCULATION.md#small-curve-ideals-flag-i) $B_a$ the answer is
$$
 \boxed{\displaystyle
 \overline\Omega=(-1)^{V-1}
 \left((V-n)\sum_{a=0}^n B_a p_{n-a}
       +N(M-1)(9e+12)\right).}
$$
The [verifier](verify.py) uses the independent products for $B_a$, the characteristic $M-1=\chi-r$ and $12-3h_{1,0}[1]$ for the last factor.

For the lowest two ranks on each cover use the [low-rank reduction](CALCULATION.md#low-rank-reduction-for-the-first-pair) and [its extension](CALCULATION.md#further-reductions-at-ranks-four-to-six). Throughout the table the two resulting cases are the full signatures of degrees $(0,k-1)$ and $(1,k)$ with minimum losses $0,n-1$. The numerical inequalities, including those for proper subsupports, are in `marked_correction` and `residual_marked`. The second signature has one unit of slack. The degree-$k$ curve cannot lose one unit of genus. The off-hyperplane gap is larger and on a hyperplane the neutral primitive Cohen–Macaulay (CM) hull through loss one is the unit up to twist, as in the [marked square](CALCULATION.md#marked-square-flag-s2). Thus the second curve is a pencil $U$ cut by two ordinary linear forms. The remaining possibilities are a mark on the ordinary CM pair or a defect of length one in the sum with the unit.

## Orientation of the marked pairs

We give details about duality also applicable to the marked lines, conics and quartics of type `Y` in the [main calculation](CALCULATION.md#one-more-mark-on-a-pair-of-curve-ideals-flag-y). Work in the negative representative for the ordinary ideal calculation. A pair with positive representative has CM hull presented as the kernel of $D_U\to\mathcal O_L$, with $D_U$ the surface dual of $I_{U/P}$, $P$ the determinant surface and $L$ the first line. Its dual has the roles of the curve ideals interchanged. The two square presentation matrices are transposes up to bases. Hence the projective spaces of point quotients at a given point have equal Euler number. For the weighted calculation one needs in addition the local signs.

Off the contacts both orientations have regular one-point equations. At a contact, either the marked incidence is regular or the mark is the canonical value on the adjoined generator. For the latter use the square equations from the [moving quartic](CALCULATION.md#the-quartic-family-with-a-mark). In the notation $I_L=(y,z)$, $I_U=(x,z-\beta)$ in the total space, the remaining equation after two eliminations is $vY+u(\beta+a u)=0$ up to changes of frames. Interchanging the ideals gives the same test using the other two normal equations. In the persistent case $x,y,z$ are independent on the total space, so the use of the other transverse coordinate also works at a singular quartic. In the codimension-two case one can use independent restrictions of the two ideals on the total space, giving the two-pair equation. This includes the pencil with a shared component, since the two linear forms at a fixed point move independently with the pencil.

The extra CM family is carried to its dual by surface duality. Duality is involutive on these CM sheaves and compatible with flat Artin deformations by relative duality of the local square resolutions. It preserves the critical weight since the moduli germs are isomorphic. More explicitly, on the positive side the extra sheaf extends $\omega_U(-r)I_{p/U}$ by $I_{L/P}$. Dualizing gives the kernel of
$$
 D_L\longrightarrow J_p,\qquad J_p=\mathcal Hom_U(I_{p/U},\mathcal O_U).
$$
The unit maps to the inclusion $\mathcal O_U\to J_p$. At the ordinary tensor limit the image drops to $\mathcal O_U$ and the flat limit of kernels is the canonical mark on the dual CM pair. Indeed the missing length-one quotient is $J_p/\mathcal O_U$ and the lifted ideal $I_U$ maps to zero. This also follows by dualizing the extension triangle over the parameter disc, where the point class in the image is multiplied by the transverse parameter.

Here is a transversality check for the dual canonical mark when the contact persists. The extra family at fixed curves has a lift of the arrow from $I_U$. If tangent to the marked incidence, its map to the ordinary hull would force the curve $U$ to have zero tangent. In fact applying $\operatorname{Hom}(I_U,-)$ to the ordinary two-ideal triangle gives an injection of $\operatorname{Ext}^1(I_U,I_U)$ into $\operatorname{Ext}^1(I_U,F_0^\vee)$ and a unique ordinary arrow up to scalar, by the tensor vanishing. Thus the quotient must be canonical also to first order. With the curves fixed the ordinary support varies in the product ideal, while the extra tangent has nonzero socle class modulo that ideal, even at a multiple contact. This is the same critical graph test as on the positive side. In the codimension-two case the two-pair equation is nondegenerate in all four transverse variables, and the approaching extra family has one more parameter than the singular base. The one-reverse argument then gives the regular sign. This proves equality of the marked weights in the two orientations in these cases. No general assertion about arbitrary finite modifications under duality is needed.

## Pencils, marks and the extra CM family

The base of pencils is $\operatorname{Gr}(2,4)$ of dimension four and Euler number six. Its universal curve is a $\mathbb P^2$ bundle over $X$, since the ordinary line in projective three-space can be any line through the projected point. The contact locus for fixed $L$ is the restriction over $L$, of dimension three and Euler number six. It has codimension two in the universal curve. A pencil containing $L$ occurs at just one point of the Grassmannian and is $U_0=L\cup E$, where $E$ is the elliptic residual on X6 or the conjugate graph on X8. The two components have four transverse contacts $\Sigma$. Write $u=e(E)$, equal to zero or two respectively.

The ordinary tensor space has dimension $M$ by [the two-ideal calculation](CALCULATION.md#the-family-with-two-curve-ideals). As there, a specific lift to the tensor product matters when a component is shared. At a contact the four coefficients before taking determinants are independent. Indeed the generators of the two ideals have degrees through $w$ and one and the high coefficients of their products can be varied freely. A mark with nonzero direction on the two generators of $I_L$ contributes $2(M-2)$ and the canonical mark contributes $M$. Its two-pair equation has common sign $\epsilon=(-1)^{M-1}=(-1)^{V-1}$ by the argument below.

The extra CM sheaf is the kernel of $D_U\to\mathcal O_L(p)$ with prescribed unit. This follows by depth as at the [elliptic contacts](CALCULATION.md#the-extra-cm-sheaves-and-the-limit). Here is a justification of the parameters and sign including $U_0$. On the smooth universal curve take $T_p=[\mathcal O_X\to J_p]$ and $B_p=R\mathcal Hom_X(T_p,\mathcal O_X)(-r)$. The triangle $I_U\to T_p\to k_p[-1]$ and its cyclic chart recover exactly the universal curve. The nonzero arrow from the shifted point has dimension one before scaling, and its two obstruction equations are the two pencil forms at the moving point, with independent differentials. The two reverse coordinates therefore eliminate with those equations. This is the same proof as for [the moving quartic](CALCULATION.md#the-extra-direction-for-the-quartic). The pencil Hilbert germ is smooth with the four base parameters by restriction of the two linear entries.

Taking the derived tensor with $I_L(r)$ over $X$ and then sections gives the forward complex for $B_p\to I_L$. Locally on this base it is
$$
 W\oplus[\mathcal O\xrightarrow{(z(p),-y(p))}\mathcal O^2],
$$
where $W$ is the ordinary tensor bundle, $I_L=(y,z)$ and the two terms are in degrees zero and one. Indeed the complex from $I_U$ is $W$ in degree zero with no higher terms. The complex from $k_p[-1]$ is obtained by the two-generator sequence, and the triangle splits locally since the connecting map to $W[1]$ vanishes for this complex of free modules. Thus over a contact there are $M+1$ forward coordinates with one extra scalar $t$ and two reverse entries. These arrows are recovered from their cones by the unique lift of $I_L$ up to scalar, with the cross vanishings of the same complex.

The component of the arrow in the extra scalar is the quotient value modulo the unit. This can be seen by the local dual extension, or by writing $P=hA-fB$ with $U=(h,f)$. On a contact with no common component the difference from the product ideal is the socle of the intersection, as for the moving quartic. When $U=U_0$, the restrictions of $h,f$ to $L$ vanish identically, so both $A,B$ must vanish on $L$ in order to define the quotient. A lift to the tensor space gives a unit quotient. Its variations are the maps of $\omega_U(-r)$ to $\mathcal O_L(p)$, of dimension $h^0(\mathcal O_L(r-2+p))=n+1$ since $\omega_U=\mathcal O_U(2)$. They include the ordinary kernel of dimension $n$ and a free value at $p$ also when $p\in\Sigma$. This identifies all the maps in this case as well. The extra quotient is onto exactly at $t\ne0$, and $t=0$ gives the canonical mark by the flat image argument.

At $t=1$ the two reverse entries pair with the two transverse positions of $p$ by the displayed complex. Thus the CM locus is smooth of dimension $(M+1)+5-1+2-4=M+3$. The family above each contact before deleting zero determinants is affine of dimension $M$. At $t=0$ this gives the one-higher-dimensional smoothing of the marked singular set of dimension $M+2$. It suffices to check this on the dense locus with no common component, as the singular family is an open subset of a projective bundle over the irreducible contact locus. Hence the canonical sign is also $\epsilon$.

In units of $\epsilon$ the gross integral per $L$ is
$$
 (6e-12-3e+6)(M-1)+(12+3e-12)(2M-2)
       +6\big(M+2(M-2)+1\big)
 =(9e+12)(M-1).
$$
The first term counts the complement of the two curves, the second the single-curve marks, and the third the contacts and the extra family.

### Removing the zero determinants

The deleted tensors occur only at $U_0$. There are $n$ kernel coordinates, the sections of $\mathcal O_L(r-2)$. The following Euler numbers include the corresponding point quotients.

| Position | Euler number of positions | Integral per position |
|---|---:|---:|
| Off $U_0$ | $e-u+2$ | $n$ |
| $E\setminus\Sigma$ | $u-4$ | $2n$ |
| $L\setminus\Sigma$ | $2-4$ | $3n-2$ |
| $\Sigma$ | $4$ | $3n-1$ |
| Extra CM chart with zero determinant | $2$ | $1$ |

Off $L$ the tensor is locally zero, giving one generator off $U_0$ and two on the remaining branch. On $L$ use the two generator values and the adjoined one. A zero-determinant tensor is locally the Koszul relation of $h,f$ with coefficient the kernel section. The canonical value is always allowed. For the other values use a projective direction on the generators and one free affine coordinate. Away from the contacts the two conormal restrictions on $L$ are independent and the kernel section has to vanish at the point. This gives $n+2(n-1)$. At a contact the restrictions have rank one. Exactly one direction is free of that requirement and the count rises by one. In the extra CM chart the kernel at $t=1$ is affine of dimension $n$, hence the last row. These are formal Euler subtractions in the common sign, assigning no invariant to a zero-determinant complex. Their total is
$$
 n(e+u)+2 .
$$

## Ordinary ideals and the two evaluation jumps

Use the [surface-ideal presentation](CALCULATION.md#the-surface-ideal-presentation). For X6 first dispose of a CM degree-two curve of characteristic $c>0$ with $n-c$ points. A graph conic is generated through degree two. For two disjoint graphs the projected lines are skew, so their two sheet quadratics extend simultaneously to one quadric. The ordinary union is generated by quadratic products and the lifted union by those products and the single sheet equation. The degree $r-2$ point bound suffices except for a conic in rank five. There the [triple fibre test](CALCULATION.md#the-sextic-conic-at-length-three) uses the monic sextic equation.

On a ribbon with $c\ge3$ first use the square of the line ideal. Write the line ideal as $(h,f,q)$ with the first two generators linear and $q$ of weight two. The products with at least one linear entry have coefficients of degree at least $r-3$ and give their full submodule by the point bound. Modulo them the remaining generator $q^2$ is a quotient of the elliptic residual in twist $-4$, by multiplying the hypersurface relation by $q$. Its sections evaluate since $n-c<2(r-4)$. Here ambient restriction to the residual is onto. Higher vanishing for the graph square follows from the conormal sequence. The remaining line quotient of the ribbon ideal modulo the square is $\mathcal O_L(4-c)$ as in the [ribbon calculation](CALCULATION.md#ordinary-degree-two-at-the-longer-length), and $r+4-c\ge n-c-1$ suffices. Thus only the maximal curve can cause a jump.

For both X6 and X8 the maximal curve is $E$ as above. Write $I_E=(h,f,g)$ where $h,f$ cut the pencil $U_0$ and $g$ has weight four. Modulo the linear entries the curve ideal is $\mathcal O_L(-4)$. On a length-$n$ quotient $T$ of $I_E$ the two linear entries generate a submodule whose full image comes from degree $r$, since the point bound is at most $r-1$. The remaining quotient is on $L$, with polynomials of degree $r-4=n-3$. Hence there are two deficient cases.

* $J_1$ has a length-$(n-1)$ divisor $G$ on $L$ and a one-dimensional submodule generated by the linear entries. There is one missed value. For each $G$ the remaining quotient is a point quotient of $K=\ker(I_E\to\mathcal O_G(-4))$, excluding the direction extending the divisor in the line.
* $J_2$ is the full length-$n$ divisor on $L$. There are two missed values and $\chi(J_2)=n+1$.

For $J_1$, off the line the quotient contributes one per point with an extra value along $E\setminus\Sigma$. At a point of $\Sigma$ outside $G$ there is one remaining value after exclusion. At a point of $G$ there are three generators of $K$ even on $\Sigma$ and the remaining projective directions have Euler number two. This yields
$$
 \chi(J_1)=n(e-2+u-4)+4+4(n-1),\qquad
 \chi(J_1)+2\chi(J_2)=n(e+u)+2.
$$

We next justify using these ordinary Euler numbers in the common sign. The base point chart near the curve is the Quot chart of $I_E$, by the smooth rigid curve extension in the [local weights](CALCULATION.md#local-weights-at-the-isolated-curves). We use the cyclic potential for $\mathcal O_X(-r)[1]$ and the ambient ideal of the curve with points at the nonzero support arrow. Its reverse vector is dual to the missed evaluations. The required negative and degree-zero vanishings follow from depth, negativity and $H^{\ge2}(I_W(r))=0$, with $W$ the curve with points. The latter follows from the restriction to $E$ and the finite modification. In particular at zero reverse vector the potential is that of the ideal, and the linear reverse terms give the residual incidence equations on its critical scheme. These descriptions use the [same two-object chart as for neutral marks](NEUTRAL.md#two-missed-values).

### Geometry of the one-value locus

The corank-one evaluation locus near $J_1$ has the asserted nested description **as a scheme**. A functional $\ell$ killing the evaluation is unique up to scale and lifts on this corank locus. Choose an ordinary affine coordinate $t$ on the line. The $n-1$ functionals $\ell,t\ell,\ldots,t^{n-2}\ell$ are independent by the perfect top-coefficient pairing on $G$. Their common kernel is a line over a local Artin base. It contains the images of both linear entries, one of which generates that line by Nakayama's lemma. It is stable under $t$ since the next power applied to either entry still evaluates to zero. For any other coordinate $b$, its product with that generator is killed by $\ell$ by the degree bound. It is also killed by every $t^j\ell$ since $t$ acts by a scalar on the generator. Hence the line is a submodule. The quotient recovers the divisor on $L$ and the remaining point quotient of $K$. Conversely the top-coefficient functional of this divisor kills evaluation. This proves the equivalence in families.

Off the four contacts the one-value locus is smooth of dimension $n+2$. Away from $G$ use the one-point quotient of a unit or of a smooth curve ideal. Near $G$ off $E$ use the blowup of the universal divisor as in the [neutral proof](NEUTRAL.md#where-point-evaluation-jumps). At a contact choose coordinates with $E=(x,z)$, $L=(y,z)$ and $U_0=(xy,z)$. Locally $K=(z,xy,xD)$, with $D$ the moving divisor polynomial in $x$. For a quotient with values $[A:B:C]$ the equations are
$$
 xy A=zB,\qquad xD A=zC,\qquad D B=y C.
$$
They follow from the three monomial relations, or the relations for a regular sequence $z,y,D$ in the total family with $x$ a nonzero divisor modulo $z$. In the chart $A=1$ these are the two-row minors of
$$
 \begin{pmatrix}z&y&D\\ x&B&C\end{pmatrix}.
$$
The charts with $B$ or $C$ nonzero are smooth by the same equations. The only singularity is at the zero matrix, with $x=y=z=D=B=C=0$. This is the split quotient treated below.

The ambient point chart is smooth away from this split case in $J_1$. For a point at the contact and in $G$, if either $B$ or $C$ is nonzero then the generator $x$ of $I_E$ already generates the finite module locally. In the cyclic chart the image of $z$ is given by a coordinate $v$ times that generator and the relation gives $z=xv$. Thus the quotient is the Hilbert chart of points in the smooth three-space with coordinates $x,y,v$. The scheme is a divisor with one extra point on a smooth line in this chart, and is locally planar. Off $\Sigma$ use the corresponding ordinary divisor calculation or a separate point on $E$. Hence the ambient dimension is $3n$. At every smooth point of $J_1$ the normal derivative of the last evaluation, as the remaining supports vary, has full rank $2n-2$. In fact after eliminating the independent evaluations, the coefficients in the support parameters generate the ideal of the corank locus just described, so their differentials span its conormal.

### Smoothing a general singular flag with one missed value

The singular supports over this smooth locus form a projective bundle of total dimension
$$
 (n+2)+(V-n)-(2n-2)=M+4.
$$
Take a general divisor $G$ away from the contacts and the extra point off the pencil. This is dense. Indeed the contact charts above lie in the same closure by their irreducible minor equations and the open locus off both curves. A support here is $P=hA+fB$ with
$$
 A|_L=G a,\qquad B|_L=G b
$$
for linear forms $a,b$ on $L$, using the same letter for the divisor polynomial. The support contains the whole pencil since its remaining values on $L$ have degree $n-3$. The two vanishing conditions on $G$ follow by the perfect residue pairing, as in the [first jump](CALCULATION.md#the-jump-and-its-sign). Take $a,b$ independent. Move the pencil by
$$
 h_\tau=h+\tau b,\qquad f_\tau=f-\tau a ,
$$
lifting the forms to the ambient space. The surface
$$
 P_\tau=h_\tau(A-Ga)+f_\tau(B-Gb)+G(ah+bf)
$$
is in the product of the moved pencil ideal and the ideal of $L$, because $ah+bf=ah_\tau+bf_\tau$ and $h_\tau f-f_\tau h=\tau(ah+bf)$. At nonzero parameter the curves are disjoint. The same scaled quotient to the moved pencil as in the first jump limits to the ordinary ideal with divisor $G$. Retain the extra mark, lifting it by a motion on the surface at a general smooth point. Equivalently one can adjust the high coefficients to keep the extra point fixed.

The family of CM pairs with this extra mark has dimension $M+5$, one above the singular base. Thus after eliminating the $2n-2$ transverse pairs inside the factor of the reverse variable, the residual critical value vanishes, by the dimension argument of the [one-missed-value calculation](NEUTRAL.md#one-missed-value). The local sign is $\epsilon$.

### The split quotient at a contact

Suppose $G$ has multiplicity $a$ at this contact. Its local quotient of $I_E$ has the form $\mathbb C[x]/x^a\oplus\mathbb C$, with generators $u,v$ the images of $x,z$ and $y,z$ acting as zero. We give its germ to account for the difference between this case and a planar point scheme.

Write $X,Y,Z$ for the three commuting multiplication matrices, with $Zu=Xv$. Near this quotient use basis $u,Xu,\dots,X^{a-1}u,v$. A companion change gives
$$
 T=X-\omega,\qquad D(T)u=Cv',\qquad Tv'=B u,\qquad D(t)=d+tU(t)
$$
with $D$ monic of degree $a$. Indeed write $Xv=b_0(X)u+\omega v$, subtract the divided difference of $b_0$ at $\omega$ times $u$ from $v$, and incorporate that change into the monic relation of $u$. This leaves $a-1$ free divided-difference coefficients. Subtract polynomial multiples of the identity in $T$ from $Y,Z$ to obtain $Y',Z'$ with
$$
 Y'u=b v',\qquad Z'u=\omega v'.
$$
The free polynomial for $Y$ has $a$ entries, and that for $Z$ is prescribed by $Zu=Xv$. Commutation with $T$ on the last column forces
$$
 Y'v'=k U(T)u+l v',\qquad Z'v'=j U(T)u+m v'.
$$
In fact the polynomial entry of $Y'v'$ multiplied by $t$ must be constant modulo $D$, so it is a scalar times $U$ by coefficient comparison, with no division by $d$. The same holds for $Z'$.

The remaining equations are all two-row minors of
$$
 \mathcal M=\begin{pmatrix}
 C & B & d\\ b & k & l\\ \omega & j & m
 \end{pmatrix}.
$$
Commutation with $T$ gives the minors involving the first row and commutation of $Y',Z'$ gives the other three. Conversely these equations supply the whole commuting triple by the displayed basis. The free variables are the $a-1$ middle coefficients of $D$, the $a-1$ divided differences and the $a$ entries of the polynomial subtracted from $Y$. Thus there are four extra ambient dimensions compared with the smooth chart. The function `split_contact_checks` in [verify.py](verify.py) substitutes the universal rank-one parametrization of $\mathcal M$ into the normalized matrices and verifies 852 commutator entries as polynomial identities, including all $1\le a\le8$ in the data.

In this description $J_1$ requires the middle column $v_0=(B,k,j)$ to vanish and the two free polynomial lists for the divided differences and $Y$ to vanish. Indeed the submodule generated by $z$ must be the one-dimensional space of the original $v$, and the image of $xy$ must belong to it. Its stability gives exactly these conditions. Include the two transverse coordinates per point of $G$ at the other locations. This gives $2n-3$ ordinary normal variables, denoted by $w$, in addition to $v_0$. Write $\alpha,\beta$ for the other two columns of $\mathcal M$.

### Weight at the split quotient

The diagonal potential is equivalent, after smooth parameters and nondegenerate pairs are removed, to $\det\mathcal M$. Here are details justifying use of this form. In minimal coordinates the critical ideal is the minor ideal above. An identification of the completed quotient rings lifts to a formal change of the ambient coordinates by lifting a tangent basis. The cubic is a nonzero multiple of the determinant. More generally a homogeneous polynomial in the matrix entries whose first derivatives vanish on rank-one matrices is in the sum of the determinant ideal and the square of the minor ideal, after removing constants. One elementary verification uses the decomposition of polynomials in a matrix under row and column basis changes. The highest vectors are products of the upper-left minors of orders one, two and three. This description follows by triangular elimination on the open set of nonzero leading minors. A highest vector there is a weight monomial in the successive diagonal pivots, and regularity forces the exponents on the leading minors to be nonnegative. By complete reducibility it suffices to test these products. A pure power of the first entry and its product with a single order-two minor fail the derivative test. All other nonconstant possibilities have an order-three factor or two order-two factors. Apply this degree by degree with the smooth parameters treated as coefficients. The coefficient of the cubic determinant must be a unit since the critical ideal has all the quadratic generators. Absorb that unit by scaling one column. The higher multiples of products of minors can be successively removed by changing entries by multiples of minors since the derivatives of the determinant are exactly the signed minors. The changes starting in degree two converge formally and preserve the rank-one scheme and the vanishing of the middle column on it.

Keep an affine support vector for the calculation and remove its free scale at the end. At first order in the single reverse variable $s$ the remaining support equation is linear in the support parameters. Modulo the minor ideal its coefficients generate precisely $(w,v_0)$ by the scheme-theoretic corank calculation. There are $2n$ independent generators at the split point, so one can change support variables to independent coefficients $D_0,C_0$ of $w,v_0$. Multiples of the minors in this first-order term are removed by changes of the matrix entries of order $s$. This gives
$$
 f_0=v_0\cdot(\alpha\times\beta)
      +s(v_0\cdot C_0+w\cdot D_0)
$$
up to terms of order at least two in $s$. If a component of $D_0$ is a unit the smooth transverse elimination applies immediately.

For completeness the order-by-order removal of the higher terms is the [split-module calculation](CALCULATION.md#two-marks-on-a-graph-pencil-flag-j) with $2n-3$ ordinary pairs. At order $s^l$, $l\ge2$, terms containing $v_0,w,D_0$ are removed by shifts in $C_0,D_0,w$ of order $l-1$. The remaining coefficient vanishes at
$$
 \alpha\times\beta=0,\qquad \alpha\cdot C_0=\beta\cdot C_0=0 .
$$
Indeed at a general rank-one point of these equations, take $\alpha\ne0$ as one basis vector. Eliminate the two transverse pairs in the determinant. The two transverse entries of $\alpha\times\beta+s C_0$ solve for the transverse components of $\beta$ and the remaining entry is a unit times $s\alpha\cdot C_0$. The one-missed-value smoothing already proved then forces the next residual critical coefficient to vanish. This holds densely and hence throughout the displayed locus. The ideal is reduced by the parametrization $\alpha=a_0 h,\ \beta=b_0 h$ and the single condition $h\cdot C_0=0$. In positive column degree a multiple of that last relation lifts by extracting a factor $a_0$ or $b_0$. Relations among the parametrized columns themselves are generated by the minors by interchanging factors. Thus at order $l$ one removes the multiples of the minors by shifts of $v_0$ of order $l$, and those of the scalar products by shifts parallel to $\alpha,\beta$ of order $l-1$, preserving the determinant. This completes the formal reduction. The comparison of weights may be made on isomorphic completed germs as in the [local ideal calculation](CALCULATION.md#local-weights-at-the-isolated-curves).

Give $\alpha,\beta,v_0,s,w,D_0$ weights $1,1,-2,2,-1,-1$ with $C_0$ fixed. The potential is invariant and zero on the fixed part. Consequently the Milnor fibre has Euler number zero. The four additional ambient dimensions are even, so the common sign $\epsilon$ applies throughout $J_1$.

## Two missed evaluations on the residual graph

Use the analytic chart of [the first jump](CALCULATION.md#the-jump-and-its-sign). The hypersurface equation along the graph is $hA_0+fB_0+gq=0$, with $q$ the equation of $L$ in the pencil. A quotient generated by the image of $g$ has coordinates given by a monic polynomial $D$ of degree $n$ in a line parameter $t$ and two length-$n$ entries $x,y$. The relations read
$$
 h=gx,\qquad f=gy,\qquad q+xA_0+yB_0=0.
$$
They solve for the transverse coordinates near the graph also at contacts. A nearby support $hA+fB+gC$ evaluates in this generator as $xA+yB+C$. The polynomials $C(t)$ of degree at most $r-4=n-3$ solve the independent evaluations. The values of $A,B$ in the finite algebra are free coordinates, using degree $r-1=n$ on the line. Thus after eliminating the independent rows the two residual equations are exactly the two top functionals on $xA+yB$ in these coordinates.

Use the reverse blowup from [the neutral calculation](NEUTRAL.md#two-missed-values). For a direction represented by $s=t-p$ write
$$
 \ell_s(b)=[t^{n-1}](s b\bmod D),\qquad
 u_p(t)=\frac{D(t)-D(p)}{t-p}.
$$
With $\rho$ the scale of the reverse vector, the potential becomes $\rho g_0$, with leading factor $\ell_s(xA+yB)$ at $\rho=0$. If the two residual differentials are already independent the usual smooth incidence applies. Otherwise the direction calculation below also permits rank one of the differentials.

Split each polynomial space of dimension $n$ into degrees at most $n-2$ and the span of $u_p$. The pairing of the low parts by $\ell_s$ has an invertible antidiagonal block. Their cross terms with $u_p$ vanish and $\ell_s(u_p^2)=-D(p)$. This gives $2(n-1)$ nondegenerate pairs in the factor. On splitting these by the Morse lemma with parameters the residual leading term, up to sign, is
$$
 T\,Q,\qquad T=D(p),\qquad Q=b_1c_1+b_2c_2
$$
where $b_1,b_2$ are the two displacement coefficients of $u_p$ and $c_1,c_2$ the two support coefficients. At $T=0$ it is an independent coordinate. The ambient dimension after the splitting, including $\rho$ and the projective direction, is
$$
 V-1+2n+4-4(n-1)=M+7.
$$
A support vector may be kept before removing projective scale, in which case every dimension in the following comparisons increases by one. The two components of the critical equations of $TQ$ are $T=Q=0$ and $b=c=0$. We check the higher terms on them separately.

### The component with a separated extra point

At a general point of $T=Q=0$ take $p$ a simple root away from $\Sigma$ and $b\ne0$. All displacement is supported at that point. The divisor of the remaining $n-1$ values stays on $L$, and the extra point moves off $L$. The two support entries vanish on the remaining divisor and satisfy the last point equation $Q=0$. This is precisely a general singular flag of $J_1$. Its missed functional is supported on that divisor and corresponds to $s=t-p$. The marked smoothing above has dimension $M+5$, the ambient dimension after splitting $T,Q$. For $\rho\ne0$ it is critical and has potential zero. It thus makes the residual potential after that splitting vanish identically near a general point of this component.

### The component with no residual displacement

At $b=c=0$ take $D(p)\ne0$, all roots simple and away from the contacts, and $p$ away from them. The support has $A|_L=aD$ and $B|_L=b_0D$ for constants $a,b_0$, generically not both zero. Write $s$ for a linear form vanishing at $p$ on $L$ and take
$$
 h_\tau=h+\tau b_0s,\qquad f_\tau=f-\tau a s,\qquad
 P_\tau=h_\tau(A-aD)+f_\tau(B-b_0D)+D(ah+b_0 f).
$$
Use lifts of all line forms. This surface contains $L$ and the pencil $U_\tau$ defined by the moved forms. The pencil now meets $L$ at the single point $p$ for nonzero $\tau$. The determinant represents the extra CM case there. In fact the last term is $D(a h_\tau+b_0 f_\tau)$, with nonzero socle class at $p$ by $D(p)\ne0$.

We detail the limit on the negative side. On $D_L$ take the map to $\mathcal O_{U_\tau}(p)$ with the unit mapping to $\tau$ times the point section. It is defined by the unit away from $L$. At $p$ the two curves meet simply and the quotient extends with an allowed simple pole, by the local contact calculation. The map extends over the disc parameter. At a generic point of $E$ its limit is zero. At a generic point of $L$, $h,f$ generate the line ideal and the adjoined generator has products by $h,f$ equal to the two support coefficients up to the usual Koszul signs. Substituting $h=-\tau b_0s$ and $f=\tau a s$ gives limiting image $\pm D/s$ in meromorphic notation. This computation uses the coefficients of $P_\tau$ in $h,f$ at that generic point. They tend to $A,B$ there. Regularity at the generic points rules out a pole in $\tau$ since a leading polar term would have point support on the CM central pencil. The target at $p$ is flat since $p$ is a smooth section of the moving curves there.

At zero the image of the adjoined term $\mathcal O_L(-r-2)$ is in $\mathcal O_L(-4+p)\subset\mathcal O_{U_0}(p)$, with the four fixed zeros on the other component accounted for in the inclusion. It vanishes on the specified divisor $D$, which exhausts the degree difference $n$. The image over the disc is flat by torsion freeness. Its limiting kernel inside the unit must vanish on $E$ and have its graph value divisible by $D$ after the four fixed zeros. These conditions follow by dividing the image of a lifting unit by $\tau$ and using the image just computed. They characterize the desired ordinary ideal, since its polynomial agrees with that of the flat limit. In particular there is no further mark at $p$.

The reverse directions so obtained fill the projective line, as needed for the blowup. In the first derivative, the projection to $D_L/\mathcal O_P$ is the quotient of the limiting ideal on $L$ onto $\mathcal O_L(-4-n)=\mathcal O_L(-r-3)$ followed by multiplication by the point section $s$ up to a nonzero scalar. This follows by the same division by $\tau$, or directly from the equation for the limiting image. A deformation inside the ordinary incidence would lift into the varying surface unit. The difference of its lift and the given lift, divided by the infinitesimal parameter, would map the central ideal to $D_L$. Every such map extends across the finite defect to $I_{E/P}$ by depth. Its projection to $\mathcal O_L(-r-2)$ vanishes since the torsion-free restriction of $I_{E/P}$ to $L$ is $\mathcal O_L(-4)$. This comparison also applies to linear combinations of the tangents by taking the sum of first-order extensions. Thus two independent point sections give independent reverse directions, and as $p$ varies we obtain the general direction at each general supporting flag.

The extra CM family has dimension $M+3$. For $T\ne0$ this is exactly the dimension left after splitting the four nondegenerate variables of $Q$. Its critical values force the residual function to vanish near a general point of the second component.

### Extending across both components

Here are details on the use of these two generic calculations. After splitting the paired variables consider a first remaining correction $\rho^l R$ to the factor $TQ$, $l\ge1$. At a general point of either critical component eliminate the two or four transverse coordinates of the leading factor. The coefficient of order $l$ of the restricted critical value is $R$ on that component, since the leading transverse derivatives are zero. The smoothings of the dimensions just calculated imply that this value vanishes. The two components have reduced union, with ideal
$$
 (T,Q)\cap(b_1,b_2,c_1,c_2)=(Q,T b_1,T b_2,T c_1,T c_2).
$$
Indeed $Q$ is irreducible and $T$ is an independent coordinate at a zero. This is precisely the gradient ideal of $TQ$. If $T$ is a unit the gradient in $b,c$ alone suffices. Thus shifts of the forward coordinates at order $l$ remove the correction. The same test applies successively, since those changes are the identity at zero scale and preserve the approaching critical loci. This proves formal equivalence to the leading model, including repeated roots. One may pass to the analytic equivalence needed here by analytic approximation applied to the coordinate-change equation with the invertible linear part fixed.

In the resulting product of $\rho$ and the factor consisting of the split pairs and $TQ$, scale the two sides of each pairing oppositely by a circle, including the $b,c$ pairs. The fixed locus has potential zero. At an exceptional point with $b$ or $c$ nonzero and $T=Q=0$, take $T,Q$ themselves as a pair instead. At a point where the leading factor has a nonzero differential it is a coordinate, giving a two-factor crossing. These models all have Milnor Euler number zero. Since the blowup centre lies in the zero fibre, the same is true downstairs by [proper direct image for nearby cycles](https://ananddeopurkar.org/seminars/mhm/sabbah_notredame1305.pdf#page=25). This proves the claimed sign at both sizes of jump.

The total excess on the ordinary side is therefore $\epsilon N(n(e+u)+2)$. It restores exactly the zero determinants removed from the two-degree family. The gross pencil integral then gives the formula at the top of the note. This proof uses only one unit of slack in the two-curve estimate and does not determine the next loss.
