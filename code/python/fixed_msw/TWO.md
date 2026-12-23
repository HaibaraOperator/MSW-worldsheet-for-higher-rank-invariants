# Two marks on a primitive line bundle

[Main calculation](CALCULATION.md) · [Coverage](COVERAGE.md) · [Local checks](two_marks.py) · [Coefficient generator](coefficients.py)

This note treats one further charged coefficient on the generic quintic. It includes a comparison at a possibly singular surface section. The statement concerns the fixed Hilbert polynomial in the table. The calculation uses no external curve data or change of stability. As with the other local arguments, the analytic and geometric steps need independent mathematical review.

| Model | $r$ | $d$ | $i$ | $j$ | Power of $q$ | $\overline\Omega=\Omega$ |
|---|---:|---:|---:|---:|---:|---:|
| X5 | 10 | 23 | 4 | 62 | $-50063/300$ | 97,822,158,887,288,745,000 |

## Support and primitive modules

Both degrees 23 and 27 pass the [minimal-equation test](CALCULATION.md#stronger-bounds-for-a-minimal-equation). The bounds for $p_a-1$ by least equation degree $2,3,4,5,\ge6$ are $(57,55,56,34,-5)$ and $(79,77,74,65,26)$. Since $P(23)=62$ and $P(27)=84$ both gaps are five. The only other signatures are the zero-gain proper image and primitive kernel. Both primitive evaluations at all intermediate costs and the required lifting tests pass.

Use the primitive residue of degree two on a hyperplane section $S$. We identify duals and twists only in the CM classification. At the end we use the marked primitive module in the indicated orientation. There are five costs.

* At cost zero the residual conic is smooth and rigid. Extend [the four-mark line argument](CALCULATION.md#four-marks-at-degree-nineteen) to the conic. Its two equations in the three-space have degrees one and two. The two coefficients in the ambient equation have degrees four and three, each separating every scheme of length four. The same normal motions, annihilator bound and point weights apply.
* At cost one the twisted cubic or the pair of disjoint lines determines its span. The spanning section is smooth for a general quintic through the curve. The ideal is generated through quadrics, and the restriction of linear forms to the curve is an isomorphism. Thus duality lifts the section recovering the curve. These primitive germs are smooth and isolated by rigidity. All three remaining marks pass the smooth-surface argument.
* At cost two the remaining two marks require the argument below.
* At cost three use the [one-mark comparison](CALCULATION.md#one-remaining-mark-on-a-primitive-cm-sheaf), with the two evaluations and parities checked by `one_mark_test`.
* At cost four the primitive CM weight enters without a further mark.

### The cost-two modules

Normalize to a CM module $J$ of degree two and $\chi(J)=0$. A section gives exactly the minimal ribbon discussed in [the ribbon calculation](CALCULATION.md#the-ribbon-and-the-hyperplane-boundary). That argument proves that $J$ is invertible on $S$ and has no first-order deformations in $X$. It allows a singular $S$. The dual twist $J^\vee(1)$ has no section by the degree-three exclusion there.

Here is a check for the other modules. If $J$ has no section, $J$ and $J^\vee(1)$ have zero cohomology. The two calculations [in degree seven](CALCULATION.md#independent-and-dependent-ribbon-generators) and [in degree eight](CALCULATION.md#the-low-primitive-calculation) give vanishing of first cohomology after twisting either by one. Restriction to an integral cut and duality now give $H^1(J(t))=0$ for every twist, since the restrictions after twist two have degree greater than ten in both orientations. Hence the module is arithmetically Cohen–Macaulay on the three-space. It is 2-regular there. In positive degrees the Hilbert function is $(5t^2-t)/2$. The numerator of its series with denominator $(1-z)^4$ is $2z+z^2-3z^3$. Its minimal presentation has the form
$$
0\longrightarrow \mathcal O(-2)^b\oplus\mathcal O(-3)^3
 \longrightarrow \mathcal O(-1)^2\oplus\mathcal O(-2)^{1+b}
 \longrightarrow J\longrightarrow0.
$$
Here $b\le1$. Two independent linear relations between the first two generators would have determinant zero identically by degree. Proportional columns of linear forms would then give either a constant dependence between the generators or a constant dependence between the relations.

For $b=0,1$ the numbers of matrix parameters are 72 and 92. Subtract the dimensions of the two bundle automorphism groups and add back the common scalar and the homotopies from target to source. This gives
$$
72-9-13+1=51,\qquad 92-22-24+1+2=49 .
$$
Indeed, the module is simple and the infinitesimal stabilizers inducing zero on it are exactly the homotopies. A quintic on the three-space has projective parameter dimension 55, and the span contributes four choices in dimension. The second case is excluded generically. In the first, the general matrix has smooth determinant. Evaluation at a point is onto all matrices, the rank-at-most-one locus has codimension four, and the rank-two determinant is smooth transversely for general entries. The nonsmooth locus has insufficient dimension to occur for a general quintic. A general fixed threefold has a reduced zero-dimensional set of these modules by generic smoothness on the matrix incidence modulo the smooth frame orbits. This incidence also captures first-order deformations. The support lifts by the determinant on $X$, and the graded resolution lifts by the vanishing of first cohomology in every twist, lifting the generators and then their relations. So the non-ribbon modules are isolated line bundles on smooth sections.

## Local calculation at two marks

We give the argument for the isolated invertible module $T$ in the actual orientation, including the ribbon case. We will not need either of the primitive point weights at a singularity individually. Use the [two-row construction](CALCULATION.md#one-remaining-mark-on-a-primitive-cm-sheaf) and set
$$
l=L_d-2=42,\qquad h=L_{27}-2=60,\qquad M=m_9=645,\qquad U=M+h=705 .
$$
The low section $\tau$ has $l$ parameters, the high extension $A$ has $h$ parameters, and the other high entry $g$ has $M$. The high vector $(A,g)$ and the low section must both be nonzero. Locally the quotient by two points has a generator $a$ from $T$ and a generator $u$ from the unit. On a cyclic target the conditions in local trivializations are
$$
 fa+Au=0,\qquad \tau a+g u=0 ,
$$
where $f$ defines $S$. Changes of lifts in these equations are triangular changes of the free coordinates. All evaluations of length two used here are surjective. At a singular point the high section can also vary freely to first order in all three coordinates. In fact the test for the high bundle one twist earlier is `lift_bound(5,17,3)`. Multiply a section nonzero at the point by the four ordinary values through order one.

The deformation comparison with the sheaf again follows by the lift of the extension by $\mathcal O_X(1-r)$. After imposing the two marks the space of lifted sections has dimension $M+l-2$, since the two evaluations are onto the point quotient. The higher cohomology vanishes as in the one-mark calculation. In particular the extra section coordinates are smooth variables. For the other part of the germ use the same [analytic cyclic minimal model](https://arxiv.org/abs/2306.00771) with $T,\mathcal O_X$ and point objects $k_p[-1]$, now allowing a multiplicity of two at a point. Strictly triangular arrows give the completed germ by twisting, and frames are removed after the sections have been included. This computes the actual sheaf germ at the fixed polynomial.

Write $\Phi(W)=1-\chi(\mathrm{MF}(W))$ for the Euler factor of a potential, omitting the common dimension sign. At a point of multiplicity $n$ on $S$, the three loop matrices give $3n^2$ variables, and $a,u$ and the return $t$ to $T$ give $3n$ more. Removing the point frame and the $n$ section conditions adds $2n^2+2n$ to the unmarked parity calculation. In the primitive modification alone the corresponding difference is the same, from $3n^2+2n-n^2$. Both are even. Off $S$ only the unit generator is used, again with even difference. Thus a common sign multiplies all formulas below. A smooth ordinary point has factor one.

For $p\in S$ put $w_p$ equal to the weight factor of the primitive one-point modification. For $Z\subset S$ of length two put $w_Z$ equal to the corresponding two-point factor. This is the Euler factor of the intrinsic modified sheaf germ. We keep it even if the germ admits deformations that change the hull. The desired weighted count above $T$, in units of the common sign, is
$$
 (U-2)\left(l p_2+(l-1)e\int_S w_p+(l-2)\int_{\mathrm{Hilb}^2 S}w_Z\right).
$$
Here $p_2=\chi(\mathrm{Hilb}^2 X)$ and all integrals are Euler integrals.

### A local identity for auxiliary variables

Suppose an analytic function of diagonal parameters and two vectors $x,y$ of dimensions $a,b$ depends on them through products $x_i y_j$. At the given diagonal parameters let $W_0$ be its restriction to the origin of the two vectors. Then
$$
 \int_{\mathbb P(x)}\Phi(W|_{[x],0})-
 \int_{\mathbb P(y)}\Phi(W|_{0,[y]})=(a-b)\Phi(W_0).
$$
The terms on the left mean the full germ at the indicated axis, including its transverse variables, with a free scalar removed. To verify the equality pull back the potential to the line bundle $\mathcal O(-1,-1)$ over the product of projective spaces. The two projections are blowups of zero sections. Proper direct image of nearby cycles gives exceptional corrections $(b-1)a\Phi(W_0)$ and $(a-1)b\Phi(W_0)$. Their difference proves the formula. See the [local blowup calculation](CALCULATION.md#two-orders-of-the-same-distinct-factors) and [Sabbah, lecture 3](https://ananddeopurkar.org/seminars/mhm/sabbah_notredame1305.pdf#page=25). We use this as a change of coordinates for Euler integration inside one marked chart. Some of the auxiliary vectors used to complete these integrals give zero determinant and are explicitly removed from the count.

### Two distinct positions

At a point on $S$ the potential is the primitive point potential plus $u t v$, where $v$ is a high evaluation coordinate. For distinct points use one such term for each point. Every cycle through the unit contains a factor $u$ and a return $t$ at the same point. Surjectivity makes the coefficients separate high coordinates, as in the one-mark proof. A point with $u\ne0$ or $v\ne0$ is removed from the primitive potential by a quadratic pair. At $u=v=0$, a circle acting oppositely on $u,v$ leaves just the primitive point germ for the Euler integral. Call this latter point active.

With all weights set to one and $s$ of the two positions on $S$, let $v$ now count the positions where $u=0$ and let $z=s-v$. The ordinary Euler number is
$$
 \sum_{v=0}^s\binom sv\big((l-v)(U-2+s-z)-z(l-v-1)\big)
 =(U-2)\left(l+s(l-1)+\binom{s}{2}(l-2)\right).
$$
Indeed, vanishing of the low section is required at the $v$ positions. At the $z$ other surface positions the high extension vanishes and one further high condition is needed exactly when the low section vanishes. Each point off the surface imposes a single high condition.

For the additional factor $w_p-1$ count the choices making $p$ active. If the second point is off $S$, the multiplicity is $(U-2)(l-1)$. If it is on $S$, it is
$$
(l-2)(U-1)+(U-2)+(l-2)(U-3)=(U-2)(2l-3).
$$
The summands separate zero unit image, nonzero image with nonvanishing low value, and nonzero image with zero low value. When both points are active, add $w_{\{p,q\}}-w_p-w_q+1$ with multiplicity $(U-2)(l-2)$. This gives the desired expression over distinct positions without assuming multiplicativity of primitive weights.

### Two marks at a single position

The target is either cyclic on a length-two tangent scheme $Z$, or split with two copies of $k_p$. For $Z\subset S$ the ordinary multiplicities for $u$ a unit, nonzero nilpotent or zero are
$$
l(U-4)+3,\qquad 1,\qquad (l-2)U .
$$
For the first, normalize $u=1$. The two high extension values vanish. According as $\tau$ on $Z$ is a unit, nonzero nilpotent or zero, the high fibre has Euler number $U-2,U-3,U-4$, and the low choices have Euler numbers $1,1,l-2$. In the second normalize $a=1$ and the nilpotent coefficient of $u$ to one by the relative scalar. The constant low value is zero and the remaining high conditions are affine. The excluded zero high vector subtracts $l-2$ from $l-1$. The third requires the low section to vanish on $Z$. Their sum is $(U-2)(2l-2)$. In a direction transverse to a smooth $S$, the zero image case is impossible. The other two give $(U-2)+(l-1)(U-3)$ and $l-1$, summing to $l(U-2)$. A split target requires both generators, with $A(p)=\tau(p)=g(p)=0$. This gives $(l-1)(U-2)$. These are the required ordinary factors. At a smooth point the regular deformation test applies.

Now take a singular point. Every tangent direction gives $Z\subset S$, with parameter space $\mathbb P^2$. If $u$ generates $Z$, the two high evaluations pair with the two return variables and the weight is one. The following local form handles both a nonzero nilpotent $u$ and the split module.

Use the frame $a=e_1,u=e_2$ for the independent images. Write the three point matrices as
$$
X_i=\begin{pmatrix}P_i&b_i\\ c_i&Q_i\end{pmatrix}.
$$
At the split point all entries are zero in centred coordinates. For the nilpotent image the only nonzero entry vector is $c$, in the given tangent direction. Write $W_p(P,t)$ for the primitive one-point potential in the frame with $a=1$. It vanishes at $t=0$. After splitting a quadratic pair the local potential, up to smooth variables, is
$$
\boxed{\displaystyle
 W_p(P,t)+\det(P-Q,b,c)+t\, b\cdot C .}
$$
Here $C$ gives three independent high coordinates. At the split centre it is the first derivative of the high row in a local trivialization. For a fixed nonzero $c$ a translation in these coordinates is allowed.

To check the form, first pair the second return coordinate with the constant high value. This pairing is invertible at the split origin and remains so for a small representative of the nonzero nilpotent. Call the other return coordinate $t$. With $t=0$ the eliminated return also vanishes, and only the pure point trace $\operatorname{tr}X_1[X_2,X_3]$ remains. It equals the determinant in the box. With $b=0$ all point matrices are lower triangular. The eliminated return again vanishes by the equation of the constant high value. A cycle starting with the second generator cannot reach the first return. Cycles starting with the first generator and returning to it use only the first diagonal entries. The restriction is exactly $W_p(P,t)$. The difference after subtracting these two restrictions lies in $(t)\cap(b_1,b_2,b_3)=t(b_1,b_2,b_3)$.

The coefficients of $tb_i$ at the origin vary by the first derivatives of the high row. One way to see the differential is to take the point quotient with $X_i=\varepsilon_i E_{12}$ and its two generators in the displayed frame. The upper component of its single relation evaluates the high row to first order on the second generator, giving the derivative in the direction $\varepsilon$. The supporting equation has zero first derivative at this singular point. The coefficient is the derivative of the potential in the first return coordinate, as in the one-mark local model. Thus $C$ can be used as coordinates by the first-jet test. Along the triangular centres this change is affine in the high parameters. Indeed at first order in the returns a cycle visits the unit at most once. Equivalently, before elimination the coefficients of the returns are the two linear quotient relations, and the second solves for the constant high value with unit coefficient. Changing $c$ by a nonzero scalar is a frame change with the corresponding rescaling of the high vector. These observations justify the coordinate test for every nilpotent direction.

### The cyclic contribution at a singularity

At $c\ne0$, two transverse components of $b$ pair with the two independent differences of $P,Q$ transverse to $c$. The residual form is $W_p(P,t)+t b_\parallel C_\parallel$, where $C_\parallel$ is the pairing with $c$ in a local frame. A nonzero $C_\parallel$ leaves weight one after splitting a pair. At $C_\parallel=0$ a circle with opposite weights on the two extra variables gives $w_p$. The affine high integral, completed by the possible zero vector, is therefore $w_p$, since the nonzero values have Euler number zero.

Let $B$ be the auxiliary weight at that zero high vector in the nilpotent chart. The integral with $u$ nonzero nilpotent is
$$
 (l-1)w_p-(l-2)B .
$$
The subtraction occurs exactly when the whole low value on $Z$ vanishes. For the $u=0$ integral keep the first generator cyclic and use the local identity with $x=(A,g)$ of dimension $U$ and $y=u$ of dimension two. Every passage through the unit uses both $A$ and $u$, and the extra $g$ coordinates are smooth. The lift conditions can be solved in the two low evaluation coordinates here. On the common zero locus the primitive germ is that of the modification by $Z$. On the projective $u$ directions with zero high vector the unit directions contribute one and the nilpotent direction contributes $B$. The pure contribution is consequently
$$
 (l-2)\big((U-2)w_Z+1+B\big).
$$
Adding the unit contribution $l(U-4)+3$ cancels $B$. The cyclic integral in a fixed direction is
$$
 (U-2)(l+(l-2)w_Z)+(l-1)(w_p-1).
$$

### The split contribution at a singularity

At $b=c=C=0$ simultaneous opposite scaling on $(c,C)$ and $b$ leaves $W_p$. Thus the high directions with zero derivative give $(U-5)w_p$. For the other directions use the same local identity for the boxed form with $x=(c,C)$ of dimension six and $y=b$ of dimension three. On the projective $b$ directions the term $t\,b\cdot C$ eliminates the return and one high coordinate. The determinant gives two quadratic pairs and the weight is one. The integral on the projective $(c,C)$ directions is therefore $3+3w_p$. Its open part with $c\ne0$ contributes $3w_p$ by the affine calculation above. The part with $c=0$ gives precisely 3. Including the low choice, the split contribution is
$$
 (l-1)((U-5)w_p+3).
$$
The three cyclic tangent directions in Euler number supplied the extra $3(l-1)(w_p-1)$. Their sum with the split term is exactly $(l-1)(U-2)w_p$. This proves the claimed integrated formula, including the diagonal. In particular no smooth value was assigned to a singular primitive modification.

## Arithmetic

[two_marks.py](two_marks.py) checks the dimensional calculation, the twelve coefficients of the trace determinant, the high jet bound and the ordinary and weighted multiplicities with independent formal weight values. It cannot certify the analytic local form or geometry. [verify.py](verify.py) separately reconstructs the curve factors from the export. For this coefficient the rank-one residue has first grade two. The factors
$$
 B_i=-(44-i)h_{1,2}[2+i],\qquad 0\le i\le4
$$
are $53\,614\,000$, $-19\,004\,677\,750$, $-40\,055\,925\,472\,500$, $-8\,920\,421\,250\,973\,750$ and $-890\,347\,810\,580\,385\,000$. With the point series $(1,-200,19500,-1234000,56923950)$ the answer is $703\sum_{i=0}^4p_{4-i}B_i$. The integral and rational indices agree.
