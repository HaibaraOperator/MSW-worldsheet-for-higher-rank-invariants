# One point on a graph presentation

[Calculation](CALCULATION.md) · [Grade report](COVERAGE.md) · [Arithmetic](graph_incidence.py) · [Verification](verify.py)

This calculation adds a fourth or fifth nonzero term to twelve sectors. Let $d=ak+1$, with $a=3,4$ on X5 and X6. The new loss is $i=a$, one after the [first missed divisor](CALCULATION.md#a-divisor-of-two-or-three-points-on-the-graph-flag-j). The method also checks the eleven earlier results for $a=2$ using their own curve and primitive classifications. The argument uses local Euler integrals on a fixed surface incidence. It uses no GV or PT data, no wall formula and no change of stability. It needs independent mathematical review.

| Model | $r$ | $d$ | $j$ | Power of $q$ | $\Omega=\overline\Omega$ |
|---|---:|---:|---:|---:|---:|
| X5 | 7 | 16 | 30 | $-46523/840$ | 9,471,976,963,932,000 |
| X5 | 8 | 16 | 38 | $-1277/15$ | −14,738,722,775,773,500 |
| X5 | 9 | 16 | 45 | $-44921/360$ | 21,638,568,064,155,000 |
| X5 | 10 | 16 | 53 | $-26341/150$ | 30,375,650,263,644,000 |
| X5 | 9 | 21 | 50 | $-4809/40$ | 309,647,782,670,526,250 |
| X5 | 10 | 21 | 60 | $-50627/300$ | −437,799,043,221,298,500 |
| X6 | 7 | 10 | 20 | $-5837/168$ | −607,924,645,109,496 |
| X6 | 8 | 10 | 25 | $-635/12$ | −939,519,906,078,312 |
| X6 | 9 | 10 | 29 | $-16637/216$ | −1,373,144,478,114,456 |
| X6 | 10 | 10 | 34 | $-647/6$ | 1,921,552,025,101,344 |
| X6 | 9 | 13 | 32 | $-16037/216$ | −139,262,583,717,202,176 |
| X6 | 10 | 13 | 38 | $-6221/60$ | −196,233,640,692,421,248 |

## The ordinary incidence

All twelve [map tests](CALCULATION.md#fixed-charge-map-test) force an ordinary section. Use the conjugate surface ideal $I_{W/P}$ with $P$ of degree $r$ and $W$ of dimension one, allowing finite modifications. The slope comparison is strict since $2d<kr$. The inequalities $2P(x)<rx$ for $1\le x\le d$ give uniqueness of the embedding and $H^2(I_W(r))=0$. When the CM part of $W$ lies in a hyperplane $S$, the complementary evaluations on the primitive factor and the degree-$(r-1)$ forms on the finite image of the hyperplane equation all pass. For the other curves we check restriction below. Consequently the support gives the factor $(-1)^{V_d-i-1}(V_d-i)$ times the intrinsic weight of $I_W$.

This last statement follows also from the [support-section argument](QUINTIC_FLAGS.md#the-sign-of-the-extra-support-choice) with zero reverse space. The deformation of the ideal is the embedded deformation. In fact its determinant trivializes on the threefold, uniquely up to a scalar, and gives the inclusion off the subscheme. Across codimension two the inclusion extends by depth of the unit, also over a small extension. Its reduction is the given injection, so its cokernel is flat. We use the ideal only as a coordinate on this incidence. No table of curve indices is used.

Write $s=m_1$, $b=m_a-m_{a-1}$, $e=\chi(X)$, $N$ for the number of rigid graphs, and $L=s+P(d)-d=b+a-2$. In the [point convolution](CALCULATION.md#finite-modifications), the regular low factors are
$$
 B_c^{\rm reg}=(-1)^{L-1}(L-c)h_{1,1}[1+c].
$$
Retain the known correction at $a-1$. The new correction is
$$
 B_a-B_a^{\rm reg}
 =(-1)^{s+b+a}N\left[(s-1)(b-2)e+2s(b-1)\right].
$$

## Two bounds

At loss $a$ the minimum $p_a(C)-1$ is $P(ak)-1$. With nonconstant global functions, the [genus bound](CALCULATION.md#genus-and-hyperplane-containment) allows only degrees one and $ak$, at equality. The large part is a subcurve since the two pieces after subtracting an eigenvalue are cyclic quotients, and equality leaves no finite defect. For constant functions the bounds on a curve outside every hyperplane are as follows. The last two columns give the energy ceilings of the semistable ideal at each possible least equation.

| Model | $d$ | Target | No quadric | No cubic | Quadric ceiling | Cubic ceiling if needed |
|---|---:|---:|---:|---:|---:|---:|
| X5 | 16 | 29 | 27 | 17 | $-1/5$ | |
| X5 | 21 | 49 | 54 | 44 | $-119/20$ | $-14/5$ |
| X6 | 10 | 17 | 16 | 9 | $4/3$ | |
| X6 | 13 | 29 | 29 | 22 | $-23/12$ | $-1/9$ |

The quadric minima exclude all four ceilings. On the quintic a cubic is excluded by the Chern bound. On the sextic the [projection list](projection.py) at rank three, residue four, ceiling $-1/9$, allowing sections, is empty. In a split use the [separate minimality tests](CALCULATION.md#genus-test-on-both-pieces). Including numerical ties, only the quadric split with residual degree one reaches the target. The degree-$ak$ subcurve has at most one loss. It is a complete intersection $D=(H,F)$ of types $1,a$, since the hyperplane gap exceeds one and there is no new neutral primitive CM module at cost one. In the split, take the CM part of the hyperplane restriction. Any finite defect uses the one unit of slack. This still gives the required subcurve.

There is also a primitive bound, valid for any torsion-free surface module $J$ of degree $d$ through cost $a$. For a failure of $H^1(J)$ use the [extension by the unit](CALCULATION.md#evaluation-of-primitive-quotients) at degree $(a-1)k+1$. The four energy ceilings minus the semistable thresholds in table order are $-3,-8,-1,-4$. The only positive split is a degree-one quotient at minimum total cost $a-1$, leaving at most one more unit. The unit maps nontrivially to this quotient by torsion freeness of $J(-1)$ and positivity of the larger factor. A degree-one rank-one module with section has hull $D_R$ for a graph $R$. Indeed the section of the hull cuts a CM curve of degree one, necessarily a graph. The larger factor has hull $\mathcal O_S(a-1)$ by the same neutral result as above. Off finitely many points division by the unit now gives $J=D_R(a)$ there. In detail the quotient by the larger factor has divisor $R$ with multiplicity one, and $S$ is regular at the generic point of $R$ by the graph normal calculation. Extending by depth gives $J^{**}=D_R(a)$. This CM module has $H^1=0$ by the sequence with $\mathcal O_R(a-3)$ and restriction. A failure is therefore possible only after finite modification.

## Integrating the hyperplane choices

Here is a local way to do the point calculation which also covers noncyclic marks. Twist by one. For $W$ with CM part in $S$, the hyperplane equation gives
$$
 0\longrightarrow I_Z\longrightarrow I_W(1)\longrightarrow T\longrightarrow0 .
$$
The length $z$ of $Z$ is the length of the image of that equation in the finite defect. The torsion-free surface sheaf $T$ has degree $k-d$, cost $c=i-z$ and $\chi(T)=L-c$. There is only one $S$ since $d>k$. Conversely the projective extension classes of $T$ by $I_Z$ with nonzero pushout to $\mathcal O_X$ give exactly these ideals. The pushout specifies a nonzero map $T\to\mathcal O_S(1)$, hence an injection. Taking the preimage under restriction gives an ideal twisted by one, and passage back from the pushout cuts out the finite quotient. The hyperplane, its image and the quotient recover the data.

We compute the local weight before doing the integration over $T,Z$. Both summands are simple. The cross Hom groups vanish by torsion and negative surface degree, using the CM hull for a map from $I_Z$. Write $p=\dim\operatorname{Ext}^1(T,I_Z)$ and $q=\dim\operatorname{Ext}^1(I_Z,T)$. In the [cyclic chart](CALCULATION.md#local-weight-comparison) for these two objects the two arrow blocks occur in pairs. Their difference in dimensions is
$$
 p-q=-\chi(T,I_Z)=\chi(T)=L-c.
$$
The equality uses that a rank-zero module pairs to zero with a finite sheaf in the Euler pairing. Apply the [proper blowup identity](TWO.md#a-local-identity-for-auxiliary-variables) to the two blocks. After the relative scalar is removed, their contribution to the ambient dimension is $p+q-1$. With the transverse variables retained at both axes this gives the following local integral for the nonzero pushouts.

* Start with $(-1)^{L-c-1}(L-c)\nu_T\nu_{I_Z}$.
* Add the weights of the auxiliary nonzero projective reverse arrows, which are represented by extensions of $I_Z$ by $T$.
* Subtract the weights of the nonzero forward arrows with zero pushout.

The first line gives exactly the regular factors above, since the integrated point weight is $(-1)^z p_z$ and the primitive sign is already included in $h_{1,1}$. The other two lines are a calculation of the transverse Milnor fibres in this incidence. In particular they do not assume an index for the auxiliary objects.

Many terms in the last two lines cancel with **the same middle sheaf**, as follows. Let $T_0$ be the CM hull of $T$. A reverse class vanishing on pushout to $T_0$ is given by a unique projective map $I_Z\to T_0/T$ by the Hom vanishing. If its image is $A$, its kernel is an ideal $I_{Z'}$ and the preimage of $A$ in $T_0$ is $T'$. The middle sheaf is
$$
 \ker\big(\mathcal O_X\oplus T'\longrightarrow\mathcal O_{Z'}\big),
$$
where the second entry uses $T'\to A=I_Z/I_{Z'}\subset\mathcal O_{Z'}$. This is exactly the omitted forward class for $T',Z'$. Conversely start with a nonzero $T'\to\mathcal O_{Z'}$, take its kernel and take the preimage of its image in the unit. This inverts the construction. The sum of the cost and point length is preserved. The intrinsic local weights agree since the presentations give the same object. This calculation uses no separation assumption on the points.


## The remaining point and graph data

It remains to keep the arrows whose pushout to $T_0$ is nonzero. The ideal sequence of $Z$ and duality show they can occur only on the primitive graph just found. More explicitly put $J_0=T_0^\vee(1)$ on $S$. The group $H^1(T_0)$ vanishes by the CM test and duality. The dual of $\operatorname{Ext}^1(I_Z,T_0)$ is then the cokernel of
$$
 H^0(J_0)\longrightarrow H^0(J_0\otimes\mathcal O_Z).
$$
Indeed a CM sheaf of dimension two on $X$ has a two-term locally free resolution, giving $\mathcal Ext^1_X(T_0,\mathcal O_Z)=J_0\otimes\mathcal O_Z$. A nonzero functional on the cokernel gives a map $J_0\to\mathcal O_Z^*$ to the vector-space dual. Its image has length at most $z$, and the kernel has nonzero first cohomology. By the preceding primitive bound $T_0=I_{R/S}(1-a)$.

Let $Y=R\cap Z$ have length $m$. Via $T_0\subset\mathcal O_S(1-a)$, the nonzero pushout is specified by a nonzero map
$$
 v:I_Z\longrightarrow\mathcal O_R(1-a),\qquad
 [v]\in\mathbb P H^0(\mathcal O_R(m+1-a)).
$$
In fact the remaining first Ext against $\mathcal O_S(1-a)$ vanishes by the same evaluation test with ambient degree-$a$ forms, and restriction of $I_Z$ to the graph modulo torsion gives $\mathcal O_R(-Y)$. Thus $a-1\le m\le z\le a$.

Two explicit types of auxiliary objects result.

1. If $z=m=a-1$, the pushed-out sheaf is
   $$
   B_p=\ker\big(\mathcal O_X\oplus\mathcal O_S(1-a)
                   \xrightarrow{(1,-p)}\mathcal O_R\big),
   $$
   with $p$ cutting $Y$ on $R$. At total loss $a$ there is a one-point quotient of this sheaf nonzero on $T_0$. Conversely every such quotient recovers $T$ by restriction and gives an extension over $I_Y$. For $z=a$, $m=a-1$, one instead has a one-point quotient induced by $I_Y/I_Z$. The same holds if $m=z=a$ and the linear entry of $v$ divides the form cutting $Z$ on $R$. In this last case take $Y$ in the definition of $B_p$ to be the length-$(a-1)$ divisor after removing that root. These are exactly the quotients zero on $T_0$. The descriptions meet without duplication since the pushout and the map $v$ are recovered intrinsically. This works for repeated roots.
2. If $m=z=a$ and the linear entry $\ell$ of $v$ is coprime to the form $g$ cutting $Z$ on $R$, the auxiliary object is
   $$
   \ker\big(\mathcal O_X\oplus\mathcal O_S(1-a)
                \xrightarrow{(\ell,-g)}\mathcal O_R(1)\big).
   $$
   Indeed $\ell u=g w$ on the graph requires $u$ to vanish on $Z$ and the prescribed restriction of $w$. The two entries are defined up to their two scalar changes. There is no further mark.

## Joining the nonplanar curves

For a nonplanar CM curve $C$ containing $D=(H,F)$ the pure quotient $I_D/I_C$ is supported on a rigid graph $R$. Its degree is one, so it is a line bundle on $R$, equal to $\mathcal O_R(-1)$ at loss $a-1$ and $\mathcal O_R$ at loss $a$. The hyperplane $H$ is unique. Two different hyperplanes could share at most $k$ degrees of $D$ whereas two degree-$(ak)$ subcurves of $C$ must share at least $ak-1$. Taking the CM part on $H$ recovers $D$ since the image of its linear generator on the graph is nonzero. These facts apply also to multiple components.

At loss $a-1$ the linear generator must map to a nonzero constant. Adjusting the other generator by a multiple gives $I_C=H I_R+(Q)$ for $Q\in I_R(a)$, $H\nmid Q$. Its high restriction and the evaluation on one mark are onto by the presentation and generation of the graph ideal in degrees at most two. Use the whole family
$$
 B=\operatorname{coker}\big(\mathcal O_X(-a)\xrightarrow{(Q,H)}
              I_R\oplus\mathcal O_X(1-a)\big),
$$
where $Q$ is nonzero modulo $H I_R(a-1)$. The ordinary part is $I_C(1)$. Exactly the added multiples $Q=H p$ give $B_p$ of the preceding section. At the desired total cost take every one-point quotient of $B$.

The family of $B$ is smooth of dimension $n=s+b-3$ and Euler number $s(b-1)$ for each graph. The target is rigid. The cross first Ext groups vanish by positive restriction, the normal bundle on $R$ and negativity in the other order. More explicitly $\operatorname{Ext}^1(I_R,\mathcal O_X(1-a))$ uses $\omega_R(1-a)$ and $\operatorname{Ext}^1(\mathcal O_X(1-a),I_R)$ uses $H^1(I_R(a-1))$. Both vanish. After twisting by $a$ the target has no higher cohomology, so the free presentation lifts uniquely up to frame as in [the ordered line calculation](QUINTIC_FLAGS.md#a-projective-bundle-of-extensions). The upper triangular frame changes give precisely the stated projective choices.

At CM loss $a$, write $\ell,g$ for the two images in the quotient $\mathcal O_R$. They are coprime of degrees one and $a$. The relation forces $(H,F)|_R=t(\ell,g)$ for a scalar $t$. The maps in degree $r$ are onto since the multiples of these two coprime forms span the degree-$r$ forms on $R$, and the complete intersection itself has independent restriction. Set
$$
 U=\mathcal O_X\oplus\mathcal O_X(1-a),\qquad
 A=\ker\big(U\xrightarrow{(\ell,g)}\mathcal O_R(1)\big).
$$
Take the cokernel of $(-F,H):\mathcal O_X(-a)\to A$ with $H\ne0$. For $F$ nonzero modulo $H$ this gives exactly the twisted curve ideals. If $F$ is a multiple of $H$ reduce it to zero by a shear. Then $H$ contains $R$ and the cokernel is exactly the second auxiliary type, up to signs. The term $g$ changes by a multiple of $\ell$ in this reduction, preserving coprimality.

These are again smooth presentation germs, of dimension $n+1$. To see this, every map from $A$ to $U$ extends uniquely to $U$ and $\operatorname{Ext}^1(A,U)=0$. Indeed the only possible obstruction comes from $\operatorname{Ext}^2(\mathcal O_R(1),U)=H^0(U|_R\otimes\omega_R(-1))=0$. Thus the inclusion deforms with $A$, and $\mathcal O_R(1)$ is rigid. All higher cohomology of $A(a)$ vanishes, since the products of the coprime pair with forms of degrees $a,1$ span the $a+2$ values in degree $a+1$. The presentation lifts as before. The pair contributes $2+(a+1)-1$ projective parameters. The column has $m_a+s-(a+2)$ parameters. Subtract the $2+m_{a-1}$ frame changes of $U$, with the column scalar already absorbed by the common scalar. This gives $s+b-2$. The presentations have only scalar automorphisms by coprimality and $H\ne0$.

The Euler number of the last family is $2+2(s-2)$ per graph. For $H$ not containing $R$, the choice of $H$ gives two in Euler number, and $F$ modulo $H$ is required to miss their intersection, an affine fibre after scaling. For $H$ containing $R$ and $F$ nonzero modulo $H$, the projective coprime pairs have Euler number zero by scaling just one entry. At the reduced $F=0$, both scales act, leaving a projective linear form and a projective form of degree $a$ nonzero at its root. This adds $2(s-2)$.


## The one-point weight

Off $R$ the two generators of $B$ have the relation $(Q,H)$. A quotient value either uses an available generator on the smooth chart or gives one equation with a nonzero derivative in $H$ or $Q$. At a common zero this uses the generation of $I_R(a)$ off $R$. Along $R$, in normal coordinates $x,y$, write $Q=xQ_1+yQ_2$. With projective values $\alpha,\beta,\gamma$ of the three local generators the two relations are
$$
 x\beta-y\alpha=0,\qquad Q_1\alpha+Q_2\beta+H\gamma=0.
$$
When $\alpha,\beta$ do not both vanish the normal motions and the two freely varied conormal values of $Q$ suffice. When $\gamma=1$, $\alpha=\beta=0$, use the value of $H$ to eliminate the second relation. This leaves the first relation with four independent coordinates transverse to a smooth family of dimension
$$
 1+(s-2)+(b-2)=n .
$$
Here the point lies on $R$, $H$ contains that point and $Q$ varies in the projective fibre.

For precision the sign is computed at the kernel of the point quotient, not from the quotient space alone. Use [the single reverse coordinate calculation](CALCULATION.md#a-single-missed-evaluation-on-a-graph-flag-j) for $B$ and the shifted point. Depth at least two gives the required Hom vanishings. The smooth family of $B$ and the moving point have constant critical value, the fibre generators give the projective forward arrows and the relations give the reverse arrows. Splitting the independent equations and their paired variables leaves the potential
$$
 t(x\beta-y\alpha)+g(t,\mathbf u)
$$
where $\mathbf u$ comprises the $n$ smooth parameters and $g(0,\mathbf u)=0$. This uses the Morse lemma with parameters on the coefficient of $t$. We verify the extra component needed to determine $g$.

At a general singular point $H|_R$ has its unique root there. Replace $Q$ by $Q+\epsilon F'$ with $F'$ nonzero at the root. The complete intersection with $H$ then misses $R$ for $\epsilon\ne0$. Take its union with $R$. The relative restriction of the two generators to $R$ has image the ideal $(H|_R,\epsilon)$ at that point. Its flat limit imposes precisely the extra zero on the generator $Q$, giving the quotient $\alpha=\beta=0$. Thus the locus of CM members of dimension $n+1$ contains the singular family in its closure, by irreducibility of the latter. The kernel with a point quotient has depth one there, so the general CM member is outside $t=0$. For $t\ne0$ the critical equations force all four transverse coordinates to vanish. A component of dimension $n+1$ forces $g$ to be constant. This conclusion holds along the whole singular family by the same dimension test. The Milnor Euler number of the remaining product is zero by the circle action with opposite weights on the two sides of the pairing. The weight is consequently $(-1)^{n+3}$ throughout, including at the new hyperplane limits. This agrees with $(-1)^{n+1}$ for the coprime family.

## Removing the free point exactly once

Put $C_0=s(b-1)$. The unsigned Euler integral of the projective point choices on $B$ is
$$
 C_0(e+2)+(e-2)(s-1)(b-2)+2(s-1)(b-3).
$$
The first term counts one generator everywhere and an extra one along $R$. Off $R$ a further generator requires $H=Q=0$. On $R$ it requires $H=0$ and two zero conormal values. These reduce the ranks of the section choices by the indicated amounts. Add $2(s-1)$ from the coprime presentation. After the dimension sign, subtract the free point already obtained by convolving the first correction with $p_1=e$. This gives the formula at the start of the note.

| Model | $a$ | $b$ | Point choices per graph | Coprime choices per graph | $B_{a-1}-B_{a-1}^{\rm reg}$ | $B_a-B_a^{\rm reg}$ |
|---|---:|---:|---:|---:|---:|---:|
| X5 | 3 | 20 | −33,218 | 8 | 273,125 | −40,853,750 |
| X5 | 4 | 35 | −60,068 | 8 | 488,750 | −74,922,500 |
| X6 | 3 | 13 | −16,434 | 6 | 378,432 | −52,318,224 |
| X6 | 4 | 22 | −29,214 | 6 | 662,256 | −95,175,648 |

At $a=2$ the correction gives $18\,141\,250$ on X5 and $23\,746\,608$ on X6, in agreement with [the direct double-mark calculation](CALCULATION.md#two-marks-on-a-graph-quadric-flag-j) at all eleven ranks combined. This comparison uses only the arithmetic of the point and coprime contributions at $a=2$. The stronger primitive split test of this note is used only at $a=3,4$. The generator counts the individual loci while [verify.py](verify.py) removes the point series from the exported coefficients and tests the reduced expression with an independently computed section dimension.


## Degree nine on X8 in rank ten

At $k=2$, $d=9$, $r=10$, $i=4$, the two orientations are needed. The result is
$$
 [q^{-8837/120}]\ h_{10,-9}=-393\,697\,122\,415\,935\,232
 \qquad (j=28,\ \chi=299).
$$
The multicover contribution vanishes. The following additions to the proof handle the covering coordinate of weight four and the failure of the high evaluation.

### The quartic on the low side

The target $p_a(C)-1$ is 19. The bounds with no quadratic or cubic equation are 19 and 13, respectively. The semistable energy ceilings on a quadric and a cubic are $1/8$ and $5/4$. The quadric minimum excludes the former, and the rank-three projection test allowing sections has no surviving list for the latter in residue three. The minimal splits after testing each factor leave only a quadric with residual degree one, bound 20. For nonconstant functions only the line and degree-eight split reaches 19. As above, the large piece is a complete intersection of types $1,4$. All high restrictions of the nonplanar families, including one point on the first family, are onto. In particular the quartic system now contains the equation of the graph over its projected line, so the two conormal values are available everywhere. The complete classification and weights of the two families therefore apply.

On the primitive side $d-k=7$. The extension ceiling is two below the semistable minimum and the three split costs are $3,5,6$. The same argument as for X5 and X6 forces hull $D_R(4)$ for any failure. In passing from $\operatorname{Ext}^1(I_Z,I_{R/S}(-3))$ to functions on $R$, one evaluation needs care. The ambient quartics on $S$ can fail to evaluate on a length-four scheme. We give the check without any reducedness assumption.

Work with the length-at-most-four intersection of $Z$ with $S$ and project to the ordinary plane. In its algebra $A$ let $B$ be the subalgebra of projected functions. The ordinary quartics span $B$ by the monomial length bound. The algebra $A$ is generated over $B$ by the extra coordinate $w$ with a monic quadratic relation. If $\dim A-\dim B\le1$, the quartics span $A$ since they also contain $w$. Otherwise necessarily $\dim A=4$, $\dim B=2$. In this case use the **full primitive module**. For the conjugate graph $R'$ on $S$ one has $D_R(4)=I_{R'/S}(5)$. Its pushforward by the double projection is
$$
 \mathcal O_{\mathbb P^2}(4)\oplus\mathcal O_{\mathbb P^2}(1).
$$
Indeed shift $w$ by the quartic describing $R'$ along the projected line. In the projected ideal the ordinary summand vanishes along that line, and the shifted summand is unrestricted. Both summands after twisting evaluate onto the length-two projection. The projected restriction to the whole scheme is a quotient of this evaluation by finiteness. Thus the full module has no miss in exactly the case where the ambient proof might fail. All surviving auxiliary classes have the description by $v$ above. This proves the low formula with $s=4$, $b=16$, $N=29\,504$ and $e=-296$.

### The quintic on the high side

The [matrix tests](graph_matrices.py) give a section in at least one orientation. The complementary degree is 11. Its first nonplanar and primitive tests are those at $a=5$ in [the longer graph calculation](LONGER_GRAPHS.md#existence-of-a-section). There is no positive saturation gain since $(r-1)\delta=9/10$. The only high miss in the ordinary ideal chart requires the ground and a canonical divisor of length four on the complementary graph. The hyperplane multiples have weight nine and evaluate on the entire defect. Thus the low calculation above first gives the intrinsic ideal weight times the **independent** support factor. This step does not presume actual independence at the exceptional divisors.

For the [two columns](LONGER_GRAPHS.md#the-two-presentations) take $a=b=5$ in the notation there, so the two lower entries have degrees one and five and the upper target is $I_R$. Both pivots and stability are checked as in that calculation. The graph ideal is generated through degree four. To check the support sign without any smoothness assumption at the low misses, use [the support projection on the ideal](QUINTIC_FLAGS.md#the-sign-of-the-extra-support-choice). Here the first column at determinant zero is $(Hp,H)$ with $p|_R$ cutting the divisor. Its cokernel is
$$
 B_p=\ker\big(\mathcal O_X\oplus\mathcal O_S(-4)
       \xrightarrow{(1,-p)}\mathcal O_R\big).
$$
The second column in this quotient has zero first entry and a nonzero quintic on $S$ through $R$. The dual triangle of $B_p$ has primitive term the modification of $D_R(5)$ on the divisor, by the dual of $p$. Exactly as in [the zero determinant argument](QUINTIC_FLAGS.md#the-zero-gain-and-zero-determinant-loci), the dual of the two-column complex represents the unique extra support direction. The smooth dimension of that complex is 314 by the same free presentation test, using the rigid target $I_R\oplus\mathcal O_X(-4)$. Thus each deleted determinant is restored with positive sign, including at a multiple root. There are $2\cdot 5\cdot 18$ such choices per graph in Euler number.

After including the two low corrections $1\,770\,240$ and $-363\,253\,248$ in the convolution, the ordinary term is $-393\,697\,123\,203\,101\,952$. The net complementary term is $4\cdot23\cdot290N=787\,166\,720$. The verifier computes the two low corrections together before removing the free point and checks the matrix dimension against the ground family and support dimensions.
