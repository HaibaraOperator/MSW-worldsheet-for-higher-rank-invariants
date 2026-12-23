# The first degree-two pair in the neutral series

[Calculation](CALCULATION.md) · [Point and graph projections](PAIR_PROJECTION.md) · [Split-pencil check at rank seven](OCTIC_SEVEN.md) · [Code](pair_projection.py) · [Tests](verify.py)

The first pair of degree-two curves contributes at $n_2=2r-2P(2)$, where $P$ bounds the genus minus one. We obtain 22 additional terms by studying three presentations of a surface sheaf at one fixed Hilbert polynomial. The argument uses the same [local calculation of the Milnor Euler number](PAIR_PROJECTION.md#local-weights-at-fixed-charge) as the two-presentation case. There is no change of stability and no input from GV or PT counts. The identification of local weights and the geometric reductions below are research arguments that need independent review.

| Model | Ranks | $n_2$ | Grades $j=n_2+c$ | Added |
|---|---:|---:|---:|---:|
| [X5](../../../data/X5/X5.csv) | 5–10 | $2r+2$ | $c=0,1$ | 12 |
| [X6](../../../data/X6/X6.csv) | 7 | $2r$ | $c=0$ | 1 |
| X6 | 8–10 | $2r$ | $c=0,1$ | 6 |
| [X8](../../../data/X8/X8.csv) | 8–10 | $2r-4$ | $c=0$ | 3 |

Write $m=m_r$, $e=e(X)$, $p_a$ for the Euler number of the length-$a$ point scheme and $N$ for the number of graph lines. Let $G$ be the Euler number of the extremal degree-two family. It is the conic count on X5, $N$ on X6 and six on X8. At $n=j$, put $b=n-r-2$. The answer is
$$
\begin{aligned}
 (-1)^{m-1}\overline\Omega_{r,0}[n]
 &= (m-n)p_n+(m-n-r)N^2\sum_{v=0}^b\binom{v+3}3p_{b-v}\\
 &\quad +(m-n-2r)Z_c,\\
 Z_0&=G^2,\\
 Z_1&=\begin{cases}
 (e+4)G^2-2G\binom{N}{2}&\text{on X5},\\
 eG^2-2G C&\text{on X6}.
 \end{cases}
\end{aligned}
$$
Here $C$ is the sextic graph-conic count from the [rank-one trace](coefficients.py), $C=h_{1,1}[2]+(e+2)N$ in the file's grade convention. All three terms have different projective widths. Dividing by the same width for the three calculations would give an incorrect result.

| Model | $r$ | $d$ | $j$ | Power of $q$ | $\Omega=\overline\Omega$ |
|---|---:|---:|---:|---:|---:|
| X5 | 10 | 0 | 23 | $-1237/6$ | −257,393,112,727,580,962,239,905,444,000 |
| X6 | 10 | 0 | 21 | $-243/2$ | 8,600,637,757,158,435,357,000,977,112 |
| X8 | 10 | 0 | 16 | $-257/3$ | −4,381,527,655,077,211,596,767,957,272 |

## Recovering the three presentations

The [map test](CALCULATION.md#fixed-charge-map-test) gives exactly the full untwisted signatures $(x,x)$ for $x=0,1,2$ at the displayed grades. The same list after the [additional map reductions](OCTIC_SEVEN.md#which-sheaves-occur) holds at $r=7,n=10$ on X8, which we use as a check. For proper subsupports the strict bound is $4<ka(r-a)$ for each $0<a<r$. The unit and graph presentations are as in [the preceding calculation](PAIR_PROJECTION.md#two-types-of-sheaf).

For $x=2$ intersect the CM hull with the unit of the determinant surface and take the hull of the sum. One obtains an intersection ideal of a degree-two CM curve $R$ and the dual of the ideal of a degree-two CM curve $U$. For the actual sheaf the intersection uses $A=I_W\subset I_R$, of colength $\ell$ in $I_R$, and the pole image is $Q\subset Q_0=\omega_U(-r)$ of colength $t$. Thus
$$
 \ell+t+(\chi(\mathcal O_R)+P(2))+(\chi(\mathcal O_U)+P(2))=c.
$$
In particular the possibilities on X5 are a smooth conic, or at intrinsic loss one two disjoint lines. On X6 they are a smooth elliptic residual, or at intrinsic loss one a graph conic. These are the [degree-two ideal cases](CALCULATION.md#small-curve-ideals-flag-i). On X8 the extremal curves are complete intersections of two linear forms, including the split members. They have no marks here. If $t=1$, $U$ is smooth and $Q=Q_0(-D)$ for a single point $D$.

The [arrow construction](PAIR_PROJECTION.md#recovering-the-presentation) gives $B_D\to A$ with
$$
 B_D=R\mathcal Hom_X([\mathcal O_X\to\mathcal O_U(D)],\mathcal O_X)(-r).
$$
At $D=0$ the complex inside the dual is $I_U$. The same boundary map to $\mathcal O_X(-r)[2]$ identifies $Q\hookrightarrow Q_0$, also for a split pencil by complete intersection duality. A nonzero equation gives a pure sheaf by inclusion in the dual surface ideal. For a competing CM description of the hull, the vanishing below gives
$\operatorname{Hom}(I_{R'},F^{**})=\operatorname{Hom}(I_{R'},I_R)$,
where the hull is on the surface. This last Hom consists of scalars when $R'=R$ and vanishes for other CM curves of degree at most two, by extension to the determinant and purity. This excludes a graph description of a degree-two pair. There is no section in the hull since the pole term has no section, by $2P(x)<rx$ for $x=1,2$, and the intersection is proper. The two curves, the finite intersection and the image are therefore recovered as before.

### The degree-two tensor and weights

For the degree-two presentation,
$$
 H^{>0}(A\otimes I_U(r))=0 .
$$
Here are details of the [relation bundle argument](CHARGED_PAIRS.md#tensor-restriction-on-x5-and-x6). The CM ideals are locally of projective dimension one, so the tensor has no negative derived term. In the unmarked case on X5 choose the conic ideal as the presented factor when the other curve is two lines. Its generating degrees are $1,1,2$ and relations have degrees at most five. On X6 the elliptic residual uses $1,1,4$ and the graph conic uses generators of degrees at most two. Their relations have degrees at most six. On X8 use $1,1$ with the one relation of degree two. Restriction from the ambient space to the other curve is onto in the generator twists $r-g$, including two disjoint lines in positive twists. The restrictions of the relations have vanishing first cohomology on the other curve since the twists are at least zero on X5, one on X6 and five on X8. For a pencil use $\omega_U=\mathcal O_U(2)$, including the reducible case. The relation bundle on $X$ has zero second cohomology in twist $r$ by restriction to the presented curve. This proves the tensor assertion. A single mark on the first ideal is separated by the products of the generators of both ideals, in total degree at most four on X5 or eight on X6. The discarded Tor over the mark is finite.

For the uniqueness test with a degree-one or degree-two CM ideal only the vanishing of $\operatorname{Ext}^1(I_{R'},B_D)$ is required. For $B_0$ this follows from $H^2(I_{R'}\otimes I_U(r))=0$. In the same presentation of $I_U$ it suffices that $H^1(\mathcal O_{R'}(r-g))=0$ at generator degrees $g$ and that the relation bundle have zero third cohomology. Both hold in these ranges, also for a graph $R'$. Passing from $B_0$ to $B_D$ preserves the stated vanishing by the finite quotient triangle.

For the local weight the diagonal objects are simple. The unmarked curves are rigid or form the smooth four-dimensional pencil space. With $t=1$ the conic divisor moves on a smooth rational curve. On a rigid elliptic residual the sheaf $\mathcal O_U(D)$ moves in $\operatorname{Pic}^1(U)$, with unique projective section. Indeed the normal bundle has no sections by rigidity, the one tangent from $H^1(\mathcal O_U)$ is realized and $H^1(\mathcal O_U(D))=0$. Thus the map to the unit lifts as in the graph case, and the divisor space is smooth of dimension one and Euler number zero. These facts justify use of the [same local projective formula](PAIR_PROJECTION.md#local-weights-at-fixed-charge). The width is $m-n-2r$.

## Point evaluations at the new lengths

A missed functional on the point scheme $Z$ gives the [perfect multiplication quotient](PAIR_PROJECTION.md#a-bound-on-missed-point-evaluations) $Y\subset Z$. Multiplying by an equation of degree $v$ gives a functional on the residual killing degree $r-v$. It is nonzero if and only if the equation does not vanish on $Y$. The residual length is the length of $Y$ minus the length of the intersection. We show that the functional is accounted for by one graph or by one of the degree-two curves at its allowable loss.

### The ordinary bound on X5

First, for ordinary coordinates and $a\ge3$, a perfect quotient killing degree $a$ of length at most $2a+2$ lies on a line or a plane conic. We already know the [line bound](PAIR_PROJECTION.md#ordinary-coordinates) through $2a+1$. If the span has dimension at least three, a hyperplane through a length-three subscheme has a nonempty residual of length at most $2a-1$, hence on a line and of length at least $a+1$. Take a hyperplane through that line and an additional unit of length of the scheme, working inside the span. This leaves at most $a$, impossible. The additional unit can be taken by extending a subscheme of length $a+1$ on the line to length $a+2$, which adds at most one dimension to the span. In the plane a line through at least three gives a collinear residual, so the product of the two equations suffices. If there is no such line, take a conic through a length-five subscheme. Its residual, if nonempty, has length at most $2a-3$, so is collinear of length at least $a$, again impossible.

Now take $a=r\ge5$ on X5 and allow $2r+3$. Suppose a noncollinear $Y$ meets a line $L$ in length at least $r+1$. Then $L$ lies on X5. For every linear form $h$ vanishing on $L$, the residual, when nonempty, has length between $r+1$ and $r+2$. It lies on a line on X5 by the bound in degree $r-1$. The nonzero $h\lambda$ are all supported scheme-theoretically on the same line $M$ since the vector space of forms cannot be a finite union of proper linear subspaces. Thus $I_L I_M$ kills the perfect quotient.

* Distinct lines are disjoint on the generic quintic. Forms in degree $r$ restrict independently to them, so each nonempty part requires at least $r+2$ values. Two parts are impossible.
* If $L=M$, the image of $I_L$ in $\mathcal O_Y$ has length at most $r+2$ and is a quotient of the conormal. The full $\mathcal O_L(r+1)^2$ is reached by sections of $I_L(r)$ since $H^1(\mathcal O_L(r-5))=0$. These sections give all values on the quotient, by applying interpolation to the cyclic submodule of each generator. The functional annihilates this whole ideal, contrary to perfection unless $Y\subset L$.

This excludes any such long line for a noncollinear $Y$. If the span has dimension at least three, a hyperplane through length three leaves at most $2r$. The bound just proved puts the residual on a line or conic. A line is excluded. A noncollinear residual has length at least $2r$ and a hyperplane through its plane would leave at most three, impossible. In the plane a line through three is likewise excluded. In that case a noncollinear residual on a conic would leave at most three under a cut by the conic, which is too short in degree $r-2$.

Finally choose a plane conic through length five. Any nonempty residual has length at most $2r-2$, so is on a line or conic at degree $r-2$. A line would have length at least $r$. A noncollinear residual has length at least $2r-2$, so its conic leaves at most five on $Y$. That length is too short for $r>5$, and for $r=5$ the residual of this last cut would have to be collinear in degree three. Thus $Y$ lies on a conic. The conic is smooth, as a union or double line gives a collinear residual to a line. Its intersection length at least $2r+2>10$ forces it onto X5. The conic is unique by the intersection bound for two different smooth conics. We have also proved that the two disjoint lines at loss one supply no additional generic missed functional.

### The covers

Use $B$ for the algebra of the ordinary coordinates inside $\mathcal O_Y$, and $\lambda_j$ for the restriction of the functional after multiplying by $z^j$ in a finite affine chart, with $z$ of weight $w$. If $\lambda_0\ne0$, the [ordinary projection proof](PAIR_PROJECTION.md#ordinary-coordinates) still works since $n\le2r+1$ and $r+2+2(r-wj+1)>n$ for $0<j<k$. If the first nonzero component on X6 were $\lambda_2$, the block pairing would require length at least $3(r-2)>n$. The remaining possibility has $\lambda_0=0$, $\lambda_1\ne0$. Then $B$ is isotropic, so
$$
 r-w+2\le\operatorname{rank}(\lambda_1|_{B\times B})
 \le\dim B\le\lfloor n/2\rfloor=r-w+2 .
$$
Thus $B$ itself has the perfect pairing in degree $r-w$ and lies on a line. In all cases $Y$ lies on the full pencil over its projected line.

Use [duality on this pencil](PAIR_PROJECTION.md#the-pencil-over-a-line). On X6 the full pencil requires length $3(r-2)>n$. Besides the graph we can now have the elliptic residual, with minimum length $2r$. On X8 a full pencil needs $2r-4=n$, so the nonzero map of its ideal into $\omega_U(-r)$ with full generic support is an isomorphism. This includes a split pencil. Thus $Z=Y$ is a Cartier divisor in this case. If the map has generic support only on one component, the functional factors through that graph as before. The support of the perfect quotient distinguishes the two cases. In particular a full divisor on a split pencil meets either graph in length $r-2$, too short for a graph miss.

For the smooth conic or elliptic cases use the entire $Z\cap U$. The duality map $I_{Z\cap U/U}\to\omega_U(-r)$ determines a section up to scale, with divisor $D$ of length zero or one. The ambient restrictions span all sections of $\mathcal O_U(r)$. Different possible components are excluded by the length bound and the projected line, or by the conic argument on X5. The remaining schemes are exactly the graph cases, with the longer possible intersection on that graph.

## Longer graph markings

For graph ideals $I_L,I_U$ put $K=I_L/A$ of length $\ell\le b$. We need the same vanishing of higher cohomology of $A\otimes I_U(r)$ as in the [graph calculation](PAIR_PROJECTION.md#the-arrow-spaces), or a description of the exceptions. Away from an exception it suffices that $I_L(r-w)$ evaluate on $K$, by using the generators of $I_U$.

**X5.** Here $\ell\le r+1$. At twist $r-1\ge4$ the [ordinary degree-one calculation](CALCULATION.md#ordinary-degree-one-at-the-longer-length) shows that failure requires the full $r+1$ values on a different line $S$. In particular $t=0$. There is an exact sequence
$$
 0\longrightarrow I_{L\cup S}\longrightarrow A\longrightarrow
 \mathcal O_S(-r-1)\longrightarrow0.
$$
The unmarked tensor of $I_{L\cup S}$ with $I_U$ has no higher cohomology by the linear generators of $I_U$ and their relations through degree five restricted to the two disjoint lines. For $B_U$ the twisted dual of $I_U$, duality on $S$ gives
$$
 \operatorname{Ext}^2(A,B_U)
 \simeq\operatorname{Hom}(I_U,\mathcal O_S(-1))=0 .
$$
This uses disjointness or the positive conormal when $U=S$. Lower Ext groups also vanish by the sequence. Thus the extra possible failure for the single ideal introduces no auxiliary arrow for the tensor.

**X6.** Here $\ell\le r-1$, and $\ell\le5$ in rank seven. To evaluate $I_L(r-2)$ on $K$, the ordinary generators with multipliers of degree $r-3$ separate all their cyclic modules of length at most $r-2$ by the monomial bound. For the remaining length $r-1$, any missed functional nonzero on a cyclic module of a linear generator forces that module to be the whole quotient, supported on a graph by the [point bound](PAIR_PROJECTION.md#a-bound-on-missed-point-evaluations) at $r-3\ge5$. On the same graph the conormal $\mathcal O_L(r-1)^2$ is reached in this twist by the relation of weight six. On a different graph the projected lines are disjoint, and the ordinary linear generators span all linear forms on that line. Either restriction separates $r-1$ values. Finally the quotient by the ordinary generators is on the elliptic residual with twist $r-4$, which separates all $\ell<2(r-4)$ values by duality.

**X8.** Here $b=r-6$. First use the two ordinary generators of $I_U$ with $I_L(r-1)$. The latter evaluates on $K$ since degree $r-2$ separates the cyclic modules, and on the conjugate graph the remaining twist $r-5$ suffices. Modulo those two generators the target of the tensor evaluation is
$$
 K\otimes\mathcal O_{\bar U}(r-4).
$$
The ordinary generators of $I_L$ separate their contributions here with multipliers of degree $r-5$. Any quotient left after this step is on the conjugate graph $\bar L$ with twist $r-8$, which reaches length $r-7$. Thus the only possible failure needs the full $b$ values surviving, $t=0$, and $K$ a quotient of $\mathcal O_{\bar L}(-4)$ on a divisor of length $b$. Writing $P=L\cup\bar L$ for the pencil, we have
$$
 0\longrightarrow I_P\longrightarrow A\longrightarrow T\longrightarrow0,
 \qquad T=\mathcal O_{\bar L}(2-r).
$$
The unmarked tensor with $I_P$ has no higher cohomology by its two linear equations. As on X5, lower Ext groups vanish and
$$
 \operatorname{Ext}^2(A,B_U)
 =\operatorname{Ext}^2(T,B_U)
 =\operatorname{Hom}(I_U,\mathcal O_{\bar L}(-4)).
$$
This is zero unless $U=L$. Indeed the same graph as $\bar L$ has positive conormal, and other projected lines have contact of length at most one. For $U=L$ the image of $I_L$ on $\bar L$ is exactly $\mathcal O_{\bar L}(-4)$ by the four branch contacts. There is one projective auxiliary choice for each such divisor.

## Cancelling the auxiliary terms

The [finite image correspondence](PAIR_PROJECTION.md#finite-image) applies to the graph pairs and to degree-two pairs with a mark. The latter use smooth curves whenever a finite modification is possible. The needed $H^1(A(r))=0$ follows from the tensor evaluation bounds just given, or directly from the two displayed exceptional sequences and restriction to the corresponding unmarked curves. If the map $f:Q\to\mathcal O_W$ of a zero determinant has full generic image, the [inverse-image construction](PAIR_PROJECTION.md#generic-image) gives exactly the point auxiliary specified by the functional above. For a Cartier divisor on a pencil use the ideal isomorphism with $\omega_U(-r)$ and the constant section of $\mathcal O_U$ in the last pairing. The projective choice is unique since $h^0(\mathcal O_U)=1$. A disjoint pair of lines cannot share a component with a smooth conic. There is no budget for two disjoint pairs at this grade.

One case remains. On X8 two pencils with a shared component are the same pencil $P=L\cup\bar L$. A nonzero partial image of $f$ can be supported on $\bar L$ alone. It is precisely a nonzero map
$$
 \mathcal O_{\bar L}(2-r)\longrightarrow\mathcal O_{\bar L}(-4)
$$
up to scalar, so specifies a divisor of length $b=r-6$. The range on the right is the annihilator of the other component. Both choices of component are included by running over $L$.

Here is the identification of weights for this last correspondence. Dualize $I_P\subset I_L$ and twist to get
$$
 B_L\longrightarrow B_P\longrightarrow T[-1]\longrightarrow B_L[1].
$$
The positive zero-equation arrow is the composite $B_P\to T[-1]\to I_P$. The cone of the second arrow is the ideal $A$ in the exceptional sequence above, the inverse image of the specified subsheaf of $\mathcal O_{\bar L}(-4)$. The cone of the composite therefore has triangle
$$
 B_L[1]\longrightarrow E\longrightarrow A\longrightarrow B_L[2].
$$
The last arrow corresponds under the two Ext isomorphisms above to the canonical quotient $I_L\to\mathcal O_{\bar L}(-4)$. It is nonzero, so this is exactly the negative graph arrow. In particular the two local weights are those of the same simple complex. This argument also accounts for divisors meeting the contacts.

## Signed sum and checks

The unit and graph widths give the first two summands in the formula. The graph calculation now needs line markings through eleven, covered by the finite [ideal chart enumeration](line_ideals.py). For the degree-two pair the base integral on either side is $G$. At loss one on the first side the signed contribution is $H-G(e-2P(2))$, from the new CM curve or a point on the ideal, respectively. The smooth-curve ideal with one point is the blowup of $X$ along the curve. On the second side we get $H+2P(2)G$ from the new CM curve and the divisor on the original curve. Here $H=\binom N2$ on X5 and $H=C$ on X6. The projective sign changes at loss one. This gives $Z_1$ above.

The [verifier](verify.py) reads the ordinary degree-two rows at the same rank and divides by their respective projective widths with the common sign removed. If these values are $a_0,a_1$, it checks the new rows with $Z_0=a_0^2$ and $Z_1=2a_0a_1-ea_0^2$. It obtains the graph multiplicity from the rank-one trace and computes the point series separately. It also reproduces the [rank-seven X8 calculation](OCTIC_SEVEN.md#sum), where the split branch was evaluated by a separate local analysis. The multicover check gives zero for all 22 new rows.

The next grade requires marks on a pencil pair and further split-curve tests on X8. On X5 and on X6 in ranks nine and ten the degree-two pair needs two units of loss. On X6 in ranks seven and eight the map test already has other signatures at the next grade. The coverage files record those grades as open.
