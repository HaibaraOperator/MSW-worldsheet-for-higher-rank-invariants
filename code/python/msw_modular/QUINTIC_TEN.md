# Four units of loss at quintic degree ten

[Program](degree_ten.py) · [Contributions](../../../data/X5/modular/ten_factors.csv) · [Indices](../../../data/X5/modular/ten_candidates.csv) · [Shared equations](SHARED.md) · [Combined counts](RESTRICTED.md)

The conditional factor is $B_{10}(4)=-452993138850$. The following four extra polar values use one independent input. The other shared equations retain their own parameters. These rows have no multicover. Only the same fixed-polynomial incidence, the primitive MSW series and the local geometry below enter the calculation.

| Rank | $d$ | Grade | $q$ power | Signed width | $\Omega$ |
|---:|---:|---:|---:|---:|---:|
| 7 | 10 | 25 | $-10183/168$ | −256 | 119,220,777,305,600 |
| 8 | 10 | 30 | $-1117/12$ | 391 | −182,091,109,087,850 |
| 9 | 10 | 35 | $-9757/72$ | −566 | 263,589,687,324,100 |
| 10 | 10 | 40 | $-1135/6$ | −786 | 366,045,042,821,100 |

## Hypotheses

Use the [direct calculation](../fixed_msw/CALCULATION.md) on a generic smooth quintic. In addition to the hypotheses of the [degree-fifteen comparison](SCROLL.md) for the corresponding incidence charts, assume the following.

* The [classification in rank two at cost four](../fixed_msw/QUADRIC.md) applies to the CM ideals and extensions used below, including sheaves with reducible or multiple support. The stated pencils and the split line data are exhaustive, with the indicated deformation dimensions.
* At the new marked and coincident strata the [local calculation of the intrinsic weight](../fixed_msw/GRAPH_POINT.md#integrating-the-hyperplane-choices) extends across the singularities, including singular hyperplanes through a line. The deleted and restored pencils have the indicated sign, and the remaining lift of each defective evaluation contributes one extra ordinary fibre value with this sign. The equivalent decomposition by open strata below specifies the assumptions numerically.
* The independent incidence weight for the containing surface applies through loss four at ranks seven through ten. In particular the conditional sign of the two-column charts needs geometric verification. Arithmetic on the open strata alone does not prove this sign.

## Why the nonhyperplane case begins here

Put $e=e(X)=-200$ and $N=2875$. The CM curve has $p_a-1\ge P(10)-4=11$. Splitting by a nonconstant global function gives at most ten, so a nonhyperplane curve has spanning general cut. The [minimal equation bounds](../fixed_msw/bounds.py) without a quadric are $8,-4,-30,-75$ through the last necessary test. The two possible split bounds on a quadric are $P(x)+x+P(10-x)=11,9$ at $x=1,2$.

A semistable $F=I_{C/Q}(1)$ on a quadric $Q$ has neutral charge and cost at most $10+100/20-11=4$. At smaller cost only the unit is possible, and the map of the unit is linear. At cost four the section-free envelope from the rank-two calculation is
$$
 0\longrightarrow \mathcal O_X(-1)^3\longrightarrow A\longrightarrow F\longrightarrow0 .
$$
The three classes are a basis. The map $F\to\mathcal O_Q(1)$ defining the curve selects a quotient of the three-dimensional column space, by the extension description of the sections. Its kernel gives a pencil and
$$
 0\longrightarrow \mathcal O_X(-1)^2\longrightarrow A\longrightarrow I_C(1)\longrightarrow0 .
$$
Indeed pushing out by the quotient gives the pullback of $\mathcal O_X(1)\to\mathcal O_Q(1)$ along the embedding. With a line envelope $A$, projection of the pencil onto the three Koszul columns through the line gives the split family below. Its two columns have cokernel on the line kernel with unit term $\mathcal O_S(-1)$ and quotient $\mathcal O_{R'}(-4)$, using the Koszul homology of the line. The unstable equality $x=1$ gives the same form of the split family from a degree-nine hyperplane curve of maximal genus and a line. In both cases the full loss is used. All curves receiving an extra mark are on the hyperplane side.

## The point envelope

For $p\in X$ let $A_p$ be the kernel of the four linear forms through $p$ mapping onto $I_p(1)$. The pencil belongs to $\operatorname{Gr}(2,\bigwedge^2\mathbb C^4)$. Where it contains a nondegenerate form, evaluation drops rank only in codimension at least two. In projection from $p$ this is seen from the kernel lines of the finitely many degenerate members. A pencil entirely on the Pfaffian quadric has a common factor $H$ and a supporting three-space, hence is a flag of type $(1,3)$ in four variables. It drops rank along $H=0$ and is deleted. At a separated pencil the four quadratic generators are the products of two pairs of coordinates. At a double root a normal form gives $u^2,uv,v^2,uw+vt$. Neither type has three independent multiples of a single linear form. This separates the open pencil from the split curves.

The extension by two columns is recovered by the full extension space, since $H^0(A_p^\vee(-1))=H^2(A_p(1))=0$. The choice of point and pencil gives dimension $3+8=11$. For the deformation argument one uses $H^1(I_C(2))=0$ from this sequence and the framed calculation of the point envelope in [the rank-two analysis](../fixed_msw/QUADRIC.md#deformation-check). The signed open contribution is
$$
 -e\left(\binom62-4\cdot3\right)=-3e .
$$
The program checks the flag count independently by enumerating all alternating pencils in row echelon form over the fields of sizes two and three. Of 651 and 11011 pencils, respectively 105 and 520 lie on the Pfaffian. On the complex Grassmannian one can also count fixed pairs of coordinate wedges. Exactly three pairs use disjoint indices.

## The split lines

Write $D_{R'}=I_{R'/S}^{\vee}$ on a hyperplane surface $S$ through $R'$. The split curve gives
$$
 0\longrightarrow I_R\longrightarrow I_C(1)\longrightarrow T\longrightarrow0,\qquad
 T=D_{R'}(-1) .
$$
The multiples of the equation of $S$ by the three equations of $R$ are among the four quadrics, since $H^0(D_{R'})$ consists only of the unit. This determines $S$ uniquely. Conversely the nonzero pushout along $I_R\to\mathcal O_X$ gives an injection of $T$ in $\mathcal O_S(1)$ and hence the ideal. Here $\chi(T)=10-3=7$, using $T/\mathcal O_S(-1)=\mathcal O_{R'}(-4)$. The difference of forward and reverse dimensions is $\chi(T)-1=6$. The two-dimensional choice of hyperplanes through $R'$ and the projective arrow difference give odd parity.

For distinct lines the reverse space vanishes by the restriction of quadrics through $R'$ to $S\cap R$ or to the whole of $R$. Only one hyperplane contains both lines. There the zero pushouts are the binary linear forms on $R$, of projective Euler number two. The contribution is $-(3\cdot6-2)N(N-1)$. For the same line the conormal sequence
$$
 0\longrightarrow\mathcal O_R(-3)\longrightarrow\mathcal O_R(1)^2
 \longrightarrow I_{R/S}(2)|_R\longrightarrow0
$$
gives two reverse directions. The zero pushouts are now binary quartics. This gives $-3(6+2-5)N$. The sum of these two open calculations includes the line envelope only once.

## Hyperplane contribution and a second sum

The regular answer is $-(10-i)h_{1,0}[i]$ at loss $i$. The program checks losses zero through three against the existing table. To locate a failure use the primitive evaluation argument of [the scroll calculation](SCROLL.md#hyperplane-choices-and-the-missed-evaluations). A kernel $K$ of degree ten and cost at most four with $H^1(K)\ne0$ produces a nonsplit extension
$$
 0\to\mathcal O_S\to E\to K(-1)\to0 .
$$
The semistable ceiling for $E(-1)$ is four. The two positive split minima are four and six. In particular the evaluation uses the full cost. At semistable equality a line envelope is excluded since its generic module along the double surface is not killed by the linear equation. For a point envelope to be killed by $H$, the three columns vanish in the generic fibre of $A_p$ modulo $H$ in the two directions tangent to $H$. Equivalently the columns are the alternating relations $H\wedge u,H\wedge v,H\wedge w$ in a basis $H,u,v,w$ through $p$. This gives determinant $\mathcal O_S(1)$ for $E$ by the Koszul sequence away from $p$. Hence $K^{**}=\mathcal O_S(2)$. A length-four divisor then fails to evaluate precisely on a line, by the [four-point test](../fixed_msw/QUADRIC.md#ordinary-ideals-with-four-points).

The split at degree one instead gives
$$
 0\to I_{R'/S}(2)\to K\to\mathcal O_R(-2)\to0 .
$$
The hull at equal lines is $\mathcal O_S(2)$ with a length-four defect on the line. For distinct lines the quotient of the hull by $I_{R'/S}(2)$ is $\mathcal O_R(-1)$, giving one missed value at the mark on $R$. Thus the two extra signed integrals on the hyperplane side are
$$
 -3(4e-2N+5N),\qquad -2N(N-1).
$$
In the first term count a proper residual point and a line through it, replacing the points on contained lines by length-four divisors. Three is the Euler number of hyperplanes through that line. The second uses the unique hyperplane of the ordered skew pair.

For a check, the deleted values on each pair cancel the extra marked choices on contained lines. The reverse directions on equal lines and the proper collinear choices combine to give $-12e$. These are the boundary pencils, specified by a point on the threefold, a line through the point and a hyperplane through the line. The open point pencils complete this term to $-15e$. Thus the same sum has the short form
$$
 B_{10}(4)=-6 h_{1,0}[4]-15e-18N^2.
$$
The code independently checks each proposed index by an ordinary convolution with the point series and by the saved shared equations. Run `python degree_ten.py --dest rebuilt/X5`. The option `--ten` of [the shared reader](read_shared.py) acts only on X5 beginning at rank seven.
