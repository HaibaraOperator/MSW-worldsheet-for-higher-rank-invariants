# Neutral rank four on the sextic and octic

[Guide](../../../README.md) · [Coverage](COVERAGE.md) · [Conventions](CALCULATION.md) · [Generator](low_rank.py) · [Checks](verify.py)

This note gives two further polar terms at $d=0$, using the fixed polynomial for each charge. It extends the [cubic matrix calculation](CUBIC.md) to two generators with quadratic relations. No known curve-invariant coefficients or change of stability enter. As with the other local calculations, the geometric arguments need independent review.

| Threefold | $r$ | Grade $j$ | Power of $q$ | $\chi$ | $\overline\Omega$ | Multicover | $\Omega$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| X6 | 4 | 6 | $-9$ | 40 | $-10705706853005/4$ | $11/4$ | −2,676,426,713,254 |
| X8 | 4 | 4 | $-26/3$ | 32 | $-18432206693/2$ | $-5/2$ | −9,216,103,344 |

Put $n=2k$ where $k=H^3$, $s=m_2$ and $V=m_4$. In table order $(n,s,V)$ is $(6,11,46)$ and $(4,10,36)$. Let $p_n$ be the Euler number of the length-$n$ point scheme, $Q_2(s)$ the connected rational term for two-by-two matrices on $s$ arrows and $N$ the number of graph lines on X6. The formula is
$$
 \boxed{\displaystyle
 \overline\Omega_{4,0}[n]=-(V-n)p_n+Q_2(s)-36(V-6k)-\mathbf1_{k=3}(V-10)N^2 .}
$$
Here $p_n$ is $66854726082$ and $288003190$ respectively. The check in [verify.py](verify.py) uses the inverse point product, $4N^2=h_{1,1}[1]^2$ on X6 and the independent closed expression for $Q_2$ below.

## The possible hulls

Let $F$ denote the Cohen–Macaulay (CM) hull. A unit section of $F$ or of its surface dual forces the ordinary surface unit by slope and depth. Otherwise the [plane projection](CALCULATION.md#filtered-projection-for-small-ranks) gives exactly
$$
 (2,-2(1+jw+a)),\qquad 0\le j<k,\quad a=0,1
$$
in the indicated order, with zero unused allowance. Here $w$ is the extra coordinate weight. All terms are sums of line bundles by zero discriminant, and the plane filtration splits. There is no finite defect. Write $G=F(1)$. We have slope $-1$, $\chi(G)=2s$ and
$$
 h^0(G)=2,\qquad h^0(G(1))=8,\qquad h^0(G(2))=2s-2.
$$

Suppose first that a linear relation holds on the two sections. Its two entries must be independent, since a section supported on a hyperplane would have slope $-1/2$. The relation gives a nonzero map $I_U\to F$ from the ideal of the pencil $U$ cut by those entries, using its Koszul resolution. Its image has full surface rank since $-a/2-1/a>-2$ at $a=1,2,3$. The [two-ideal calculation](CALCULATION.md#separating-the-two-cases) gives equal degrees $x\le k$ with $4x-2P(x)\le2k$. The options are $x=k$ on both covers and $x=1$ on X6. All attain equality. At degree $k$ the maximal curves are precisely the pencils, and the first one is $U$. At degree one both are graph lines. The strict proper-subsupport bound follows again from $a(4-a)>2$ since the pole degree is at most $k$. No ordinary section survives since $2P(b)<4b$ through $b=k$.

If no linear relation holds, there are at least two quadratic relations. Any two independent ones have nonzero determinant. Otherwise they factor with a common primitive column of degree at most one, since there is no ambient relation in weight four on the threefold. For a linear primitive column its independent linear multiples would force the column itself to give a relation by purity. For a constant column the quadratic entries annihilate a nonzero section, whose surface degree can be at most one by independence of those quadratics. This is excluded as above. We thus get a presentation mapping to the image of the sections,
$$
 0\longrightarrow \mathcal O_X(-2)^2\xrightarrow{A}\mathcal O_X^2
       \longrightarrow G_A\longrightarrow0 .
$$

### Stability of the quadratic presentations

The sheaf $G_A$ is CM of slope $-1$. Its transpose presentation has cokernel the surface dual twisted by two. This duality takes slope $\mu$ to $-2-\mu$, as follows from the character of the first Ext on the threefold. To check a saturated subobject and its pure quotient, take the quotient when it has surface degree one or two. Otherwise use the twisted dual of the subobject. It is a quotient of the transpose in codimension one on the surface, since the original pure quotient is CM there. In both tests the sheaf of smaller surface degree is generated at least off a finite set.

An object generated off a finite set on a hyperplane has slope at least $-1/2$. In degree two it has slope at least $-1$ by taking a full section into its hull, or two sections if it is generically rank two on a hyperplane. In the latter case two independent sections give two units in codimension one and the bound is strict. Equality in the former case gives the unit on a quadric by depth, since no curve degree is left. A saturated subsheaf of a CM surface sheaf with pure quotient is CM, so the dual argument identifies that subsheaf itself when equality holds. Consequently $G_A$ is slope semistable. At equality in degree two the quotient receives a full section, so is already the quadric unit, with its required characteristic $s$. This proves semistability for the polynomial too.

The image of $G_A$ in $G$ therefore has slope at least $-1$, and at most $-1$ by the slope test on $G$. A proper lower surface rank would require precisely the equality case, with image the quadric unit. This has only one independent section, a contradiction. At full rank the map is injective by purity and equality of the Hilbert polynomial makes it an isomorphism.

Each proper equal-polynomial quotient splits off a square diagonal block of size one in the presentation, by lifting the constant row mapping onto its unit generator. Conversely triangular matrices give those flags. As in the [cubic stack](CUBIC.md#nonzero-determinants-and-the-matrix-logarithm), frames and relations lift in families by the line bundle vanishings, so deformations and flags are computed in the matrix presentation. The stable dimension is
$$
 B=4s-7=37,\ 33
$$
respectively, with negative sign. The fixed stack logarithm [computed by flags](fixed_quiver.py) is
$$
 Q_2(s)=\frac{s}{4}-\frac{s(s-1)^2}{2}.
$$
To check the formula, for a formal affine-line class $q$ the unframed semistable polynomial before dividing by the two basis groups is
$$
 A_2=q^{4s}-2(q+1)q^{2s}+(q+1)^2q^s-q^2 .
$$
Indeed remove nonzero common kernels and deficient images by the two subspace inversions. With $S_a=(-q^{1/2})^{(2-s)a^2}A_a/|\mathrm{GL}_a|^2$ and $A_1=q^s-1$, the negative simple residue of $S_2-S_1^2/2$ gives the displayed expression. The multicover is $(-1)^{s-1}s/4$ by the rank-two unit. The lattice check finds no further contribution.

A semistable zero-determinant matrix factors as a column times a row of independent linear entries in each. Indeed there is no weighted relation of degree four, and a constant factor would violate the subspace test. Conversely all such products are stable as representations. Their parameter space is the product of two Grassmannians of pencils, with Euler number $6^2$. This deletion adds $36$ to the signed matrix term and changes no smaller flag term.

## Two pencils

On the first pencil write the generators as $u,v$ and on the second as $x,y$. For the ideals $I_U,I_T$, tensor the resolution of the second by $I_U(4)$. The left and middle terms are $I_U(2)$ and $I_U(3)^2$. Thus
$$
 h^0(I_U\otimes I_T(4))=2(2s-4)-7=V-6k+1=:M,\qquad h^1=1.
$$
The one-dimensional group comes from $H^1(\mathcal O_U(2))$, since $\omega_U=\mathcal O_U(2)$. There is no higher cohomology. The tensors are represented by four quadratic coefficients with the two Koszul changes of lift. On the diagonal the kernel of multiplication is $\mathcal O_U(2)$ by the two-generator resolution. Its section dimension is $b=s-7$, equal to four on X6 and three on X8. Off the diagonal no component is shared, since the projected lines differ. Hence the Euler number of the nonzero-determinant projective tensors is $36M-6b$.

For clarity on uniqueness, the two linear sections in the twist $G$ come just from the ideal of the first pencil. The pole quotient after twisting is $\mathcal O_T(-1)$. The unique linear relation between the sections is their Koszul relation. Thus the first pencil and its map are recovered, and the cone recovers the second ideal and the tensor up to scalar. This works on the diagonal too. Graph pairs below have a graph as the common projected base with the same linear pencil, but their intersection with the unit has degree one. To distinguish the two, use the recovered arrow from $I_U$ and its identification with the unit at the generic points. The CM intersection is intrinsic to this identification. For a graph pair the linear sections through the graph give exactly this restricted arrow by the linear entries of its ideal.

To calculate the sign, the tangent space to the sheaf moduli has dimension at most $B$. In the two-ideal triangle write $A=I_U$, $D=R\mathcal Hom_X(I_T,\mathcal O_X)(-4)$ and $F$ the cone of $D\to A$. We have $\dim\operatorname{Hom}(D,F)\le M-1+4$ by the four pencil motions. Also $\dim\operatorname{Ext}^1(A,F)\le4+1$ by the four motions of $U$ and the one-dimensional dual of the tensor first cohomology. These two bounds give $M+8=B$ by the triangle. The pencil ideal has just the four motions by lifting its two linear forms, also at a reducible pencil.

All these sheaves deform to the stable quadratic matrix family. In generators of degrees $0,0,1$ for $G$ use the three columns
$$
 \begin{pmatrix}
 -v & A_1 & A_2\\
 u & C_1 & C_2\\
 0 & x & y
 \end{pmatrix}
$$
for the tensor with the indicated four quadratic coefficients, up to choice of signs. This is the local [cone presentation](CALCULATION.md#the-family-with-two-curve-ideals) globally, since the two entries defining each pencil are global. Replace the lower-left zero by a parameter. The determinant stays generically nonzero, and the special fibre gives an injective square map, so the family is flat. At nonzero parameter cancel the scalar entry to get a two-by-two matrix of quadrics. Stability is open. Hence the ambient dimension is $B$, the tangent bound is attained and the sign is negative. The signed pencil term is $-(36M-6b)$.

## Graph pairs on X6

These occur only on X6. For distinct lines use skewness of their projections. The linear forms through one give all linear values on the other, so tensor restriction is onto and there are $V-10=36$ sections with no higher cohomology. The [two-ideal calculation](CALCULATION.md#the-family-with-two-curve-ideals) gives the smooth projective space of dimension 35.

On the repeated graph $L$ its two linear entries and its graph equation have weights $(1,1,2)$. In twist four the ambient conormal sequence has relation of twist $-2$, giving a one-dimensional deficiency. There are $46-5-2\cdot4-3=30$ quartics double along the graph and the tensor kernel is $\mathcal O_L(6)$ with seven sections. Thus the tensor space has dimension 37 and one first cohomology. Every tensor comes from products of the three generators. For the image, the double quartics are ambient products since the conormal relation has no section. For the kernel, the three skew products give the complementary normal coefficients of the sextic times forms in degrees two, one and one. These span all seven sextic values by rigidity of the graph, since this is exactly the differential of restriction to a moving graph. As for the [repeated line in rank three](CUBIC.md#the-sign-on-the-repeated-line), the tangent bound is $37-1+1=37$.

Here is a uniform smoothing that also applies to the next point calculation. Put $x=(u,v,f)^t$ with weights $a=(1,1,2)$. Let $B(x)$ be the skew Koszul matrix, and take $M_{ij}$ of weight $4-a_i-a_j$. Then
$$
 B(x)+\tau M:\bigoplus_i\mathcal O_X(a_i-4)\longrightarrow
                 \bigoplus_i\mathcal O_X(-a_i),\qquad
 \det(B+\tau M)=\tau x^t Mx+O(\tau^2).
$$
For $M_{33}\ne0$ the nonzero fibres after twisting by one cancel the scalar entry to give the quadratic matrix presentation. At a graph use the [lattice of the repeated-line calculation](CUBIC.md#the-sign-on-the-repeated-line) before twisting. It is generated inside the localization by the scaled target and the kernel of $x^t$. The calculation is local after trivializing the line bundles. The same three relations there show flatness and identify the limit with the required tensor, including its determinant-kernel component. Thus a dense open set in the projectivized tensor space with nonzero determinant lies in the closure of the stable 37-dimensional chart. The nonvanishing of $M_{33}$ is possible by the square of the graph equation and is an open condition on representatives. Irreducibility then places the whole stratum in this closure. With the tangent bound this gives smoothness and the negative sign. The combined graph contribution is
$$
 -36N(N-1)-30N.
$$

## Points on a quartic support

The ordinary term is $-(V-n)p_n$ by the [surface-ideal argument](CALCULATION.md#the-surface-ideal-presentation) and the [length-six point test](SIX.md). We compute the excess over this term. Let $Z$ have length $n=2k$. The only jump is one lost value, precisely when the scheme lies in the intersection of two ordinary linear forms $u,v$ and one quadratic $f$. Here the final equation is taken on the pencil, so its space of sections has dimension $b$.

### The jump scheme

On X8 at length four all smaller lengths separate by weight four. The ordinary algebra on the scheme has dimension at least two by finiteness of the double cover. If its dimension is three, the sheet coordinate adds the fourth value, since otherwise the whole algebra would have dimension three. Thus at a miss the scheme is the full inverse image of a length-two scheme in the base, as detected by the two linear and one quadratic equations.

On X6 at length six every length five separates. In either case any missing functional on the algebra of $Z$ gives a perfect multiplication pairing by factoring out its annihilator. A proper quotient would contradict separation in smaller lengths. There is only one missing value since a quotient by a simple submodule already has full evaluation. Write $h_i$ for the rank of the values in weight at most $i$ on a common affine chart. The pairing implies $h_i+h_{4-i}\le n$.

For X6 the ordinary coordinates have span at least two and $h_3\ge4$. Indeed otherwise either the ordinary algebra already supplies four values, or in dimension three the sheet gives the fourth. In dimension two take $1,t$ as an ordinary basis. If the four entries $1,t,z,tz$ were dependent the sheet module over this ordinary algebra would not have full length six, since it is generated by $1,z,z^2$ over the base. Hence $h_1=2$. Also $h_2=3$, since the pairing gives the upper bound and $1,t,t^2,z$ cannot have span two. These statements give both linear equations and the quadratic relation on that line. In the X8 case $h_1=h_2=h_3=2$ follows by the same pairing and the ordinary growth argument.

These are scheme-theoretic tests on the rank-drop locus. The missing functional is unique up to scale and gives a perfect pairing over a local Artin base by reduction. For $i=1,2$ choose the indicated independent entries of weight at most $4-i$ on the special fibre. Their annihilator is free of the required rank $h_i$ and the independent entries of weight at most $i$ generate it. Thus all the ranks and the two linear equations and remaining quadratic relation persist in families. Conversely a scheme constrained by these equations loses a value by the restriction computation. For a regular intersection this is the Koszul calculation, and over a contained graph it is restriction to a divisor of degree six on a line. One can also use the smooth parameter construction below and check the rank on its dense regular open set.

Take a pencil and a projective quadratic on it. This parameter space has dimension $4+b-1$ and Euler number $6b$. On X8 its intersection always has length four. On X6 a quadratic with zero sheet coefficient is an ordinary quadratic on the projected line, also giving a regular intersection, of length six. A quadratic with nonzero sheet coefficient specifies a graph. Unless it is contained in $X$, it cuts the six points of the sextic equation on that graph. Over each of the $N$ contained graphs one must replace the single parameter point by the divisors $\mathbb P^6$ on the graph. This incidence is smooth of dimension seven. In fact the derivative of the restriction to the moving graph gives all seven values of a sextic, so imposes six independent conditions on any specified divisor. The regular part is dense since the exceptional fibres have dimension six. We have thus obtained a smooth, irreducible jump locus of dimension $d_0=4+b-1$ and Euler number
$$
 6b+\mathbf1_{k=3}\,6N.
$$

### The singular flags and their sign

The point chart is smooth here. The regular intersections are local complete intersections and a divisor on a graph is curvilinear. The last evaluation equation gives $3n-d_0$ transverse pairs by smoothness of its rank-drop scheme. The resulting singular flags form a projective bundle of dimension
$$
 d_0+V-n-(3n-d_0)=B-1.
$$
At a general flag the singular supports are the quartics in the square of $(u,v,f)$. They have zero derivative under motion of the points. On X6 their dimension is 30 by the graph calculation. On X8 they are ordinary quartics double at the two projected points, of dimension $35-8=27$. These are precisely the required kernel dimensions $V-n+1-(3n-d_0)$. In each case the space is generated by the quadratic products of the three entries with the available coefficient degrees. On X8 one may see this by restricting to the projected line first, where the quartic is a multiple of $f^2$, then treating the two first normal coefficients, which are multiples of $f$.

For a general such quartic $x^t Mx$, use the weighted skew matrix above with the additional column $Mx$ from $\mathcal O_X(-4)$. The relation is $(x,-\tau)^t$. At zero the entries $x$ form a regular sequence. Their Koszul cokernel is $I_Z$, and the additional column maps to the indicated quartic. Thus the limit is $I_{Z/P}$, with $P$ that quartic support. The Koszul relation and injectivity of the additional column in $I_Z$ give flatness as in the [cubic smoothing](CUBIC.md#the-ordinary-point-ideals). Generically $M_{33}\ne0$. On the nonzero fibres the extra column cancels by the relation, and after twisting by one the scalar entry of the skew deformation cancels as well. This deforms the ordinary flag to stable quadratic matrices of dimension $B$, without an ordinary section on untwisting.

The [one-missed-value argument](NEUTRAL.md#one-missed-value) gives the regular sign at all the singular flags. After splitting the transverse pairs in the reverse factor, the residual potential would have $B$ variables. It is constant on the approaching family of that dimension, hence vanishes in the germ. The closure contains the whole singular base by irreducibility. Circle localization on the pairs gives Milnor Euler number zero. The point excess therefore carries the negative sign throughout.

## Combining the terms

The negative point excess cancels $6b$ of the pencil deletion and $6N$ from the repeated-line correction on X6. The remaining matrix deletion $36$ cancels the extra tensor value for each ordered pencil pair in Euler number. In formulas,
$$
 36-(36M-6b)-6b=-36(V-6k),\qquad
 -36N(N-1)-30N-6N=-36N^2 .
$$
The remaining terms are the ordinary point integral and the connected matrix value. This is the claimed formula.
