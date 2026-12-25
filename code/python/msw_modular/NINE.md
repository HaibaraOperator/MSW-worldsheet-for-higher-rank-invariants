# Degree nine on X5 at loss three

[Guide](README.md) · [Calculation](degree_nine.py) · [Contributions](../../../data/X5/modular/nine_factors.csv) · [Four candidate indices](../../../data/X5/modular/nine_candidates.csv) · [Sign check](SUPPORT_SIGN.md)

The optional input `b_9_3` is $12\,396\,985\,924\,250$. The four rows depend on this **one** coordinate. They are conditional candidates, labelled `N9`. They use no GV/PT indices or formula for a change of stability.

| Rank | Degree | Grade | Power | Width | Candidate integer and rational index |
|---:|---:|---:|---:|---:|---:|
| 7 | 9 | 24 | $-51563/840$ | 260 | 2,187,069,215,305,000 |
| 8 | 9 | 29 | $-22637/240$ | 396 | 3,331,074,651,003,000 |
| 9 | 9 | 33 | $-5489/40$ | 572 | 4,811,552,273,671,000 |
| 10 | 9 | 37 | $-57407/300$ | 793 | −6,670,561,106,680,250 |

## Scope

We use the fixed surface incidence, the [ordinary ideal and local blowup calculation](../fixed_msw/GRAPH_POINT.md#integrating-the-hyperplane-choices), and the [shared-curve hypothesis](SHARED.md). Work on a general smooth quintic. The extra assumptions are the exhaustion by the families below, the indicated genericity of the small curves, and identification of the deformation and critical charts, including at singular plane sections and non-Cartier residuals. The arguments below explain these inputs. They are subject to mathematical review. Arithmetic checks of the strata do not certify them.

We assume the standard low-degree classification used in the [fixed calculation](../fixed_msw/CALCULATION.md). In particular the lines and conics are rigid, mutually disjoint, and a line misses the plane of any conic. The latter also follows by counting incidence conditions for a disjoint line and plane conic with incident spans. We use the following refinements in degrees up to four.

* A degree-four CM curve with $\chi\le1$ and a nontrivial linear span in a hyperplane is a plane quartic or an elliptic complete intersection of quadrics. Here and below the statement about the span means containment in a hyperplane of $\mathbb P^4$. A space rational quartic in a fixed $\mathbb P^3$ has at most 16 parameters by parametrization. Allowing the hyperplane adds four whereas restriction in degree five imposes 21 conditions. For the restriction one can use the smooth rational curve of bidegree $(1,3)$ on a quadric or the maximal regularity bound in this degree. A singular integral quartic in a three-space has arithmetic genus at most one unless planar. At genus one the two independent quadrics cut it out.
* Without the hyperplane requirement also allow a rational normal quartic or a disjoint line and plane cubic at $\chi=1$. We assume the small rational curves have no incident distinct components in the degrees used here. A nonreduced multiple of a rigid line or conic has conormal quotients of positive degree from the $(-1,-1)$ normal bundle and exceeds this Euler bound. The plane cubic is residual to a conic and the plane quartic to a line. The [residual plane argument](../fixed_msw/QUINTIC_FLAGS.md#quadric-and-primitive-tests) includes singular integral plane quartics.

## The genus threshold

Write $P_d=P(5,d)$ and $N=2875$, $C_2=609250$ for the two [ambient integrals](../fixed_msw/geometry.py). The threshold $P_9-3=8$ is the first possible nonhyperplane genus minus one by the [section gap](../fixed_msw/bounds.py). A nonhyperplane curve $Y$ here is CM with no marks and $\chi=-8$. A nonconstant function would split it with genus minus one at most $\max(P_x+P_{9-x})=7$. Hence the general hyperplane slice spans its three-space.

The slice imposes at least six conditions on quadrics. Indeed a line in this general hyperplane meets the quintic in at most five points, counted with scheme length. Choose a plane meeting the slice in maximal length $a$. If $a=3$ the residual spans. If $4\le a\le7$ the plane section spans its plane and has quadratic rank at least four, while the residual has linear rank at least two. If $a=8$ the plane rank is at least five, by taking a maximal line and its residual. The bounds add by the residual sequence. In the middle case a maximal collinear section alone is impossible since adjoining one residual point or tangent direction increases the length in a plane.

Consequently $h^0(\mathcal O_Y(2))\ge5+6>10=\chi(\mathcal O_Y(2))$. A section of $\omega_Y(-2)$ yields a CM subcurve with degree $t$ and $p_a-1\ge t$ by taking the annihilator and applying duality. The genus bounds leave $t=8,5$, both at equality. We count the degree-eight case first.

## A line and the degree-eight complete intersection

The degree-eight curve $D$ is maximal in a hyperplane $S$, residual to a conic $E$ on a quadric. In $S\simeq X\cap\mathbb P^3$ the two equations arise by writing the quintic as a combination of the plane and quadric of $E$. Thus $D$ is a $(2,4)$ complete intersection in the three-space. In particular $\omega_D=\mathcal O_D(2)$, so this case must be included. The quotient $I_D/I_Y$ is a degree-one pure sheaf of characteristic zero, hence $\mathcal O_L(-1)$. The hyperplane equation maps nontrivially. This recovers $Y=D\cup L$ with the cut point on $D$.

The pencil of $S$ through the conic has Euler number two. On $S$ there are five quadric coordinates through $E$. The cut point is off its plane and removes one. The resulting $\mathbb P^3$ bundle is four-dimensional with intrinsic contribution $8NC_2$.

For the tangent check lift $H\ell_i$ with $H$ the hyperplane and $\ell_i$ the three line equations, as in the [residual tangent calculation](../fixed_msw/QUINTIC_FLAGS.md#checking-infinitesimal-deformations). Here $H^1(I_Y(2))=0$ by the residual sequence and the complete intersection. On $S$ the first-order variations satisfy $\ell_i v_j-\ell_j v_i=Q w_{ij}$ for the unique quadric $Q$ through $D$. The alternating relation gives $\ell\wedge w=0$. The three independent linear forms are a regular sequence in the polynomial ring of the three-space, so $w_{ij}=\ell_i b_j-\ell_j b_i$ for constants $b_i$. Subtract the multiples $b_i Q$ and the previous lifting argument applies. This recovers the line and the hyperplane family. The hyperplane through $D$ is unique, and a second rigid line in $Y$ would lie in the hyperplane through $E$.

## A plane quintic and the residual pencil

For a plane quintic $A\subset Y$, let $F=(I_A/I_Y)(1)$. It is a pure degree-four module of characteristic one generated by two sections, independent since $Y$ is nonhyperplane. For a generic linear combination take its cyclic image and consider the remaining globally generated quotient. If the image has degree less than four the only possible split at this characteristic is one plus three, giving a line and a plane cubic. Indeed the minima of $\chi$ in degrees one through four are $1,1,0,-2$. In the split case the two factors have disjoint supports. The same disconnected case occurs for a degree-four cyclic image. The two scalar restrictions select a hyperplane through $A$ and the cubic and one through $A$ and the line. This is exactly the reducible quadric in the previous family. The hyperplanes must be distinct since the line misses the cubic plane. Count this case only once.

For a connected degree-four cyclic image, a rational quartic would give just one section. A genus-one quartic and one added point still give just one, by duality. The remaining support is a plane quartic $R$ residual to a rigid line in $\Pi$. Here $F$ is rank one torsion free on $R$ by purity. Since $h^0(F)\ge2$ there is a nonzero map to $\omega_R=\mathcal O_R(1)$ by duality. Its image is $I_{p/R}(1)$ by the length difference of one. There are exactly two sections, the pencil at $p$.

Write them as $m_1,m_2$ and use the presentation
$$
 0\to K\to\mathcal O_X^2\xrightarrow{(m_1,m_2)}F\to0,\qquad
 0\to\mathcal O_X(-1)\xrightarrow{\phi}K\to B\to0 .
$$
On the open locus of independent linear entries of $\phi$ the Koszul sequence gives $B=I_Y(1)$. Conversely the two equations of $A$ have exactly this relation. The restrictions of $\phi$ to $\Pi$ must be a scalar multiple of $(-m_2,m_1)$, because their relation is quadratic on an integral quartic. There are four additional normal coefficients. Thus $\mathbb P H^0(K(1))=\mathbb P^4$. When the scalar is nonzero the two planes meet just at $p$ and the curve is the union. When it is zero and the entries are independent the plane is repeated. The Euler numbers of these open choices per marked quartic are respectively one and zero. Dependence of the entries is a rank-one quadric $\mathbb P^1\times\mathbb P^1$, with Euler number four.
## Why the missing boundary is the rank-one quadric

For the hyperplane ideals use the [ordinary primitive extension with a finite defect](../fixed_msw/GRAPH_POINT.md#integrating-the-hyperplane-choices). The baseline after removing the point factor is $(7-i)h_{1,1}[1+i]$. We describe the extra intrinsic integral. After cancellation of presentations giving the same middle sheaf, the only possible reverse classes come from the failure of evaluation of the CM hull $J$ of degree nine and cost $c$ on a scheme of length at most $3-c$. Put $D=J(-1)$.

At costs at most two one has $\chi(D)=3-c$. The dual term $D^\vee(1)$ has degree one, and a section requires a rigid line at cost zero. At zero the hull is $I_{L/S}(2)$ before the twist by $-1$. At cost one there is no CM class. At cost two the degree-four curve cut by a section of $D$ has genus one. The dual ideal sequence gives $J$ generated by the unit twist and the lift of the constant on that curve. It has no one-point miss. The [primitive evaluation argument](../fixed_msw/bounds.py) gives the required first cohomology vanishing here.

At cost three $\chi(D)=0$. A section would cut out an arithmetic genus-zero degree-four curve in the hyperplane, excluded by the genericity assumptions. Suppose $H^1(J)\ne0$. By duality there is a nonsplit extension of $D$ by the unit on $S$, with middle term $V$ of rank two, degree four, $\chi=5$ and $h^0=1$. If semistable, $V^\vee(1)$ has slope three and at least four sections. No rank-one subsheaf of degree at most three has two sections. One checks on a general plane quintic by gonality four, since the negative twist has no sections. The wedge of four sections therefore has dimension at least five by the Plücker quadric. But the determinant is $D^\vee(2)$, of degree six. Its previous twist has no section, since the degree-one class has cost three. Restriction to a plane quintic and strict Clifford in degree six give at most three sections. In a strict split the unit must map nontrivially to the lower degree quotient by torsion freeness of $D$. A degree-zero quotient would split the extension. With degree one the numerical bound is attained, $8/5+12/5+3/5=8/5+3$. The kernel is the conic ideal twisted by one and injects into $D$, contradicting $h^0(D)=0$.

It remains to test $I_{L/S}(2)$ at length three. Two linear generators times linear forms separate every shorter scheme and every noncollinear triple. A missing functional is supported on a collinear triple $Z$. The linear restriction on the line has codimension one in its length-three algebra, with a perfect multiplication pairing against the missing functional. Thus the generator functionals are a constant pair up to common scale. In a basis with first functional nonzero and second zero, write the quintic on the hyperplane as $a f+b g$ with $a,b$ the line generators. The two relations require $b=f=0$ on $Z$. These are the equations of the residual plane quartic. Conversely choosing the plane in $S$ and this residual quartic, a point $p$ on it and a plane line through $p$ gives the triple by removing $p$ from the length-four divisor. The residual is taken by the ideal quotient, so the rule includes a tangent or repeated point.

In the previous presentation write a dependent column as $(0,H)$ after changing basis. Projection onto the first component gives the extension
$$
 0\to I_{R/S}\to B\to I_Z\to0,\qquad
 I_{R/S}=I_{L/S}^{\vee}(-1).
$$
Indeed the image condition on the first component is $m_1 a\in m_2\mathcal O_R$. It cuts precisely the residual triple in the divisor of $m_2$. The two projective-line choices are the hyperplane through $\Pi$ and the line of the pencil. This identifies the proposed boundary with the missing projective reverse classes in the fixed local integral.

## Deformation and signs

Here is a tangent argument for the uniform dimension sign used on the five choices in Euler number. One has $H^{>0}(K(1))=0$ since quadrics through $p$ are generated by the pencil times linear forms. The extension defining $B$ lifts uniquely up to scale by $\operatorname{Ext}^1(B,\mathcal O_X(-1))=\mathbb C$ and $\operatorname{Ext}^2=0$. The two maps from $K$ to the unit lift at first order. In fact the map
$$
 \operatorname{Ext}^1(K,\mathcal O_X^2)\to\operatorname{Ext}^1(K,F)
$$
is injective. Its source is two copies of $H^1(F)^*$ of dimension one each. The generator is nonzero generically on $R$ by CM duality, and mapping to $F$ multiplies by the two independent pencil sections there.

Thus one can study the quotient $F$ with its two sections. A linear form through the plane acts to first order through $\operatorname{Hom}(F,F(1))$. This space embeds in $\operatorname{Hom}(I_{p/R},\omega_R)$ of dimension three by duality. Ordinary plane linear forms already span three dimensions. Hence the two plane equations lift after linear corrections, even at a singular $p$. The determinant of a plane presentation recovers the moving quartic, which divides the quintic restriction. The residual line is rigid. Both sections lift, so $h^1(F)=1$ commutes with first-order base change. Relative duality recovers the map $F\to\omega_R$ up to scale, and its length-one quotient recovers $p$. The evaluation kernel is simple since a constant matrix preserving the relation of the moving pencil is scalar. These arguments give the proposed dimension three for the marked family and seven after the projective column. We assume this description at the critical germs as specified above.

For each line the Euler number of the marked quartic family is $-198$ by the [independent plane integral](QUINTIC_QUARTIC.md#input-geometry). It also follows from the blowup of $X$ along the line, with fibres of the residual plane projection taken over the planes through the line. The intrinsic contributions of the two families are therefore $8NC_2$ and $(-1)^7\,5N(-198)$. The relative projective support dimension is $V-3-1$, so passing to the convention with common sign $(-1)^{V-1}$ multiplies each extra intrinsic weight by $(-1)^3$. This gives
$$
 B_9(3)=4h_{1,1}[4]-8NC_2+5N(-198).
$$

The [program](degree_nine.py) checks the lower prefix, two conic integrals, the finite-field column counts, the unique signature, covers and the four answers both by direct convolution and by the shared polynomials. It also multiplies intrinsic contributions directly by the signed support width. Run `python degree_nine.py --dest rebuilt/X5` in this folder.
