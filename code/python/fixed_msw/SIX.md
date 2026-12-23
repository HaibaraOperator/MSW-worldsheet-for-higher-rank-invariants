# Six modifications in the middle sector of rank ten

[Coverage](COVERAGE.md) · [Calculation](CALCULATION.md) · [Block and dimension tests](six_marks.py) · [Verifier](verify.py)

This note extends [length five](CALCULATION.md#length-five-in-the-middle-sector-of-rank-ten) by one grade on the generic quintic and sextic. These are fixed-polynomial research calculations for independent review. There is no input curve series or change of stability. In particular the matrix comparison below concerns two sets of coordinates in the finite-quotient incidence and the zero-support locus that must be removed from it.

| Model | $r$ | $d$ | $i$ | $j$ | Power of $q$ | $\overline\Omega=\Omega$ |
|---|---:|---:|---:|---:|---:|---:|
| X5 | 10 | 25 | 6 | 62 | $-2003/12$ | 15,219,279,373,710,355,150 |
| X6 | 10 | 15 | 6 | 39 | $-411/4$ | 332,647,785,287,753,088 |

## Support and evaluation

Here $d=5k$, so the two primitive degrees agree. The [minimal-equation bounds](CALCULATION.md#stronger-bounds-for-a-minimal-equation) at least equation degrees $2,3,4,5,\ge6$ are $(68,64,65,48,9)$ on X5 and $(38,37,34,21,-2)$ on X6. The maxima are seven below $P(25)=75$ and $P(15)=45$. The only signatures are a full section, its complementary twist, and the zero-gain proper image and kernel. The stability, lifting and both primitive tests pass. Each ordinary degree-five entry separates every length-six scheme, including the weighted schemes on X6. The high multiples of the hyperplane equation have degree nine.

At the same loss on X8, [bounds.py](bounds.py) also permits a full signature with two positive degrees $(2,12)$ and proper signatures with positive residual degree. The primitive evaluations are insufficient there too. No entry for that case is inferred.

Use $L=m_1+P(d)-d$ and $V=m_{10}-10d+P(d)$. For intrinsic primitive CM cost $a$, set $l=L-a$, $U=V-a$ and $n=6-a$. At cost six the intrinsic primitive index enters with no further marks. At cost five the [one-mark test](CALCULATION.md#one-remaining-mark-on-a-primitive-cm-sheaf) applies. At cost three there are at most three marks on the [isolated smooth primitive charts](CALCULATION.md#neutral-primitive-reduction). There are no CM costs one or two. We justify cost four next. Cost zero requires the longer finite-quotient calculation.

## Cost four

We show that the nontrivial primitive CM modules $J$ at degree zero and this cost are isolated line bundles on smooth sections. This lets us use the regular evaluation argument with two marks. The following counts are relative to the space of equations of a hyperplane section $S$. Restriction of threefold equations onto each ambient hyperplane is surjective.

### X5

The [degree-five argument](CALCULATION.md#the-nonplanar-competitor-and-primitive-cost-four) gives $H^1(J)=0$ and exactly one section of $J^\vee(1)$, cutting out a nonplanar genus-two curve with constant functions. The same holds after exchanging $J$ and its surface dual. Hence $H^1(J(1))=0$. On a general integral plane cut $B$ of $S$, the degree-zero restriction of $J$ is nontrivial. Otherwise the unique section of $J(1)$ cuts a collinear scheme on $B$, since the three linear forms give all sections of $\mathcal O_B(1)$. The extra linear form then lifts to a plane through the whole curve by constancy of its functions. The restriction is invertible on a general cut since the singular locus of a general quintic threefold's hyperplane section is finite. Indeed its Gauss map is finite by ampleness of the pullback of a hyperplane.

By $\omega_B=\mathcal O_B(2)$ the nontriviality gives $H^1(J(2)|_B)=0$. All higher twists also vanish in degree one by degree. Applying this on both duals gives $H^1(J(t))=0$ for every $t$. Thus on the three-space the arithmetic Cohen–Macaulay presentation is determined by the positive-degree Hilbert function $1+5t(t-1)/2$ and regularity at most three. Its numerator is $z+2z^2-2z^3-z^4$. There is one generator in degree one, with no linear relation, and two more generators in degree two. A further generator in degree three would have only one allowed nonzero matrix entry, a linear form from the degree-four column. This would factor the integral determinant. Consequently the presentation is
$$
0\longrightarrow\mathcal O(-3)^2\oplus\mathcal O(-4)
\longrightarrow\mathcal O(-1)\oplus\mathcal O(-2)^2
\longrightarrow J\longrightarrow0.
$$
This gives $76-13-13+1=51$ parameters, including the common scalar correction. Adding four for the ambient hyperplane gives the full quintic equation dimension 55.

### X6

Here $\chi(J)=0$. Neither $J$ nor its surface dual has a section. A section after twisting by one would produce a degree-three genus-zero curve on $S$. We give the exclusion because projection to the ordinary plane can identify points.

* A triple cover of a line is the whole pencil and has the wrong genus. A double cover is residual to a graph. A further graph on the same line gives the whole pencil, and on a different coplanar line it is excluded by the skew-projection calculation for two graphs. This also excludes several distinct degree-one components. A structure supported on a single graph has characteristic greater than one by filtering by its ideal. The positive layers are quotients of positive symmetric powers of its conormal $\mathcal O(1)^2$.
* A conic graph and a graph line in the same projected plane have at most $3+5+2+5+3=18$ parameters. If their extra coordinates agree on length $b$ of the projected intersection, subtract $b$ parameters. This holds also for a tangency by restriction to the length-two cut. The equation imposes $13+7-b$ independent conditions. The coefficient of the weight-two variable adjusts the difference on that cut modulo the prescribed agreement. Ordinary sextics then extend the matching pair of restrictions. The dimension is insufficient.
* A birational image is an integral singular plane cubic with its normalization as the curve. There are at most $3+8+7=18$ parameters, counting the plane, singular cubic and weight-two section on the normalization. Ordinary sextics give 18 values. The extra coordinate separates the conductor defect, since otherwise the graph is still the plane cubic. Multiplying it by an ordinary quartic nonzero at the singularity supplies the nineteenth value. Again a general equation misses this family.

These possibilities exhaust the reduced and multiple supports by projected degree. Thus $J$ and $J^\vee$ and both twists by one have zero cohomology. The direct image to the ordinary plane is a rank-three bundle $E$ by depth and finiteness. Its twist $E(2)$ is generated since $H^1(E(1))=H^2(E)=0$. It has three sections and trivial determinant by the Hilbert polynomial $3t(t-1)/2$. So $E=\mathcal O(-2)^3$. The extra coordinate acts by a matrix of quadrics, with the monic sextic as characteristic polynomial. There are $9\cdot6-8=46$ parameters modulo conjugation. Three more choices for the hyperplane give the dimension 49 of the monic equation, with coefficient dimensions $6,15,28$.

### Deformations

In both counts the general matrix has smooth determinant surface. Matrix values at a point vary freely, the rank-at-most-one locus has codimension four, and generic smoothness applies on the rank-two locus. In the monic case the surface misses the vertex. Simplicity gives exactly the scalar stabilizer on the matrix charts modulo changes inducing the identity. In the quintic presentation there are no degree-zero homotopies from target to source. Thus nongeneric matrices sweep a locus of insufficient dimension after the indicated subtractions. If the main incidence dominates, generic smoothness gives a reduced zero-dimensional family after frame changes on the fixed general threefold.

These charts also see first-order deformations. The support lifts by the determinant. On X5 the cohomology vanishing lifts the generators and relations, as in [the degree-23 calculation](TWO.md#the-cost-two-modules). On X6 the direct image bundle is rigid, leaving just the coordinate matrix and the plane. On a smooth support the rank-one CM module is a line bundle. For two remaining modifications the two independent normal equations of the marked incidence therefore pass the [regular test](CALCULATION.md#local-sign-test-for-the-regular-marked-incidences) using the tested low section and high-row evaluations.

## The unit and six points

The primitive hull is the unit up to twist, and $a=0$. Fix its section $S=(f=0)$ in $X$. Choose a low section $\tau$ of degree five modulo $f$, giving $C=(f,\tau)$. There are $l$ low parameters. The high vector has $U$ parameters, with a value $A$ in degree five modulo $f$ and another entry $g$ in degree nine. Nonzero high vectors are projectivized. Locally the two equations on the finite module $Q$ generated by the unit image $u$ and the lift $a_0$ of the other generator are
$$
 f a_0=A u,\qquad \tau a_0=g u .
$$
Here and below harmless choices of signs and local trivializations have been made. The low and high choices describe the fixed-polynomial incidence as in [finite modifications](CALCULATION.md#finite-modifications). In particular $f$ is the unique containing hyperplane of $C$ and the full section is unique. The high vector gives the support equation up to scale, so its zero vector must be removed.

### Differential test

Let the submodule generated by $u$ be $\mathcal O_Z$ of length $z$. The quotient is a cyclic $\mathcal O_W$ of length $v=6-z$ on $C$. On the unit image the first relation varies freely using the degree-five coefficient modulo $f$ and changing the lift $a_0$ by multiples of $u$. Indeed these supply the quotient by $f\mathcal O_Z$ and its kernel. The second high entry supplies all other values on $Z$. On $W$ the second equation varies by the degree-five section. For the first equation use the [ambient transversality argument](CALCULATION.md#neutral-primitive-reduction) on the length-six configuration, then realize the motions by volume-preserving jets on $X$. The motions act on the whole module and give the prescribed motions on its quotient. All the indicated jets are available on the low quotient even if the full module has more generators.

Here are details at length six beyond the [previous list](CALCULATION.md#length-five-in-the-middle-sector-of-rank-ten). On the ordinary charts the ambient equation evaluates onto the length-six algebra. The largest possible standard weight is five, also on X6 after reduction by the monic equation. For generic smoothness on the strata we need only **cyclic** embedded schemes $W$. Their local algebra types are finite at these lengths.

* In embedding dimension two the new Hilbert functions are $(1,2,3)$, $(1,2,2,1)$ and $(1,2,1,1,1)$. The first is the cube of the maximal ideal. In the second the initial quadratic is $xy$ or $x^2$. The remaining cubic functional is given up to scale by its two values on $x^3,y^3$ or $xy^2,y^3$. Diagonal changes in the first case, and scaling and a shear in the second, leave only finitely many choices. A possible cubic correction to the quadratic is killed by a quadratic coordinate change unless the initial form is $x^2$ and $xy^2=0$. In that case $x^2$ is zero or a normalized multiple of $y^3$. In the stretched case choose $x^4\ne0$, subtract powers of $x$ from $y$ to give $xy=0$, and normalize $y^2$ to zero or $x^4$.
* In embedding dimension three the new functions are $(1,3,2)$ and $(1,3,1,1)$. In the first one has a pencil of symmetric ternary forms, with all cubes zero. If one form is invertible, use the self-adjoint operator given by the second form. Its Jordan lengths and eigenvalues determine the pair up to congruence. Indeed the primary spaces are orthogonal, and on each one a cyclic string of maximal length with nonzero extreme pairing splits off nondegenerately. Multiplying its generator by a unit polynomial normalizes the form on the string to the reverse identity. There are at most three eigenvalues up to projective change of pencil parameter. A common kernel reduces to a binary pencil. For an everywhere singular pencil without common kernel take a rank-two member $xy$. In the second form the $z^2$ coefficient vanishes, and at most one of $xz,yz$ can occur by the determinant identity. With $xz$ present, the $y^2$ coefficient vanishes and the span reduces to $xy,xz$. In the second Hilbert function choose $x^3\ne0$. Modify the other two generators to kill their products with $x$. Their remaining quadratic products are a symmetric binary form times $x^3$.
* For smaller embedding dimension use the spare normal coordinate for the volume correction. In dimension three the displayed ideals have a positive grading, with equal weights when all cubes vanish and weights $2,3,3$ in the second case. The grading field preserves the ideal. Its multiples have divergences given by the grading operator plus the positive sum of weights on the multiplier, an invertible operation on jets. Thus any divergence can be removed while fixing the ideal.

This gives smooth orbit strata for the embedded algebras and the necessary simultaneous translations and shears on the general hypersurface. Apply the regular deformation test. In units of the common incidence sign the only remaining local factor of the marked hull is
$$
 \Phi(Q)=1-\chi\left(\mathrm{MF}\left(\operatorname{tr}X_1[X_2,X_3]\right)\right)
$$
at its three commuting matrices, multiplied over distinct positions. We do not set this function equal to one on arbitrary length-six modules.

### Removing the zero support in the same incidence

Fix $C,W,Z$. Given the lift $a_0$ the extra data are a map $\theta:I_W\to\mathcal O_Z$, recording $h a_0=\theta(h)u$. Conversely these relations recover the finite quotient, as the pushout of the presentation of $\mathcal O_W$ by $I_W$. The high vector must have values $\theta(f),\theta(\tau)$ on $Z$. These are $2z$ independent equations on the high vector and $\theta$ together, by the differential test on the unit image. Consequently the completed vector space has dimension
$$
 U-2z+\dim\operatorname{Hom}(I_W,\mathcal O_Z).
$$
Here twists on finite schemes have been trivialized. Equivalently, on each support one can choose linear lifts of the degree-five coefficient to the ambient local ring. Changing lifts shifts $a_0$ and the other high entry without changing the incidence.

At zero high vector the map factors through $I_W/I_C$. For a nonzero such map write $I_{W'}$ for its kernel as a map from $I_W$ and $I_{Z'}/I_Z$ for its image. Thus $W'\subset C$, $Z'\subset Z$. Inverting the induced isomorphism gives a nonzero map $I_{Z'}\to\mathcal O_{W'}$ up to scalar. Conversely a nonzero map of this form gives $Z$ by its kernel and $W$ by its image. The quotient module is unchanged. It has the same two generators with the role of their submodule and quotient interchanged, and $v+z$ is preserved. This holds for projective classes, since inverse scalings give the same directions.

It follows that after summing over all the lengths and positions, the deleted loci can be integrated over the **same** $(C,W,Z)$ base using $\mathbb P\operatorname{Hom}(I_Z,\mathcal O_W)$. This is a reindexing of a closed locus with zero vector in the support coordinates. It does not involve stable objects at a different slope.

### The two rectangular blocks

For completeness the cancellation of the unknown point factors can be done in the full matrix space. At a common position write $W,Z$ also for the two cyclic modules. At distinct positions work blockwise or take a disjoint union of coordinate charts with origins translated apart. Write
$$
 h_+=\dim\operatorname{Hom}(W,Z),\quad
 h_-=\dim\operatorname{Hom}(Z,W),\quad
 B_+=zv-h_+,\quad B_-=zv-h_- .
$$
Use the latter two dimensions for changes of lifts of the vector-space splitting of the module. They are the dimensions of the images of the simultaneous commutator maps on the rectangular blocks. If several positions occur one may take local sums of these formulas with $zv$ replaced on both sides by the sum of products at matching positions.

With the diagonal matrices at the given modules, consider the two rectangular triples of off-diagonal entries in the point trace. The two spaces each have dimension $3zv$. Opposite rescaling leaves the trace invariant. Let $I_+, I_-$ be the integrals of the full Euler factor in the two projective directions, with the other block zero. Keep **all** diagonal variables in the germs. The [local identity for auxiliary variables](TWO.md#a-local-identity-for-auxiliary-variables) gives $I_+=I_-$ by equal dimensions. It is the same pullback of a single polynomial to the common exceptional bundle. Noncommuting triples give zero vanishing-cycle factor. On the split module circle localization gives $\Phi_0=\Phi(W)\Phi(Z)$.

We spell out the passage to the two vector spaces in the preceding paragraph.

1. In the positive block, a commuting triangular triple with fixed diagonal amounts to an extension of $W$ by $Z$ with a choice of splitting of the underlying vector space. Changing that splitting adds $B_+$ free entries. The integral on the projective nonzero extension classes is $I_+-B_+\Phi_0$, since the nonzero class fibres are affine and the projective class of the changes of splitting has Euler number $B_+$.
2. Every class is obtained by a map from $I_W$, by lifting the generator of $W$ to the extension. The kernel consists of restrictions from $\mathcal O_X$, of dimension $z-h_+$. Every class still occurs after imposing the two high equations. The lift can be adjusted by $Z$, providing multiples of $f$ for the first equation, and both remaining evaluations are onto. Thus the completed projective incidence contributes
$$
 (U-z-h_+)\Phi_0+I_+-B_+\Phi_0 .
$$
3. The reindexed deletion has no high parameters. Repeating the same linear count for the negative block gives
$$
 (v-h_-)\Phi_0+I_--B_-\Phi_0 .
$$

Subtracting leaves exactly $(U-z-v)\Phi_0$. With an empty block use zero for both projective integrals. This comparison uses only linear choices in the marked chart, with a projective zero-support subspace subtracted. In particular it does not require classifying noncyclic length-six point modules or postulating a constant Behrend function for them.

### Integration and checks

For each $W$ the low sections have Euler number $l-v$. Its factor $\Phi(W)$ in the primitive incidence is the same one as here, by the same variation of $S$. The remaining $\Phi(Z)$ integrates to $p_z$ on the ordinary point Hilbert scheme by the monomial calculation of [Behrend and Fantechi](https://arxiv.org/abs/math/0512556), with the point-frame sign removed. At separate positions the product follows either by localization on the off-diagonal blocks or by the product rule for Milnor fibres. Thus the weighted count gives precisely the primitive point terms after convolution.

Including the higher CM costs above and restoring signs gives
$$
\overline\Omega=(-1)^{V+L-2}(V-6)
 \sum_{c=0}^{6}p_{6-c}(L-c)h_{1,0}[c] .
$$
Here $(V,L)=(700,55)$ on X5 and $(430,34)$ on X6. The verifier divides by the signed support dimension and applies the inverse point series to recover the primitive term. [six_marks.py](six_marks.py) also checks the two resolution dimensions and tests all 252 ordered pairs of nonempty monomial quotients with total length at most six. For each it builds the commutator and change-of-frame matrices in both directions. The finite computations test the algebra and multiplicities. The argument for unrestricted modules uses the entire rectangular spaces, independently of this finite sample.

## Three more coefficients at loss five on X6

In degree 12 the [stronger cubic test](CALCULATION.md#genus-test-on-both-pieces) also permits $i=5$ at ranks eight through ten. To reach $p_a-1\ge 25$ the cubic ideal would have $E\le 1$. The full list `profiles(3,3,3,1,no_section=False)` is empty. The resulting off-hyperplane gap is six, also sufficient on the complementary side in rank eight. The other complementary degrees are 15 and 18. The degree-four and higher equations separate length five on X6, since the maximal standard weight is four. The [five-point proof](CALCULATION.md#length-five-in-the-middle-sector-of-rank-ten) and all the same lift and incidence tests therefore apply with $d=12$.

| $r$ | $j$ | Power of $q$ | $\overline\Omega=\Omega$ |
|---:|---:|---:|---:|
| 8 | 26 | $-52$ | −10,479,794,506,480,332 |
| 9 | 31 | $-1805/24$ | −15,399,885,824,076,732 |
| 10 | 37 | $-1051/10$ | 21,648,401,797,424,160 |
