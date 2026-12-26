# The middle degree on X8 at loss three

[Program](octic_middle.py) · [Previous loss](../fixed_msw/CALCULATION.md#the-middle-cubic-on-x8) · [Two orientations](CUBIC_LIFTS.md#geometric-scope) · [Result](../../../data/X8/modular/octic_middle.csv) · [Combined system](COMBINED.md)

The entry $(r,d,j)=(3,3,6)$ has exponent $-3/2$ and zero cover. The calculation is **conditional**. The boundary contribution in the last column is a separate assumption. Neither the determinant counts nor modularity uniquely select it.

| Two orientations | Including proper residual maps | Additional boundary | With proposed boundary |
|---:|---:|---:|---:|
| −77,525,097,162,240 | −77,523,760,985,088 | +485,399,808 | −77,523,275,585,280 |

All inputs here are geometric. The single equation reduces the rank-three family on X8 to [nine parameters without GV](../../../data/X8/modular/modular_form_r3_middle.csv), or [five after the optional GV substitution elsewhere](../../../data/X8/modular/modular_form_r3_middle_gv.csv). It adds a divisor term at $(6,0,26)$ and $(9,9,72)$. The corresponding primitive indices remain open.

## Section and dual section

Use the sign and finite defect conventions of [the earlier calculation](CUBIC_LIFTS.md). In the middle sector the two degrees agree. At loss $i$ let $a_i$ be the degree-three curve factor convolved with the point series, and $b_i$ the same convolution for the hyperplane overlap. Before any residual configurations the sum is $(13-i)(2a_i-b_i)$. The coefficient of the last term of the primitive overlap has width $3-i$, zero at $i=3$. We assume cancellation of the zero-width incidence including any jumps. At this loss $a_3=-6\,313\,618\,655\,104$ and $b_3=-4\,874\,727\,593\,984$. The [incidence file](../../../data/X8/modular/octic_middle_incidence.csv) checks the three earlier grades including the previous residual $-(88+32)\cdot29\,504$. The [curve calculations](OCTIC_THREE.md) give the factors without using any GV, PT or wall-crossing evaluation.

## Residual sheaves

Write $F$ for the CM hull and $F'=\mathcal Ext^1_X(F,\mathcal O_X(-2))$. When neither has a section, three of the six [projection profiles](../../../data/X8/modular/octic_middle_profiles.csv) survive. Two have no slack and exchange under twisted duality. One is the old profile with one unit left.

| Plane factors, as (rank, degree) | Allowance |
|---|---:|
| $(2,-1),(1,-1),(3,-13)$ | 0 |
| $(3,-2),(1,-4),(2,-9)$ | 0 |
| $(2,-1),(1,-1),(1,-4),(2,-9)$ | 1 |

For the third profile with a CM object, take the orientation in which the upper half has minimal discriminant. One half must be minimal since there is only one unit of loss. Passage to the dual can remove finite defects in the graded pieces. In this orientation, as in the first row, the upper bundle is $E=V\oplus\mathcal O(-1)$ with $V=\Omega^1_{\mathbb P^2}(1)$. The Euler sequence splits the adjacent extension. The ordinary fourth coordinate preserves $E$ after twisting. Let $A$ be its module on ordinary three-space and $\pi$ the double cover.

The sheet map from $E(-4)$ has full generic rank in the lower half. For smaller rank $b$, the saturation of the two pieces has degree at least $-2-5b$ and rank $3+b$, above slope $-5/2$. Thus $\pi^*A\subset F$. Both sides are CM, so the quotient is pure. Its degree is one. On a graph line $R$ its Euler characteristic is $10-14=-4$, giving $\mathcal O_R(-5)$. Dualizing gives

$$
 0\to F'\to\pi^*M\xrightarrow{\lambda}\mathcal O_R(1)\to0,
 \qquad M=\mathcal Ext^1_{\mathbb P^3}(A,\mathcal O(-2)).
$$

The plane pushforward of $M$ is $V\oplus\mathcal O$. Its unit has nonzero image $s$ on the projected line $L$. On the plane the kernel $K$ of the line quotient of $V\oplus\mathcal O$ is stable of degree $-2$. Indeed $H^0(K)=H^2(K(-2))=0$ by the Euler sequence, the nonzero unit and $H^1(\mathcal O_L(-1))=0$. These are the line and determinant tests for $K(1)$. Thus the dual has the second profile, excluding a new CM case with the self-dual third profile. The latter contributes one point quotient of the preceding hull.

For the slope test let $g,h$ be the generic ranks in the upper and lower pieces. The full sheet map gives $g\le h$. As in [the earlier calculation](../fixed_msw/CALCULATION.md#the-ordinary-cubic-module) strict inequality puts the slope below $-5/2$. At $g=h=1$ the maximal degrees are $-1,-4$ and the Euler characteristic is at most three, below $10/3$. At $g=h=2$ equality on the $F$ side requires the invariant $V$. Its pullback has characteristic eight, which still exceeds $20/3$ after a single point is lost. This case is excluded. On the kernel side the stability of $K$ gives the strict bound already at upper rank two. Consequently both orientations occur for a moving unit in $M$, while only the kernel occurs when the unit is invariant. We assume this filtered description exhausts the residual locus including singular supports.
## Framed CM systems

Fix $L=(x_2=x_3=0)$, and use $s,t$ as a basis on $L$ with $s$ the line image of the unit. Put $p=(s=0)$ on $L$ and $J=\langle x_2,x_3\rangle$. Shift the other generators by linear multiples of the unit. Their images can then be taken to be a constant vector times $t^2$. This vector is nonzero by surjectivity at $p$. The corresponding linear combination of alternating rows determines a line $[R_0]$ in their row space. The quadratic row $Q$ satisfies

$$
 s Q|_L + t^2 R_0|_L=0 .
$$

In particular $R_0$ vanishes at $p$. The choice of scale of the rows normalizes the coefficient of $t^2$. Below, proper means that the support determinant is nonzero as a polynomial. See the [framed systems](../../../data/X8/modular/octic_middle_frames.csv).

### Moving unit

Use the [resolution with two alternating rows](../fixed_msw/CALCULATION.md#the-determinant-integral). The unit and two linear generators give a pencil $T\subset\Lambda^2\mathbb C^{4*}$ of row forms together with the quadratic $Q$. Choose $p$ on $L$, then $[R_0]$ in the projective plane of forms vanishing at $p$, then the pencil containing this row, in $\mathbb P^4$. On fixing these choices, lifts of the required quadratic row are an affine space over $H^0(I_L\Omega^1(3))/(J\cdot T)$ of dimension $12-4=8$. For example for $s=x_0,t=x_1$ lift the rows $02,03,23$ by $-x_1(12),-x_1(13),0$ respectively. Here $ab$ means $x_a e_b-x_b e_a$. The total dimension is 15.

At torus fixed points the completed Euler number is $2\cdot3\cdot5=30$. For each coordinate pencil the determinant is affine linear in the lift. The proper locus contributes one exactly when the equation for a zero determinant has no solution. The displayed particular lifts have weights with a nonzero restriction on $L$ for $02$ and $03$. Their determinant monomials cannot be cancelled by lifts from $J$ when they give a tree, since the only remaining edge must join the last vertex to that tree. Equivalently one can count the fixed lifts using the weights of the row itself. The third choice $23$ has a zero lift. Thus the proper number is $2\cdot2\cdot3=12$.

### Invariant unit

Here a plane $H=(\ell=0)$ contains $L$ and annihilates the unit. Before cancellation, adjoining the ordinary coordinate action to the plane presentation gives

$$
 0\to\mathcal O(-3)\xrightarrow{(b,x)^t}
 \mathcal O(-1)\oplus\mathcal O(-2)^4
 \xrightarrow{\left(\begin{smallmatrix}\ell&Q\\0&T\end{smallmatrix}\right)}
 \mathcal O\oplus\mathcal O(-1)^3\to M\to0 .
$$

The vector $x$ is the four coordinates from the three Euler relations in the syzygy and the extra monic coordinate. The three independent rows of $T$ annihilate $x$. Modulo multiples of $\ell$ the top row has $Qx=0$ on $H$, and the lift determines $b$. Conversely, a proper minor gives a CM sheaf by the everywhere nonzero syzygy. The quotient by the unit projects to $V$ by the Euler presentation. The extension splits on the plane by $H^1(V^\vee)=0$.

Choose $p,H,[R_0]$ as above with $H$ in a pencil. The three-space $T$ containing $R_0$ varies in $\operatorname{Gr}(2,5)$. The difference of two solutions for $Q|_H$ is a section of $\Omega^1_{\mathbb P^3}(2)|_H$ times the equation of $L$ in $H$. These six dimensions are reduced by three from $J\cdot T$ restricted to $H$. Restriction of alternating rows to $H$ is injective. This leaves an affine three-space. The total dimension is 13.

The support test is now independent of $Q$. It is the plane factor times the quadratic minor of the three alternating rows. Coordinate rows give a nonzero minor exactly on spanning trees of four vertices. Each fixed edge lies in eight of the sixteen trees. Hence the proper count is $2\cdot2\cdot3\cdot8=96$ and the completed count $2\cdot2\cdot3\cdot10=120$. Each maximal minor is checked directly against the tree formula.
## A mark on the preceding hull

Use the same ordinary pencil $T$ as in the moving case, but with line quotient $\mathcal O_R$. Now $Q|_L=0$ after normalization, so $Q$ varies in a projective seven-space. A point quotient vanishing on $\pi^*A$ factors through the old line quotient. This contributes $2\cdot88$ before restoration. Otherwise, for the projected point $z$, choose a direction $v$ modulo $z$ in $\mathbb C^4$. It must satisfy $T(z)v=Q(z)v=0$. At a point of $R$, lifting the mark also imposes the components of $d(Qv)$ normal to $R$ after pullback, by the [local kernel presentation](GRAPH_MARK.md#linear-square-and-a-mark). The line relation $Qx=0$ makes the condition independent of the representative of $v$. The number of these extra equations is two away from the branch and one at a simple ramification. Choices of lift are affine if consistent.

On fixing $v$ there is a Grassmannian of two-spaces in the five-space annihilating $z\wedge v$. At coordinate points the latter omits just the edge $zv$. The two normal variables times the six edges span the space for $Q$ before subtracting $J\cdot T$. At a marked point omit the multiples of $zv$ required by evaluation and the derivative. The rank of the resulting determinant map equals the number of distinct monomials from the tree test. This rank is the Euler number of the proper part of the projective fibre. Summing it over three directions and ten pencils gives the [flag counts](../../../data/X8/modular/octic_middle_marks.csv). The calculation uses symmetries of the ordinary flags fibrewise.

| Locus on the double cover | Euler number | Proper | Completed |
|---|---:|---:|---:|
| Off the inverse image of $L$ | −296 | 154 | 210 |
| Conjugate graph away from $R$ | −2 | 174 | 240 |
| $R$ off the branch | −2 | 134 | 180 |
| Branch on $R$ | 4 | 154 | 210 |
| Mark factoring through the line quotient | 2 | 88 | 120 |

The two rational graphs meet in four points, so the complement has Euler number $e(X8)=-296$. The weighted sum is $-45\,408$ or $-61\,920$ per graph before applying the sign. These are Euler integrals, hence negative values are possible.

## Weights and scope

The [stratum table](../../../data/X8/modular/octic_middle_strata.csv) uses the odd signs of dimensions 17, 15 and 13 for the marked, moving and invariant cases. Extending those signs to singular supports, nontrivial stabilizer limits and branch contacts is an assumption. The boundary hypothesis is that the omitted determinant loci restore the difference between the proper and completed Euler sums, without double counting the two orientations. At the preceding loss this difference is $120-88=32$, independently recovered by the four types of incidence correction in the [earlier calculation](../fixed_msw/CALCULATION.md#combining-the-orientations). There is no such independent verification of the boundary at the new loss. In particular the weight of a collision between a mark and a missed equation could alter the prediction.

The final signed additions to the two orientations are $-29\,504(-45\,408+2\cdot12+96)$ for proper maps or $-29\,504(-61\,920+2\cdot30+120)$ including restoration. The constant part of the remaining modular pivot changes in each specialized family. The independent solve through grade 1,000 checks the algebra of substitution only.

Run in `code/python/msw_modular`. The final line omits this one prediction in both systems.

```sh
python -B octic_middle.py
python -B read_cubic_lifts.py X8 --mode middle --check-and-export-form basis/X8
python -B read_cubic_lifts.py X8 --mode middle_gv --check-and-export-form basis/X8
python -B low/check_lifts.py
python -B combined.py --k 2 --gv --verify
python -B combined.py --k 2 --gv --verify --without-octic-middle --dest earlier
```
