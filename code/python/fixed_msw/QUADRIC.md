# Rank two with four neutral points on the quintic

[Repository guide](../../../README.md) · [Coverage by rank](COVERAGE.md) · [Standing assumptions](CALCULATION.md) · [Calculation](low_rank.py) · [Check](verify.py)

This note treats X5 at $(r,d,j)=(2,0,4)$, with $\widehat q_0=11/6$ and $\chi=11$. The charge is primitive on the shifted lattice. In particular there is no multicover subtraction or strictly semistable term. Put $e=e(X)=-200$, $N=2875$ and $p_4=[t^4]\prod_{j\ge1}(1-t^j)^{-je}=56\,923\,950$. The result, subject to the geometric arguments below, is
$$
 \boxed{\displaystyle \overline\Omega=\Omega
 =11p_4+20e+9N^2=700\,550\,075.}
$$
This is a fixed-polynomial calculation for independent review. The additional terms will be obtained as a jump over collinear points, a family of alternating forms based at a point of $X$, and two types of line pairs. The independent arithmetic check combines $5h_{1,0}[1]+h_{1,1}[1]^2$ with the point product. No GV or PT coefficients enter.

## Envelopes of the section-free sheaves

Use the [plane test](projection.py) on the CM hull $F$ of a rank-two neutral sheaf. CM means Cohen–Macaulay. Neither a section nor a section of the dual on its quadric support $P$ can have proper image by slope. A full section in neutral degree makes the hull the unit by depth. The ordinary surface ideals will be counted below.

The section-free lists are empty before grade four. At four only the following list of plane ranks and degrees occurs, with zero slack,
$$
 (3,-3),\ (2,-4),\ (2,-6),\ (3,-12).
$$
Consequently the section-free sheaf is already CM. The factors are sums of line bundles by the zero discriminants, and the plane filtration splits by the absence of first cohomology between line bundles. Thus $H^1(F(t))=0$ and
$$
 h^2(F)=11,\qquad h^0(F(1))=3,\qquad
 h^0(G)=3,\qquad G=F^\vee_P(1).
$$
For the last equality use $h^2(F(1))=3$ and $\omega_P=\mathcal O_P(2)$.

Any two independent sections of $G$ generate generically. Otherwise their image is a rank-one sheaf on a hyperplane of degree at most two, by the slope bound for $G$ of slope zero. A rank-one sheaf in this range with a section has at most one independent section. Indeed pass to its CM hull on the hyperplane. A section yields the unit with possible quotient $\omega_C(-1)$ for a curve of degree at most two. This quotient has no section by the genus bound applied also to subcurves. This argument includes a repeated supporting hyperplane.

Form the extension with all three basis classes
$$
 0\longrightarrow\mathcal O_X(-1)^3\longrightarrow A
       \longrightarrow F\longrightarrow0,\qquad
 \operatorname{Ext}^1(F,\mathcal O_X(-1))=H^0(G).
$$
It is torsion-free by generic generation as in the [two-column argument](CALCULATION.md#recovering-a-two-column-presentation), with depth at least two at closed points. It has rank three, $c_1=-H$, $H\operatorname{ch}_2=-5/2$, $\chi=-4$ and no sections. There are at least $3\cdot5-11=4$ independent maps to the unit by the extension sequence. They inject into triples of linear forms as the linear relations on the three sections of $G$.

### Why four maps span generically

We give the rank argument since the line pairs would be lost by assuming reflexivity of $A$.

* On a single nonzero section there is at most one independent linear relation. Its surface support would otherwise have codimension at least two.
* For any two independent sections there are at most two independent linear relations. The analogous extension by two copies of $\mathcal O_X(-1)$ is torsion-free of determinant zero in additive notation. Two independent maps to the unit have nonzero wedge, since a common moving rank-one direction in $\mathcal O(1)^2$ would give relations on just one constant section combination. Their wedge is a nonzero constant. All further maps are then constant combinations by taking wedges.
* Choose four independent relations in the three-section problem. If their generic span had rank two, saturate the span in $\mathcal O(1)^3$. Its determinant degree $a$ is between zero and two. Degree zero would give only two sections by the same wedge argument. Degree two gives a constant two-plane by its Plücker coordinates, excluded above. In degree one the plane is the kernel of three linear forms. For three independent forms there are only the three Koszul relations, since $X$ has no quadratic equation. For two independent forms the kernel sections consist of one Koszul relation and linear multiples of a fixed vector. This would give at least three relations on one section. The case of proportional forms is constant. Generic rank one is already excluded by the first test or by factoring a common primitive triple of linear forms.

Thus the four maps embed $A$ into $\mathcal O_X^4$. Their maximal minors are linear forms $\ell_1,\ldots,\ell_4$ giving the single generic row relation. They cannot span only one dimension by independence of the maps. A two-dimensional span would, after a basis change, give $x r_1+y r_2=0$ for independent linear forms and two independent relation triples. The triples then equal $y v,-x v$ up to sign for a constant vector $v$. This is excluded by purity. We are left with three or four independent forms.

### Recovering the line or point

Let $B$ be the common zero scheme of the four linear forms on $X$. Since they have no fixed divisor,
$$
 A^{**}=\ker\big(\mathcal O_X^4\xrightarrow{\ell} I_B(1)\big).
$$
Indeed the two sheaves agree away from codimension at least two and this kernel is reflexive by depth. The quotient $W=A^{**}/A$ has no finite subsheaf by depth of $A$ at closed points. Comparing second characters and Euler characteristics gives
$$
 \deg W=\deg B_{\rm curve},\qquad \chi(W)=\chi(\mathcal O_B(1))-1.
$$

For four independent forms $W=0$. The base must be a point $p$ **on** $X$ by the second equality. Denote the kernel above by $A_p$. For three independent forms a base line not on $X$ would have a length-five intersection and $W=0$, a contradiction. Thus the base is a line $R\subset X$. Put
$$
 A_R=\ker(\mathcal O_X^3\to I_R(1)).
$$
The double dual is $A_R\oplus\mathcal O_X$ and $W$ is a line unit $\mathcal O_L$ by degree one and characteristic one. The last summand maps nontrivially since $H^0(A)=0$, so $A$ is the kernel of $(\phi,1)$ for a map $\phi:A_R\to\mathcal O_L$. In particular
$$
 0\longrightarrow I_L\longrightarrow A\longrightarrow A_R\longrightarrow0 .
$$
The evaluation by all maps to the unit recovers the above embedding up to basis. In the point case $A_p^\vee$ has presentation $\mathcal O(-1)\to\mathcal O^4$ and has four sections. In the line case $A_R$ is a rank-two bundle with $A_R^\vee=A_R(1)$ and its three sections are precisely the Koszul sections. Dualizing the double dual gives four maps in total. In both cases $\dim H^0(A(1))=6$, by the defining sequences and surjectivity of linear restriction to a line or point.

## The point family

For $A=A_p$ the six sections of $A_p(1)$ are the skew relations on the four independent linear forms. The choice of three independent columns is a three-space in their exterior square. The determinant is nonzero except for the three-spaces $\bigwedge^2 W_0$ with $\dim W_0=3$. This is the same [alternating-net test](CALCULATION.md#the-two-possible-hulls). In detail, for evaluations on a general four-vector to have a dependence, kernels of the alternating forms in the net must cover projective three-space. If the decomposable forms in the net had projective dimension at most one, their kernel lines would cover dimension at most two. Thus the net is a plane on the quadric of decomposable forms. Of the two plane rulings only the one displayed has kernels covering the entire projective space. The four forms define a dominant projection on $X$, so the test is unchanged by restriction.

For a nonzero determinant the cokernel $F$ of the columns is CM by depth. Its twist $F(1)$ is generated by the three remaining sections away from $p$ since the Koszul generators span there. A pure proper quotient of slope at most zero would be a rank-one sheaf of degree at most two on a hyperplane. The one-section bound above and generation away from $p$ would make it the unit, by depth of the unit. This is impossible since
$$
 \operatorname{Hom}(A_p(1),\mathcal O_H)=0 .
$$
Use the unit sequence for $H$ and $H^0(A_p^\vee(-1))=H^2(A_p(2))=0$. Thus the cokernel is stable. It has no section by $H^0(A_p)=0$ and recovers the given extension because the three classes form a basis, as also checked in the deformation argument below.

The point and net parameter space has dimension $3+9=12$ and Euler number $e(\binom63-4)=16e$.

## The line families

For $A$ with line base $R$, the three columns must project isomorphically to the three Koszul sections of $A_R(1)$. Otherwise at most two independent such sections occur. The determinant requires generic rank two of that part, so precisely two would occur. Their cokernel on $A_R$ is a quotient of $F$ with supporting degree one and $H\operatorname{ch}_2=-3\cdot5/2+1<-5$. This violates the slope bound. Thus the column choices are splittings on sections, a space of dimension nine before the relative scalar.

The Koszul complex of the three forms cutting $R$ has a single relation $\mathcal O_X(-2)$ on the three columns and residual cokernel $\mathcal O_R(-4)$ on $A_R$. For instance restrict the ordinary Koszul resolution of the line to $X$ and take the first Tor with $\mathcal O_X$ using the degree-five equation, then twist by one. The snake sequence for the projected columns now gives
$$
 0\longrightarrow I_{L/P}\longrightarrow F
 \longrightarrow\mathcal O_R(-4)\longrightarrow0.
$$
Here $P$ is the nonzero determinant, obtained by applying the lifted columns to the indicated relation. Conversely the cokernel for every such determinant is CM by depth. Multiplication by $I_R$ takes $F$ into $I_{L/P}\subset\mathcal O_P$, so $F$ injects into the surface dual of $I_{R/P}$. The determinant kills $F$ by purity, and the injection is an isomorphism generically. The same proper-subsupport bound as for the [first pair](CALCULATION.md#separating-the-two-cases) now gives strict stability even allowing the entire graph pole. These sheaves have no unit section since $H^0(A)=0$.

For $R\ne L$ the lines are skew. On $L$ one has $A_R|_L=\mathcal O\oplus\mathcal O(-1)$. All three parameters of $\phi$ lift from maps to the unit, by restricting the three constant rows, so a change of basis makes $\phi=0$. There is no map $A_R\to I_L$ or $I_L\to A_R$. The remaining nine-dimensional choice consists of three linear forms through $L$. The determinant is the product pairing with the three through $R$. These nine products are independent. In coordinates the two linear spaces have bases $(z,x_1,x_2)$ and $(z,y_1,y_2)$ with five independent forms in total. After projectivization the Euler number is nine per ordered pair.

For $R=L$ the conormal sequence gives $A_R|_R=\mathcal O(3)\oplus\mathcal O(-4)$. The first summand comes from $\operatorname{Tor}_1(I_R(1),\mathcal O_R)$ and the second from the kernel of the three normal entries mapping onto $\mathcal O(2)^2$. The splitting follows by first cohomology vanishing. Thus $\phi$ has five parameters. Three lift from constant rows, since the three normal quartics are independent by rigidity. The two remaining parameters vary freely. The Koszul sections take values on the first summand, killed by $\phi$. Consequently the fourth entries of the lifted columns again vanish on the line. Their determinant is the ordinary symmetric product of the three linear forms through $R$. Its kernel has dimension three in the nine-dimensional choice of entries. Divide the two additional parameters and these nine entries by their common relative scalar. The nonzero determinant condition gives an affine rank-two bundle over $\mathbb P^8\setminus\mathbb P^2$, of Euler number six. Equivalently first quotient by the three row changes and then use the scalar on the fourth row. This counts all line pairs, including the nonsplit extensions over a repeated line.

## Deformation check

We check the signs and the completeness of the parameter spaces. The distinction between a parameter count on the repeated line and the dimension of the ambient sheaf moduli matters here.

For all listed $A$, $H^1(A(t))=H^2(A(t))=0$ at $t=0,1$ by the sequences above, using that products of forms through the point or line generate the corresponding quadrics. Also $H^0(A^\vee(-1))=0$. Thus the three classes in $\operatorname{Ext}^1(F,\mathcal O_X(-1))$ form a basis, by applying Hom to the column sequence. They lift in infinitesimal deformations of $F$ since $H^1(F(1))=0$. Conversely deforming the extension and the three-space of sections gives the cokernel deformation. The sections of $A(1)$ lift, and by $H^2(A)=0$ the four maps $A\to\mathcal O_X$ lift as well. After choosing their frame, $A$ is a kernel in a Quot chart of $\mathcal O_X^4$, since special-fibre injectivity gives a flat quotient. Changing the frame acts by $\mathrm{PGL}_4$ on this presentation after removing the common scalar. The action is free on the pairs with the chosen three-space by stability and the intrinsic extension construction. This describes the deformation problem too. It suffices to add the nine Grassmannian dimensions to the framed Quot dimension and subtract fifteen.

With point base the quotient is $I_p(1)$ and its deformations as a sheaf vary just the point. In fact the inclusion in the determinant off the point extends by depth over Artin bases, and the quotient of that lift is flat of length one. This description uses rigidity of the determinant. The four generators are a basis up to scalar, giving a smooth framed chart of dimension $3+15=18$. Thus the sheaf dimension is twelve.

For a split line presentation $A=A_R\oplus I_L$ the two summands are simple and rigid. For $A_R$ this follows also by lifting its three maps into the unit, possible since $H^2(A_R)=0$. Their cokernel recovers $I_R(1)$, a rigid line ideal up to twist, and they amount to choosing its basis of linear generators. Endomorphisms are scalar by the same evaluation sequence. Both cross Hom groups vanish by the calculations on $L$, including at equality. The two cross first extensions have dimensions zero for skew lines and two for a repeated line. Indeed
$$
 \operatorname{Ext}^1(A_R,I_L)
 =\operatorname{coker}\big(H^0(A_R^\vee)\to H^0(A_R^\vee|_L)\big),
 \qquad
 \operatorname{Ext}^1(I_L,A_R)=H^1(A_R^\vee|_L)^*
$$
by the same vanishing and CY duality. The framed Quot tangent then has dimension
$$
 16-\dim\operatorname{End}(A)+\dim\operatorname{Ext}^1(A,A)
$$
by applying Hom from $A$ to its framed sequence. This is fourteen for skew lines, realized by the frame orbit, and eighteen on the split repeated line.

The repeated split point is in the closure of the eighteen-dimensional framed point family. Write the three linear forms through $R$ as $x,y,z$, take $p\in R$, and choose $t$ through $p$ not containing $R$. Use the forms $(x,y,z,\tau t)$ over the parameter $\tau$. The image ideal over the disc is flat and its kernel at zero is $A_R\oplus I_R$. For the last statement the fourth coefficient has to vanish on $R$ after reduction, since $t|_R$ is a nonzero divisor. Every such coefficient lifts by writing its product with $t$ in the three-generator ideal. This proves smoothness by the tangent bound. It also proves smoothness at the nonsplit repeated-line presentations. Scaling the fourth coordinate in their framed description degenerates them to the split point, and all nonzero scales are isomorphic under the frame action. Smoothness is open. The resulting sheaf dimensions are eight on the skew pairs and twelve on the entire repeated locus in the ambient moduli. All three families therefore have positive sign.

## Ordinary ideals with four points

For a quadric through a length-four scheme $Z$ the usual fibre Euler number is $15-4=11$. The ordinary contribution with constant evaluation rank is $11p_4$ by the [point calculation](CALCULATION.md#the-surface-ideal-presentation), with sign $(-1)^{15-1}$. The rank drops by one exactly when $Z$ lies on a line $\ell$ in projective four-space. Indeed the affine values grow by at least one per degree up to saturation. Rank at most three on quadrics forces linear rank two, giving the line. This holds scheme-theoretically on the rank-drop locus. In a cyclic affine coordinate $t$ on $Z$ use the basis $1,t,t^2,t^3$. Every other ordinary coordinate lies in the span of $1,t,t^2$, and multiplying by $t$ shows that its quadratic coefficient is zero.

If $\ell$ is not contained in $X$, $Z$ leaves exactly one residual point $p$ of the quintic on $\ell$. Thus the jump locus is the incidence of a point on $X$ and a line through it, replacing the $\mathbb P^1$ over each contained line by its degree-four divisor space $\mathbb P^4$. Its Euler number is $4e+3N$. The incidence is smooth of dimension six. Away from contained lines this follows by factoring binary forms including at multiple roots. On a contained line the six normal sections in projective space map isomorphically to the six quintic values by rigidity, so in particular they give all four conditions on $Z$. This also shows that the locus over contained lines is in the closure of the irreducible open part.

The point chart is smooth of dimension twelve here. The last evaluation after solving three independent values has its coefficient ideal equal to that of the smooth collinear locus, hence gives six independent pairs transverse to the singular locus. The six-dimensional vector space of quadrics in $I_\ell^2(2)$ has zero derivative at $Z$ and is precisely the kernel after these six conditions. The singular base of the support incidence therefore has dimension $6+5=11$.

### Smoothing the singular incidence

Take a general flag $\ell,p,Z$ with $\ell$ not contained in $X$ and a nonzero quadric in $I_\ell^2(2)$. In the point family use four independent forms $x,y,z,t$ through $p$, the first three cutting out $\ell$. Set $v=(x,y,z)^{\mathsf T}$. The three skew columns from $x,y,z$ have relation $v$, choosing their signs cyclically. The projection of $A_p$ to the fourth component has image $I_Z$, since its ideal is $(x,y,z):t$. Its kernel is generated by those three columns, by the regular sequence for $\ell\cap X$ on $X$.

Deform the three columns by $\tau$ times linear combinations of the other three Koszul columns, those involving $t$. Choose the combinations so that the fourth component of the image of $v$ divided by $\tau$ is the prescribed quadric. This is possible since the products of $x,y,z$ span all six quadrics. Adjoin that divided column in degree two. Away from zero it adds no image. At zero its fourth component maps $\mathcal O_X(-2)$ injectively into $I_Z$ by the quadric. Thus the quotient is $I_{Z/P}$. The relation between the four columns is $(v,-\tau)$ and at zero this generates the entire relation kernel. Exactness of this presentation up to the cokernel on the special fibre gives a flat family. The generic determinant is nonzero, also seen from its linear term in $\tau$ given by the same quadric.

This is a smoothing to the twelve-dimensional point and net family. It has no ordinary ideal presentation off zero. In the [one-missed-value chart](NEUTRAL.md#one-missed-value) the six transverse pairs and the one reverse variable therefore give the regular sign throughout the singular incidence. Indeed after splitting the pairs inside the reverse factor, the residual critical value has twelve variables, the eleven base coordinates and the reverse variable. The twelve-dimensional family forces that value to be constant off the zero reverse coordinate. The assertion extends to the entire singular base by irreducibility. The circle on the pairs gives Milnor Euler number zero. The point jump thus contributes $4e+3N$ in positive sign.

Adding the four contributions beyond the expected incidence gives
$$
 (4e+3N)+16e+9N(N-1)+6N=20e+9N^2 .
$$
Only grade four is treated here. The last neutral pole at grade five requires a separate classification.
