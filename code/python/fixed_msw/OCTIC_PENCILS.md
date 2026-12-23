# The first neutral pencil pairs on X8 in ranks five and six

[Guide](../../../README.md) · [Coverage](COVERAGE.md) · [Conventions](CALCULATION.md) · [Calculation](low_rank.py) · [Independent sum](verify.py)

On the double octic put $n=2r-4$, $V=h^0(\mathcal O_X(r))$, $N=29504$ for the number of graph lines and $p_n=e(\operatorname{Hilb}^n X)$. The two coefficients use the fixed-polynomial argument below, subject to independent mathematical review. Neither curve-invariant data nor any rank-two modular prediction enters.

$$
 \boxed{\displaystyle
 \overline\Omega_{r,0}[n]=-\left[(V-n)p_n+36(V-4r+4)
                   +\mathbf1_{r=6}(V-2r-2)N^2\right].}
$$

| $r$ | $j$ | $q$ power | $\chi$ | $V$ | $p_n$ | $\Omega=\overline\Omega$ |
|---:|---:|---:|---:|---:|---:|---:|
| 5 | 6 | $-163/12$ | 54 | 60 | 713,368,180,848 | −38,521,881,767,376 |
| 6 | 8 | $-21$ | 86 | 94 | 870,092,766,924,937 | −74,828,047,594,428,526 |

The first charge is primitive. The second can be divided by two on the charge lattice. Its half has $\widehat q_0=21/2>31/4$, above even the neutral rank-three bound. Thus both multicover corrections vanish.

## The linear relation

On the Cohen–Macaulay hull $F$ or its surface dual, a unit section has full support by slope and gives the ordinary surface unit by depth. Consider the case with neither section. The [plane test](projection.py) gives one list in rank five with zero slack, and five in rank six with slack $0,1,1,1,2$. In both orientations every list begins with ranks and degrees $(2,-2),(1,-2)$ followed by slopes strictly below $-2$. Slack accounts for the finite defect and the costs beyond the plane bounds.

A first factor with zero cost splits as $\mathcal O(-1)^2$ by zero discriminant. This gives two sections in twist one and at most seven in twist two. Indeed the second term contributes at most one to the latter and the deeper terms give none. The first term is locally free by saturation in the plane bundle. The first term for the opposite orientation is the appropriately twisted dual of the last term, so its cost is at most the cost there. If neither orientation has zero initial cost, both ends must cost one. This can occur only in the last rank-six list and exhausts the allowance.

We exclude that case explicitly. Write $E$ for the first plane bundle twisted by one. It is semistable of rank two with $c_1=0,c_2=1$. Plane Riemann–Roch and vanishing of the second cohomology give a section $s$, with no divisorial zeros by semistability. Hence
$$
 0\longrightarrow\mathcal O\xrightarrow{s} E\longrightarrow I_p\longrightarrow0
$$
for a plane point $p$. This bundle extension is nonsplit. Any map to the unit kills $s$, since otherwise it would split the extension.

Write $x$ for the remaining ordinary coordinate. The slopes imply that $x$ maps $E$ into the second filtration step twisted once more. This step contains $E(1)$ with quotient $\mathcal O$, since the rank-one term has no cost left. Thus $xs$ lands in $E(1)$. It vanishes in the fibre at $p$ since $s$ does and the inclusion in this step is a subbundle. Its projection to $I_p(1)$ is a linear form with zero class modulo the square of the maximal ideal, hence zero. Therefore $xs=\ell s$ for an ordinary linear form on the plane. A section killed by $x-\ell$ gives a hyperplane unit in the twist, contrary to slope. This rules out simultaneous positive costs.

In the chosen orientation the two sections in twist one have eight ordinary linear multiples and span at most seven dimensions in twist two. A relation has independent entries, again by exclusion of hyperplane sections. Its Koszul presentation yields a map $I_U\to F$ for a pencil $U$ cut by the two entries. For a proper surface image of degree $a$ the slope is at least $-a/2-1/a>-r/2$ since $a(r-a)>2$. Thus the map has full support. The [two-ideal reduction](CALCULATION.md#separating-the-two-cases) bounds the equal curve degrees $x$ by two and requires
$$
 r x - 2P(x)\le 2r-4 .
$$
At $x=2$ there is equality. At $x=1$ it holds only at $r=6$ and again is equality. Degree zero would give a unit section. Therefore all nonordinary sheaves are CM pairs at maximal genus, of pencils or, in rank six, graph lines. Duality merely reverses the order of the two ideals.

Conversely each pair with nonzero determinant is strictly slope stable by the same proper-subsupport estimate, allowing the entire pole of degree at most two. The linear sections of $F(1)$ come precisely from the first ideal. For a pencil $U$ the pole term is $\mathcal O_U(3-r)$ and for a line it is $\mathcal O_L(-1-r)$. The two independent linear forms have a unique linear relation since the support degree exceeds two. As in the [quartic calculation](QUARTIC.md#two-pencils) they recover the map, the intersection with the unit, the second ideal and the tensor up to scalar. In particular a graph pair never duplicates a pencil pair over its projected line.

## Pencil and graph counts

For the ordered pencils $U,T$ the [tensor presentation](CALCULATION.md#the-family-with-two-curve-ideals) gives
$$
 M=h^0(I_U\otimes I_T(r))=V-4(r-1),\qquad
 b=h^0(\mathcal O_U(r-2))=4,\ 6.
$$
Indeed the two-term complex is $I_U(r-2)\to I_U(r-1)^2$. Higher cohomology vanishes since restriction is onto and $\omega_U=\mathcal O_U(2)$. The multiplication kernel occurs only on the diagonal and is $\mathcal O_U(r-2)$. The pencil moduli are smooth of dimension four by lifting their two equations. Both ideals and the tensor lift by the vanishing just proved and the two-ideal triangle. The pair dimension is $B=M+7=51,81$ respectively, with negative sign. Before the sign the integral is $36M-6b$.

In rank six write $R=V-2(r+1)=80$. Disjoint graph pairs give $R$ in Euler number since the linear forms through one restrict to the full linear system on the other, and no higher cohomology occurs. For the two conjugate graphs over the same projected line the restriction of one ideal to the other has a free quotient $\mathcal O(-4)$ and torsion of length one at each of their four transverse contacts. In local coordinates the two ideals are $(x,z)$ and $(y,z)$, which gives this torsion by restriction. In twist six, the weight-four graph equation with all quadratic multipliers supplies the full free term. The two linear generators with degree-five coefficients supply all four torsion values. At each contact some linear generator has nonzero class in the common conormal line, since the branch is smooth and one of its two ordinary normal derivatives is nonzero there. These values interpolate independently. Hence the tensor still has dimension $R$ and no higher cohomology. There is no multiplication kernel for different graphs and the sign is $(-1)^{R-1}$.

### Repetition of a graph

For the repeated line $L$ in rank six there are $94-7-2\cdot6-3=72$ sextics double along the graph. In the ambient conormal sequence the relation is twisted by $-2$ and thus has no section. Accordingly these sextics are products of the linear generators $u,v$ and the weight-four graph generator $f$, with coefficients in the available degrees. The tensor kernel is $\mathcal O_L(8)$ with nine sections. The skew products supply all of them since the complementary normal coefficients of the branch equation, multiplied in degrees one, one and four, give the derivative of restriction to the moving graph. That map onto degree eight is an isomorphism by rigidity. Thus the tensor space has dimension 81, with one first cohomology. The tangent bound at the repeated graph is $81-1+1=81$ by the [same triangle](CUBIC.md#the-sign-on-the-repeated-line) and rigidity.

For the sign and the point smoothing below, let $x=(u,v,f)^t$ with weights $a=(1,1,r-2)$ and use the skew Koszul matrix $K(x)$. Represent the tensor by a matrix $C$ with entries of weight $r-a_i-a_j$. The family
$$
 K(x)+\tau C:\bigoplus_i\mathcal O_X(a_i-r)\longrightarrow
              \bigoplus_i\mathcal O_X(-a_i),
 \qquad \det(K+\tau C)=\tau x^t Cx+O(\tau^2)
$$
has identically zero bottom-right entry since $4-r<0$. The two other entries of its last column and last row are linear and each pair remains independent near zero. Thus the punctured family is the presentation for two pencils. At a repeated graph use the [lattice generated by the scaled target and the kernel of the row](CUBIC.md#the-sign-on-the-repeated-line). Its local proof applies after trivializing the twists. It gives the required tensor, including the kernel component, as the flat limit. Therefore the smooth pencil family of dimension 81 has the whole repeated-graph stratum in its closure. The tangent bound proves smoothness with negative sign. The graph total before signing is
$$
 N(N-1)R+72N=RN^2-8N.
$$

## The missed evaluation at length n

Write $z$ for the sheet coordinate. All lengths below $n$ separate in twist $r$ by the monomial bound. Ordinary monomials have degree at most $n-2\le r$ and a monomial involving $z$ has weight at most $4+\lfloor(n-1)/2\rfloor-1=r$. Thus any jump at $n$ loses a single value. Any missing functional gives a perfect multiplication pairing, since a nonzero annihilator would descend to a shorter length.

Let $h_i$ denote the ordinary and sheet values through weight $i$ on the scheme, counted by their dimension. The ordinary algebra $A$ has dimension at least $n/2$ since $1,z$ generate over $A$. The pairing gives $h_i+h_{r-i}\le n$.

* In rank five, $h_4\ge4$ from ordinary growth and the extra sheet value if $\dim A=3$. Thus $h_1=2$. Ordinary growth gives $h_2\ge3$, so $h_2=h_3=3$.
* In rank six, $h_5\ge6$. In ordinary dimension four the algebra is the full double cover, so $z,tz$ add two values for a nonconstant ordinary linear $t$. In dimension five $z$ adds at least one. In higher dimensions ordinary growth suffices. Therefore $h_1=2$, $h_2=3$, and $h_4=5$ by growth and the pairing.

In either case this gives two ordinary linear equations and one equation of weight $r-2$ on their pencil. The paired ranks just used sum to $n$ at equality. Over a local Artin base the missing functional remains unique projectively and the pairing remains perfect. Independent lifts on either side span the annihilator of the other side by reduction. Thus all the equations are recovered on the rank-drop scheme. Conversely the equations force the miss by restriction. For a regular intersection use the Koszul resolution and on a contained graph use ordinary degree-six values on eight points.

The jump parameter space starts as a projective bundle with fibre $\mathbb P^{b-1}$ over the pencils. In rank five the last equation is a cubic on the projected line, cutting the full inverse image of a length-three divisor. In rank six an ordinary quartic similarly gives length eight. A quartic with nonzero sheet coefficient specifies a graph. Unless it lies on $X$ it cuts the full octic intersection on the graph. Each contained graph replaces one parameter point by $\mathbb P^8$ of divisors. This incidence is smooth since the moving-graph derivative onto forms of degree eight also gives independent values on every length-eight divisor. The exceptional fibres have smaller dimension than the ordinary part. Thus the jump is smooth and irreducible of dimension $D=4+b-1$ with Euler number $6b+\mathbf1_{r=6}8N$. The point scheme is smooth there by the regular intersections or curvilinear divisors.

### Sign of the point excess

As in the [quartic jump calculation](QUARTIC.md#the-singular-flags-and-their-sign) the last equation gives $3n-D$ transverse pairs. The singular flags form a projective bundle of dimension $D+V-n-(3n-D)=B-1$. At a general flag the kernel before projectivizing consists exactly of the forms double along the three entries $x$. These have zero first derivative at the points. In rank five there are 40 ordinary quintics double along the projected line and four additional terms from the two linear generators times the cubic and a linear coefficient on that line. In rank six a general graph gives the 72 terms counted above. These are the required dimensions $V-n+1-(3n-D)$.

For a general such support $x^t Cx$ augment $K+\tau C$ by the column $Cx$ from $\mathcal O_X(-r)$. The relation is $(x,-\tau)^t$. At zero the regular Koszul complex and the extra support column give the surface ideal of the points, with a flat family by exactness. Off zero the extra column cancels and one obtains pencil pairs of dimension $B$ without a unit section. This forces the residual potential after splitting the pairs to vanish, by the [one-miss argument](NEUTRAL.md#one-missed-value). Irreducibility gives the regular sign on the entire singular family. The point excess is therefore $-(6b+\mathbf1_{r=6}8N)$. It cancels both deletions in the two pair counts, giving the formula at the start.

At rank seven, the pencil threshold $2r-4$ is already one above the first graph-pair threshold $r+2$. Marked graph pairs and their intersections with the pencil calculation require additional local weights.
