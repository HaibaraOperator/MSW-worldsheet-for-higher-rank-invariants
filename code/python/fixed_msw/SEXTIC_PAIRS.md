# The sextic elliptic residual and its pencil

[Data](../../../data/X6/X6.csv) · [Coverage](COVERAGE.md) · [Implementation](sextic_pairs.py) · [Checks](verify.py) · [Base argument](PAIR_PROJECTION.md)

We obtain fourteen further coefficients on X6. This note uses the [fixed-polynomial Milnor-fibre argument](PAIR_PROJECTION.md#local-weights-at-fixed-charge) and the same assumptions on genericity and local weights. This is a geometric research calculation that requires independent review. No GV or PT series and no change of stability are used.

| Degree $d$ | Ranks | Added losses $i$ | Count |
|---|---:|---:|---:|
| 0 | 7 | 15 | 1 |
| 0 | 8–10 | $2r+2$ | 3 |
| 1 | 7 | 10 | 1 |
| 1 | 8–10 | $2r-4$ through $2r-2$ | 9 |

For $d=0$ take $j=i$. For $d=1$ take $j=\lfloor r/2+1+1/(6r)\rfloor+i$. Some examples are

| Model | $r$ | $d$ | $j$ | Power of $q$ | $\Omega=\overline\Omega$ |
|---|---:|---:|---:|---:|---:|
| X6 | 7 | 0 | 15 | $-321/8$ | 125,001,208,032,921,420,912,744 |
| X6 | 8 | 0 | 18 | $-60$ | 6,240,293,222,968,225,656,768,636 |
| X6 | 10 | 0 | 22 | $-241/2$ | −3,369,733,878,605,282,493,728,405,040 |
| X6 | 10 | 1 | 24 | $-7109/60$ | 150,646,506,861,091,521,850,156,122,336 |

## Presentations and widths

Use $V=m_r-rd+P(d)$ and $q_0=V-i$. The [map test](CALCULATION.md#fixed-charge-map-test) gives only full untwisted signatures $(x,d+x)$. The minimum loss $f_x$ and additional ranges are

| $d$ | $f_0$ | $f_1$ | $f_2$ | $f_3$ in this calculation |
|---|---:|---:|---:|---|
| 0 | 0 | $r+2$ | $2r$ | $3r-6$, attained exactly at $(7,15)$ and $(8,18)$ in $(r,i)$ |
| 1 | 0 | $r$ | $2r-4$ | absent |

For the [conjugate presentation](CHARGED_PAIRS.md#the-two-presentations-in-the-conjugate-class) the intersection has degree $d+x$ and the pole has degree $x$. The program checks $2\max((d+x)r-ad,xr+ad)<3ar(r-a)$ for proper supports of rank $a$, and $2P(y)<ry$ for all subdegrees. The same [CM hull argument](TWO_PAIRS.md#recovering-the-three-presentations) recovers the intersection and pole. For uniqueness only $H^2(I_{R'}\otimes I_U(r))=0$ for a competing CM intersection $R'$ is needed. The generator twists of the pole ideal are at least $r-4\ge3$, so $H^1(\mathcal O_{R'}(r-g))=0$ in those twists. This includes the pencil by its dualizing bundle, the ribbon by its positive nilpotent quotient, and the smaller curves. The third cohomology of the relation bundle vanishes by the generator sequence. These tests give the stated vanishing. The finite modification of the pole preserves the needed first Ext vanishing.

Let $B_y$ denote the [signed factors without free points](CALCULATION.md#small-curve-counts), $B_0(t)=[t=0]$, $A_y=p*B_y$, with $p$ the point Euler series. For $B_3$ only the [pencil](CALCULATION.md#the-ideal-chart-at-a-pencil-curve) through two marks is needed, since the first other CM support has [loss at least three](CALCULATION.md#three-marks-on-a-linear-pencil-flag-q). We find
$$
 \boxed{\displaystyle
 (-1)^{V-1}\overline\Omega_{r,-d}[j]=
 \sum_{x:f_x\le i}(q_0-rx)
 \sum_{t=0}^{i-f_x} B_x(t)\,A_{d+x}(i-f_x-t).}
$$
Indeed $rx+f_x$ is even for each contributing signature. The pole factors follow from the same divisor calculation as [the neutral pair](TWO_PAIRS.md#signed-sum-and-checks). For degree two the elliptic residual has Euler contribution zero at either positive divisor length. Its rigid support gives the smooth symmetric power since $H^1(\mathcal O_E(D))=0$ at these lengths. The graph conic has at most one mark, and the pair of disjoint graphs has none. Thus the first three factors for the degree-two pole are $N,-C,\binom N2-2C$ with $N$ the graph count and $C$ the conic count. A degree-three pole uses only the unmarked pencil space of Euler number six.

## Projected point functionals

Let a nonzero functional on a finite algebra kill ambient sections of degree $a$. Divide by its annihilator to form a perfect quotient $Y$ of length at most $n$. We use $(a,n)=(r,i)$ for the neutral points and $(r-1,i)$ on the ordinary linear generators of a marked line ideal. Thus $a\ge6$, $n\le2a+2$ and $n\le3(a-2)$. Use the [ordinary subalgebra](PAIR_PROJECTION.md#ordinary-coordinates) $B$ and functionals $\lambda_j$ after multiplication by the $j$-th power of the weight-two coordinate.

* If $\lambda_0\ne0$, its ordinary perfect quotient lies on a line or at length $2a+2$ on a plane conic by the [ordinary bound](TWO_PAIRS.md#the-ordinary-bound-on-x5). For a line the transverse radical bound $a+2+2(a-3)>n$ puts the whole quotient over the line.
* In the conic case $B=\mathcal O_Y$ with perfect pairing. The conic restrictions in degrees $v\le a$ have dimension $2v+1$. Indeed for a reducible or double conic the residual to either linear factor needs at least $a+1$ values on the other line and the intersection length is also at least $a+1$ by the same bound on the other residual, or by inclusion of the residual in the intersection for a doubled line. An equation of degree $v$ killing $Y$ must therefore vanish on the conic, by taking the residual after division by one factor. The smooth case follows by degree. The orthogonal complement of degrees through $a-2$ has dimension five, exactly the quadratic forms on the conic. The extra coordinate is in this complement, so it lifts to a quadratic. Substitution in the sextic gives an equation vanishing on the conic since $a\ge6$. A reducible lift would give two meeting lines, and a doubled lift a planar double structure on a graph. The latter would give a quotient of the positive conormal to the negative line of a double plane line. Neither occurs. Thus only a smooth graph conic remains.
* If $\lambda_0=0$ and $\lambda_1\ne0$, the isotropic ordinary subalgebra has dimension at most $a+1$. The perfect quotient for $\lambda_1$ has length at least $a$ and lies on a line. For a linear equation $h$ of this line, $hB$ has dimension at most one. A nonzero $\lambda_2(h\,\cdot)$ would require rank at least $a-3$, so $h$ vanishes on $Y$.
* If only $\lambda_2$ survives then the block pairing needs $3(a-2)$ directions. Equality gives a basis from three copies of the rank-$(a-2)$ quotient of the ordinary pairing. Any element of its radical in $B$ pairs trivially with this basis, so is zero. This again gives a line.

On the [pencil over a line](PAIR_PROJECTION.md#the-pencil-over-a-line) the only possible proper components are a graph $S$ and its elliptic residual $E$. The perfect quotient requires length at least $a+2$ on a graph and $2a$ on $E$. A full pencil needs length $3(a-2)$, and equality gives a Cartier divisor of class $\mathcal O_P(a-2)$ by duality. At a split pencil its restrictions have lengths $a-2$ and $2(a-2)$, both too short to give the functional from either proper component. For $d=0$ these facts and the [full-intersection convention](PAIR_PROJECTION.md#generic-image) recover exactly the generic image arrows for the graph, the smooth residual, the graph conic and the full pencil.

## Degree one and the elliptic quotient

On the ordinary ideal put $K=I_R/I_W$ with $R$ a graph. If a functional killing degree $r$ is nonzero on the cyclic module of a linear generator, the preceding bound at $a=r-1$ puts it on one graph, with one possible exception. At $i=2r-2$ an elliptic residual $E$ could carry all the values. The generator would then generate the whole quotient, which lies on $E$. If $E$ is residual to $R$ the linear generators have only torsion image on $E$, supported at the four contacts. This follows by multiplying the generators by the quadratic graph equation, which restricts to a nonzero degree-four divisor on $E$. Equivalently the Koszul relations would force this last equation to vanish on the entire cyclic quotient. If $E$ belongs to a different graph, its projected line is skew to that of $R$. The two linear entries of $I_R$ span the linear forms on that line and reach $H^0(\mathcal O_E(r))$ using also the weight-two coordinate in their multipliers. This separates $2r-2$ values. Both alternatives exclude the exception.

The graph is unique since two such graphs are disjoint and each needs at least $r+1$ values. As in [the degree-one calculation](CHARGED_PAIRS.md#finding-a-unique-graph), multiplying by an equation of the supporting graph kills the ordinary submodule. The rest is on the elliptic residual of $R$, with twist at least $r-4$ and length at most $i-r-1<2(r-4)$. Thus we have precisely the previous unique graph quotient.

If the functional kills the ordinary submodule, let $P=R\cup E$ be the pencil. The entire functional is on the quotient of
$$
 I_R/I_P=\mathcal O_E(-2).
$$
Every such finite quotient is a divisor on $E$. Its kernel is a line bundle $Q$, with a nonzero functional on $H^1(Q(r))$ because the ambient multipliers span $H^0(\mathcal O_E(r-2))$. By duality this is a section of $Q^\vee(-r)$, giving $Q=\mathcal O_E(-r-D)$ with $|D|\le i-2(r-2)$. The kernel on $I_W$ of its surjection to $Q$ is $I_W\cap I_P$. This is the pencil ideal with the remaining marks. Conversely the only generic image of an integral degree-two pole in a pencil is just this elliptic component. Its image in the unmarked pencil is contained in the ideal of $R$, which is the same $\mathcal O_E(-2)$. Taking the inverse image recovers $I_W$ and the duality functional above. As in [the generic-image correspondence](PAIR_PROJECTION.md#generic-image), these are the same auxiliary complex. The graph and elliptic alternatives cannot coincide since their intersection has length at most four. A nonzero partial image from two skew graphs will be treated separately.

## Tensor restrictions and split components

Write $A$ for the marked intersection ideal and $B_U$ for the twisted dual of the unmarked pole ideal. We require $H^{>0}(A\otimes I_U(r))=0$, except for the reverse arrows explicitly identified below. In the unmarked ground cases use [the generator and relation test](TWO_PAIRS.md#the-degree-two-tensor-and-weights) with relation degrees through six, or two for the pencil. The lowest twist of the relations is one, which suffices on a line, conic or elliptic curve. When a pencil is involved present its ideal by the two linear equations. In the tensor with a pencil two more points are separated by products in degrees at most $1+4$ with multipliers of degree at least two. The weighted monomial bound for two points is two. This includes the degree-one presentation with an elliptic pole and two available marks.

In the following tests one can first take any subset of the generators. Lift values on their image by the specified multipliers, then pass to the quotient by that image. Possible Tor terms supported at the marks have no higher cohomology. The exceptional reverse arrows all use the entire budget on the first ideal, so there are no simultaneous pole marks. Otherwise the [finite divisor triangle](PAIR_PROJECTION.md#the-arrow-spaces) gives the same finite-image corrections as before.

### Neutral graph and elliptic pairs

For a graph pair $L,U$ let $K=I_L/A$ have length at most $b=i-r-2\le r$. First use the linear generators of $I_U$ with sections of $I_L(r-1)$. For $K$ of length at most $r-1$ the latter evaluate by the ordinary multiplier bound and the residual elliptic twist $r-3$, since $b<2(r-3)$. If $b=r$ an obstruction on a linear generator would use all $r$ values on a graph by the [point bound](PAIR_PROJECTION.md#a-bound-on-missed-point-evaluations) at $r-2$. On the same graph the conormal in twist $r-1$ evaluates by the sextic relation. On a different graph skew projections give all values. Thus the linear step is onto.

Modulo this step the remaining target is $K\otimes\mathcal O_{E_U}(r-2)$ on the residual elliptic curve. Use the linear entries of $I_L$ with degree $r-3$ multipliers as before. The final quotient lies on both residual curves, hence vanishes unless $L=U$. At equality it is on $E=E_L$ in twist $r-4$. Failure requires all $b=2(r-4)$ values, on a divisor of class $\mathcal O_E(r-4)$ by elliptic duality. In particular $A$ then has exact sequence
$$
 0\to I_P\to A\to T=\mathcal O_E(2-r)\to0,\qquad P=L\cup E .
$$
This equality occurs only at the two full pencil grades listed in the table.

For two elliptic residuals, the marking length is at most $c=i-2r\le2$. First use ordinary linear entries of the pole and then the ordinary entries of the other ideal. Their coefficients separate the marks since $r-5$ is at least the monomial bound for $c$. Modulo both, the remaining target is on the two residual graphs in twist $r-8$. Thus the curves agree, and a miss requires all $c=r-6$ values on the complementary graph $L$. This gives
$$
 0\to I_P\to A\to T=\mathcal O_L(2-r)\to0 .
$$
Again this occurs only at the first full pencil grade. A conic or pair of skew graphs in place of a ground elliptic curve causes no such exception. Both ideals are generated through degree two in these cases, using an interpolating quadratic on two skew lines. With one elliptic curve use generators through degree four on that side. At most one mark remains, so the products separate it.

For either displayed sequence the unmarked tensor with $I_P$ has no higher cohomology. Let $U$ be the repeated curve, $V'$ its complementary component in $P$. Then
$$
 \operatorname{Ext}^2(A,B_U)
 =\operatorname{Ext}^2(T,B_U)
 =\operatorname{Hom}(I_U,\omega_{V'}(-2)).
$$
The lower Ext groups vanish. The Hom space is one-dimensional since the image of $I_U$ on $V'$ is exactly $\omega_{V'}(-2)$, the ideal of the four contacts, and the kernel of restriction to this image is torsion on $V'$. In the two-pencil presentation a nonzero partial image of $\omega_P(-r)$ in $\mathcal O_P$ supported on $V'$ is a section of this same ideal twisted by $r-2$. Two pencils sharing a component necessarily agree. Thus the possible divisors are precisely the two exceptions above.

### A graph pole opposite a degree-two ideal

Now $d=1$ and $b=i-r\le r-2$. For a conic or two skew graphs the first ideal is generated through degree two before marking, and degree $r-4$ separates the remaining at most $b-1$ values. For a ribbon of characteristic $s\ge3$ apply the [sextic square calculation](RIBBON_PAIRS.md#double-lines) at twist $r-2$ with at most $b-s$ marks. Products of linear entries with all graph generators have multipliers of degree at least $r-5$. The only small exception is three marks at rank eight. Here the ordinary quadratic products already evaluate. A miss on a product $lf$ of a linear entry and the quadratic graph entry would require a cyclic module of length three on the full triple fibre by the [weighted monomial test](CALCULATION.md#restriction-on-the-ordinary-ideal-chart). All products of two ordinary linear entries would have zero image, since their values are killed on the whole cyclic module by the perfect functional. Hence $l$ acts by zero there, whereas $f(lf)=l(f^2)$ would force $f$ to act by zero on a generator. The weight-two coordinate minus a scalar is nonzero on the triple fibre, including at a triple root. The remaining square term is on the elliptic curve in twist $r-6$, with $b-s<2(r-6)$. The ribbon quotient in twist $r+2-s$ also separates all the remaining values.

For an elliptic intersection $E$ the ordinary generators of $I_E(r-2)$ separate their submodule by the monomial bound. Modulo them the remaining length $v$ is on the complementary line $S$ in twist $r-6$. At $v\ge r-4$ write
$$
 0\to A'\to A\to T=\mathcal O_S(-4-v)\to0 .
$$
Here $A'=A\cap I_P$ is a pencil ideal with at most $b-v\le2$ marks. The unmarked graph pole $L$ therefore gives
$$
 \operatorname{Ext}^2(A,B_L)=\operatorname{Hom}(I_L,\mathcal O_S(2+v-r)).
$$
The right side vanishes except when $L\ne S$ and $v=b=r-2$, with no pole mark and $A'=I_P$. Indeed on $L=S$ the conormal is positive, and otherwise the graphs are disjoint. The exceptional space has dimension one. In the degree-two pole presentation the only partial image comes from two skew graphs $L,S$, with $S$ in the pencil. Its map $\mathcal O_S(-r-2)\to\mathcal O_S(-4)$ specifies exactly this length-$r-2$ divisor.

### Identifying the local weights

All the partial images just listed are matched as in [the split double-cover calculation](TWO_PAIRS.md#cancelling-the-auxiliary-terms). In the neutral case dualize the inclusion $I_P\subset I_U$. In degree one dualize $I_{L\cup S}\subset I_L$. The resulting twisted dual triangle has last term $T[-1]$ before the boundary, with $T$ as in the exceptional sequence. The partial-image arrow is the composition through $T[-1]\to I_P$ and the cone of this second map is $A$. The boundary of the composition triangle corresponds to the canonical nonzero quotient in each of the Hom spaces above. The cone is therefore the very same simple object as the exceptional reverse arrow. This gives cancellation with its intrinsic weight. The ordinary finite-image argument applies to the rest since poles with finite defects are smooth here. It uses $H^1(A(r))=0$, which also follows directly from the marked tests with the pole generators omitted, or from the exceptional sequences.

## Checks and next losses

The [verifier](verify.py) recovers the degree-two and degree-three integrals from their own rows. At degree two and loss $r-2$ it subtracts the line and pencil contribution before doing so. Removing one point series recovers the pole factors. All fourteen additions and seven earlier neutral entries pass this check. The new entries have no multicover contribution. In degree one at rank seven a further signature obstructs the next step. In the other degree-one rows a ribbon pole can now enter. For the neutral series the next grade requires a marked pair of pencils at ranks seven and eight, the first pencil pair at rank nine, and the next loss on the elliptic pair at rank ten.
