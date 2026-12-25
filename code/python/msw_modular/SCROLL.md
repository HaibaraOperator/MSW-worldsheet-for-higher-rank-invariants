# A quintic coefficient from linear minors and residual lines

[Modular guide](README.md) · [Fixed-polynomial method](../fixed_msw/GRAPH_POINT.md) · [Generator](scroll.py) · [Coefficient](../../../data/X5/modular/scroll.csv) · [Checks](../../../data/X5/modular/scroll_checks.csv)

| Model | Rank | Degree | Grade | Exponent | Index | Cover |
|---|---:|---:|---:|---:|---:|---:|
| X5 | 10 | 15 | 52 | $-2123/12$ | $-134620094044215000$ | 0 |

**Status.** This is a conditional computation, flag `SC`. It can be imposed independently of the [degree-five factors](QUINTIC_FIVE.md). The ordinary data in `polar.csv` do not assume it. Use `--scroll` with [read_shared.py](read_shared.py) to remove `b_15_5` from the required inputs at rank ten. The claim concerns a general smooth quintic. It does not apply to arbitrary specializations.

We use the [fixed section test and the primitive bounds](../fixed_msw/CALCULATION.md), the [local blowup calculation](../fixed_msw/TWO.md#a-local-identity-for-auxiliary-variables) and the [shared incidence conditions](SHARED.md). The extra hypotheses for this computation are as follows.

1. The classifications below exhaust the strata as families. In particular the ground linear square classification applies on quadrics with singular or repeated components, and the extension descriptions persist at hyperplanes singular along a finite subscheme of a line.
2. The fixed-polynomial critical charts and intrinsic weights used for the [hyperplane calculation](../fixed_msw/GRAPH_POINT.md#integrating-the-hyperplane-choices) apply to both pairs of simple sheaves below. The middle-sheaf identifications preserve the local weight at singular and coincident data. The classification by a linear presentation gives the full smooth deformation germ whenever that presentation is used.
3. At rank ten the support choice has the independent signed weight, including at all five-point defects. Only the numerical support test is proved here by the finite inequalities. The geometric range of the incidence argument needs independent review.

No other stability condition is evaluated and no external curve spectrum enters.

## The threshold

Let $k=5$, $d=3k$, $s=h^0(\mathcal O_X(1))=5$ and $N=2875$ be the ambient line integral. Write $S$ for a hyperplane surface, $I_R$ for a line ideal on $X$ and $D_R=I_{R/S}^{\vee}$ on $S$. The quotient of $D_R$ by the unit is $\mathcal O_R(-3)$ by adjunction. We use disjointness and rigidity of the lines on the general quintic.

At loss five the minimum $p_a-1$ of the pure curve is $P_{15}-5=25$. A nonconstant function gives at most 24 upon splitting. For a nonhyperplane curve the general slice spans, and the [slice bound](../fixed_msw/bounds.py) without a quadric is at most 23. Indeed for $j=3,4,5,6$ the values of
$(j-1)d-m_{j-1}+\mathrm{tail}(5,d,j,d-1)$ are $23,13,-9,-50$, with the last bound also covering no equation through degree five. On a quadric the possibilities are as follows.

* The semistable ideal $I_{C/Q}(2)$ has energy at most $15+225/20-25=5/4$, exactly the middle minimum. The two-by-two linear square description at this charge comes from equal primitive units or the ground pencil and its relation, as in the [sextic calculation](../fixed_msw/CALCULATION.md#sextic-degrees-six-and-nine-flag-j). A row representing the embedding lifts to linear forms on the transposed presentation. Thus the ideal is given by the maximal minors of a three-by-two linear matrix, without common factor.
* The four split bounds $P_x+x+P_{15-x}$ are $25,22,21,22$. Only $x=1$ survives. The degree-fourteen part $A$ is maximal in $S$, residual to a line $R'$ in a cubic. The quotient $I_A/I_C$ is $\mathcal O_R(-1)$, and the hyperplane maps to a nonzero scalar after twisting. This gives
$$
 0\longrightarrow I_R\longrightarrow I_C(1)\longrightarrow T\longrightarrow 0,
 \qquad T=D_{R'}(-2).
$$
The pushout along $I_R\to\mathcal O_X$ is nonzero. Conversely a nonzero pushout embeds $T$ in $\mathcal O_S(1)$ and gives the curve ideal by restriction. The quadrics are the hyperplane equation times the three line equations since $H^0(T(1))=0$. Thus the ideal recovers $S,R$ and then $T$.

Both types require equality, so there are no marks on these nonhyperplane curves. For a curve contained in a hyperplane there is a unique such hyperplane because the degree exceeds five.

## Hyperplane choices and the missed evaluations

Here $L=s+P_{15}-15=20$. For all lower losses the regular answer agrees with the existing factors. At five, integrating the hyperplane choices by the local calculation gives the ordinary contribution
$$
 B^{\rm reg}_{15}(5)=(-1)^{L-1}(L-5)h_{1,0}[5]=-421450127298825 .
$$
We describe the extra classes in that calculation. With a hyperplane equation the twisted ideal is an extension of a surface module $T'$ of degree $-10$ by $I_Z$ with $c(T')+\ell(Z)=5$. Write $T_0$ for its CM hull. The classes in the reverse arrow space with zero image for $T_0$ cancel the omitted zero pushouts, by the same kernel construction as in [the point calculation](../fixed_msw/GRAPH_POINT.md#integrating-the-hyperplane-choices).

Put $J_0=T_0^\vee(1)$. First test $H^1(J_0)$ itself. If it vanishes, an unpaired reverse class gives a nonzero evaluation functional, hence a map $J_0\to\mathcal O_Z^*$ whose kernel $K$ has $H^1(K)\ne0$. If it does not vanish, take $K=J_0$. In both cases the cost of $K$ is at most five. By surface duality there is a nonsplit extension
$$
 0\longrightarrow\mathcal O_S\longrightarrow E\longrightarrow K(-1)\longrightarrow0 .
$$
Its semistable ceiling is $5+5/4-100/20=5/4$, attained only at cost five. The positive destabilizing quotient of degree $x<5$ must receive the unit. The four minima $\eta_x+\eta_{10-x}+x(10-x)/5$ are $5,8,9,8$. A degree-zero quotient splits. Thus every possibility uses all five units, and $T'=T_0$ with no additional defect.

* At semistable equality the square killed by $S$ gives $E=\mathcal O_S(1)^2$. The two sections cut the length-five scheme $Z=\ell\cap X$ for a line $\ell\subset S_{\rm amb}$ not on $X$, with $S_{\rm amb}$ the hyperplane cutting out $S$. Then $K=I_{Z/S}(3)$ and $J_0=\mathcal O_S(3)$.
* For $x=1$ the quotient is $D_R$ and the kernel is $I_{R'/S}(2)$. Dividing by the unit and twisting gives
$$
 0\longrightarrow I_{R'/S}(3)\longrightarrow K\longrightarrow\mathcal O_R(-2)\longrightarrow0 .
$$
Off finitely many points the module is determined by the two line divisors. Taking its CM hull gives $J_0=\mathcal O_S(3)$ for $R=R'$ with length five on $R$, and $J_0=D_R I_{R'/S}(3)$ for distinct lines with length two on $R$. Indeed the latter hull modulo $I_{R'/S}(3)$ is $\mathcal O_R$, and in the equal case the quotient is $\mathcal O_R(3)$.

In each case $K$ has a nonzero finite defect, ruling out $K=J_0$. Restriction of the cubics gives a single missed evaluation, also for a nonreduced divisor on a line. For the distinct pair use $H^1(I_{R'/S}(3))=0$ and the sequence with quotient $\mathcal O_R$. These descriptions require that the indicated quotients extend as stated across the isolated singularities.

## Line choices and the boundary of the matrices

Apply the same local calculation to $(I_R,T)$ for the split curves. Both cross Hom groups vanish. The projective arrow difference is $\chi(T)-1=16-1=15$. Here $\chi(\mathcal O_S(-2))=20$ and the line quotient of $T$ contributes $-4$. The hyperplanes through $R'$ form a projective plane and the line is rigid. This gives $45N^2$ before conversion to the signed factor.

The zero pushouts are projective nonzero maps $T\to\mathcal O_R$. They require $R\subset S$. For distinct lines these are binary quadratics, and for equal lines they are binary quintics, using $T/\mathcal O_S(-2)=\mathcal O_R(-5)$. Their divisors give precisely the preceding exceptional line evaluations. For a map $v$ its middle sheaf is the kernel of $(1,-v)$ from $\mathcal O_X\oplus T$ to $\mathcal O_R$. Projection to the unit gives $I_Z$ and the kernel of $v$ is the surface term. Thus these terms cancel with their original signs.

The reverse space for $(I_R,T)$ vanishes for distinct lines, by restricting cubics through $R'$ to $S\cap R$ or to all of $R$. For $R=R'$ it has dimension one, by the conormal sequence
$$
 0\to\mathcal O_R(-2)\to\mathcal O_R(2)^2\to I_{R/S}(3)|_R\to0 .
$$
The first map is injective as a sheaf under the generic normal derivative condition.

This remaining reverse direction and the preceding line $\ell$ not contained in $X$ are the boundary presentations
$$
 \mathcal O_X(-2)^2
 \xrightarrow{\left(\begin{smallmatrix}H&0\\0&H\\u&v\end{smallmatrix}\right)}
 \mathcal O_X(-1)^3 ,
$$
where $H,u,v$ are independent and cut out $\ell$. The row $(-u,-v,H)$ maps the cokernel onto $I_{\ell\cap X}$. The kernel is $\mathcal O_S(-2)$ for a proper intersection and $D_{\ell/S}(-2)$ for a contained line. In the latter case the extra Koszul homology is $\mathcal O_\ell(-5)$. The flag consists of the line and a hyperplane through it, of Euler number $\binom{s}{2}(s-2)=30$.

For the ordinary matrices, the Hilbert–Burch presentation identifies each orbit with its net of quadrics. Under the ambient coordinate torus the fixed nets are monomial triples without a common factor and with two linear syzygies. The four counts are $\binom s2,\binom s3,6\binom s3,12\binom s4$ from the two-variable net, the triangle, a squared end on a three-variable path and a four-variable path. The code independently counts distinct cubic multiples. There are 140 ordinary nets. Both matrix types have smooth dimension $6s-12=18$ under the presentation hypothesis. For $s=4$ the corresponding numbers are 46 and 12. With the appropriate parity these recover the previously computed differences on X6 in degree nine and X8 in degree six. Neither comparison is an input to the quintic result.

## Returning to rank ten

The conversion sign is $(-1)^5$. No earlier loss receives a correction, so the free-point convolution gives
$$
 B_{15}(5)=B^{\rm reg}_{15}(5)-140-30-45N^2=-421450499252120 .
$$
Only the unpaired degree-fifteen ideal passes the signature test. Its width is $755-5=750$. The program checks both the direct convolution and the independently saved row
$$
 u_{10,15,52}=181467780394875000+750 B_{15}(5).
$$
The next grade still involves $B_{15}(6)$. Run `python scroll.py` after the shared and rank-zero generators. The latter supplies the two comparison rows only.
