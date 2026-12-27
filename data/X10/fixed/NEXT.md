# Two more grades in the charged rank-five sectors

[Primitive coefficients](next5_poles.csv) · [Both orientations](next5_terms.csv) · [Degree nine](reflection_nine.csv) · [Rank six](multi_geo_poles.csv) · [Rank ten](multi_gv_poles.csv) · [Archive](../../../code/python/x10_fixed/calculation.zip)

The grade-seven controls and both charge orientations use the [previous restriction test](SEVENTH.md). The calculation below requires the same saturated presentations, signed compact incidences and virtual Grassmannian identities. The period comparison for degree nine checks one intermediate input. Repeating the two rank-five calculations with GV-derived curve inputs also gives the numbers below. The repetitions share terminal rules, so they do not provide an independent determination of the four primitive indices.

| $(r,d,j)$ | Last pair | Smaller pairs | Terminal | Primitive index |
|---|---:|---:|---:|---:|
| $(5,1,8)$ | 241872852 | 0 | 0 | **−78212923145431752** |
| $(5,1,9)$ | −2697872283568 | 0 | 0 | **3392085362414332980** |
| $(5,2,8)$ | 144147666 | 0 | 0 | **−28303074605689906** |
| $(5,2,9)$ | 74334770022 | 6129 | 2730 | **2895642728202400779** |

The [coefficient table](next5_poles.csv) includes the earlier and intermediate contributions. There are no proper covers here. The four positions still missing at rank five with GV are grades 10 and 11 in each charged sector. Without GV the neutral grades 11 and 12 remain open as well.

## The two endpoints of the section calculation

Use triples $(r,a,b)$ with $b=2H\operatorname{ch}_2$ and put $c=(a-b)/2$. Translate by two. The width is five, the second character is $-3/2$ or $-1/2$ respectively and the characteristic is $N=19-j$. These ratios are primitive. The section hypothesis expresses the polynomial in the rank of the presentation as
$$
 Y(y)=\sum_R Y_R y^R=(1+y^{-1})^N\sum_{k=N-m_{\max}}^{n_{\max}} b_k y^k.
$$
Here $m_{\max}$ and $n_{\max}$ bound the negative magnitude and positive rank. The required terminal is $Y_0$. At each new grade one needs both the admissible interval and sufficient endpoint values. Vanishing of a top coefficient at an earlier grade also matters when restoring the free point series.

### Degree representative one

Use $m_{\max}=4$ as at [grade seven](SEVENTH.md). The extreme positive rank eight would require the ordinary last quotient $(8,5,-3)$. The dual reflexive calculation there forces characteristic ten on $(8,3,-5)$. At integral centre $-1$ the ordinary support bound on this triple has ceiling nine and no admissible pair at ten. With the restriction and saturation hypotheses this excludes rank eight, so use $n_{\max}=7$.

For $Y_{-4}$ apply the twist and dual. One obtains $(4,1,-3)$ at characteristic $\chi=N-11$. At centre $-1$ only unit choices occur at parameter two. On removing points, the ordinary rows $M$ satisfy the unit relation $M(y)=(1+y)^\chi Y^{\rm loc}(y)$, with the local rank variable after duality. Thus one uses $M_4$ at $\chi=0$ and $M_4+M_3$ at $\chi=-1$. The rank-four and rank-three cost-two rows have no curve defect in the required hull. Their twisted duals $(4,3,-1)$ and $(3,2,-2)$ have ceilings six with shifts $-10$ and $-7$. Both ordinary contributions vanish. This gives $Y_{-4}=0$ and already fixes the only multiplier at $N=11$.

At $N=10$ the two possible multipliers are $b_6,b_7$. For $Y_7$ the twisted dual $(7,2,-6)$ has characteristic seven. The unit choices at parameter two give the occupied width-two contribution $\rho_{2,1}[1]=-1430$ in the signed convention of the code. The rank-one residues of the other rows at this loss vanish after removing the unit choices. The two leading width-one groups at characteristics three and four have zero pairing. The earlier pair at parameter one uses $(6,4,-2)$ at characteristic eight with the full system of quadrics, and $(1,1,-1)$ at characteristic two with stripped count $-286$. The pairing is five. Subtraction leaves $-1430-5(-286)=0$. This step uses the point and extension identities also for the compact limits of the unit strata. Consequently both endpoint values vanish and $Y_0=0$ again.

### Degree representative two

Use $n_{\max}=6$ and $m_{\max}=5$. Rank seven is excluded by the degree-two restriction at cost three. At rank six the twisted dual $(6,1,-5)$ has characteristic $15-N$, equal to four or five. The possible earlier pair through $(5,4,0)$ is excluded by the rank-five cost-two test on its dual. The remaining unit choices have binomial factors $\binom{15-N}6$ on the unit term and $\binom{15-N}5$ on the rank-one residual. This gives zero at $N=11$ and $P^+_{3,1}-5\rho_{1,0}[1]=13$ at $N=10$. The larger-characteristic row vanishes, so restoring the points does not alter these values.

For the other endpoint at $N=10$ use the saturated presentation $F[1]\to E(1)\to L$. The reflexive sheaf $F$ has rank five and slope zero. If its second Chern number is $k$ then $0\le k\le2$, $\deg L=2-k$ and $\chi(L)=\chi(F)-3$. The following exclusions use the same slope and extension hypotheses as the degree-two negative row in cubic-six-sections.md in the archive.

* At $k=2$ the finite quotient requires $\chi(F)\ge3$. A map to the unit would give a forbidden shifted quotient. The last stable slope-zero quotient must therefore carry cost two, with earlier trivial factors. Extending across a finite defect into a free sheaf preserves the extension, so a reflexive middle term excludes such a defect in the last quotient. The support ceiling is at most two.
* At $k=1$ one has the degree-one pencil or graph ideal with four units. The two extension bounds are two and zero, so at least three or five maps to the unit remain. They must inject into $\operatorname{Ext}^2(L,\mathcal O)$. The degree-one duals with characteristics two and four admit at most two and four sections, respectively.
* At $k=0$ one needs five independent sections on the degree-two dual of characteristic three. The stable bound is four. In the unstable case the low degree-one quotient has characteristic at most one and admits at most two sections. The section slope condition requires at least three to descend.

Under these exclusions $Y_{-5}=0$. At $N=11$ the lone multiplier vanishes. At $N=10$ only $b_6=13$ survives and $Y_0=13\binom{10}6=2730$. The program next_five.py checks the finite support enumerations, numerical inequalities and endpoint arithmetic. These checks assume the geometric classifications just described.

## Accounting for the last pairs

Use both charge orientations for the earlier rank-one flags. The intermediate flags extend [the grade-seven formulas](SEVENTH.md) by convolution with the marked series. At squared radii $49/100$ and $81/100$ the final shifted line has virtual dimension $h=19+d-j$ against the rank-two object. If $U$ counts this object and $T$ is the residual of the rank-one intermediate, the last contribution is
$$
 hT+\binom h2 U=h(hU+T)-\binom{h+1}2 U .
$$
For grades seven through nine the series are as follows. The first system row uses the restored point series of the [reflected rank-two inputs](reflection_rank_two.csv).

| $d$ | $U$ | $T$ |
|---|---|---|
| 1 | $45,3664730,-49066134845$ | $0,56,69557537$ |
| 2 | $3,1847890,1103447251$ | $0,942,125604288$ |

At $(5,2,9)$ two further pairs occur at squared radii $41/100$ and $21/100$. Both saturate their support ceilings. After translation the two characteristics are four and six. The contributions are $11\cdot12\cdot45$ and $21\cdot3\cdot3$. This accounts for 6129 in the last row.

## An ordinary check that extends rank six

The first charged residual $69557537$ is the restored rank-minus-one term from the width-four computation. At degree nine and loss 24 the earlier three groups in [the reflection calculation](REFLECTION.md) contribute $-10578834527597236$, $2907004802272$ and $-539727483295$. Together they give
$$
 W_{9,24}=-10576467180720722
$$
after adding that residual. This agrees with the [period test](closure_tests.csv). It supplies the extra geometric input for deficit four at width six. The [middle-sector calculation](MULTI.md) then gives $\Omega_{6,3}[12]=-46376685107737745949896$ without using period coefficients.

## The first degree-eleven term

[Geometric ordinary counts](fixedgeo_ordinary.csv) · [Geometric curves](fixedgeo_curves.csv) · [Period comparisons](closure_tests.csv)

At width $249/50$ the next degree-eleven loss is 31. Twisting by four gives the triple $(1,5,3)$ at characteristic $58-31-12=15$. The integral-centre parameter is $14/5$. The terminal ceiling is 12. At parameter $4/3$ the only two groupings are $(2A,B)$ and $(A,A+B)$ for $A=(1,2,2)$, $B=(-1,1,-1)$. Their individual characteristics are six and three. The triple $A+B$ needs characteristic nine and has ceiling six before the unique pencil-line split. The doubled pencil $2A$ attains its own ceiling of 12. These support tests are implemented in ninth_degree.py.

Under the saturated presentation hypothesis use a pencil ideal twisted by two for $A$ and the shifted line $\mathcal O(-1)[1]$ for $B$. The pairing is $m=3+6+(2+2)/2=11$. Count the shared incidence once. The one-section computation in pencil_matrix.py gives the same result as the simple residue of the two-pencil flag,
$$
 W_{11,31}=\tfrac12(3m)^2+2m\cdot\tfrac{21}{4}=660 .
$$
Solving the triangular geometric curve equation gives $P^+_{11,31}=340553777900343062485163081131970179$. The period-derived ordinary count agrees. The following four primitive entries can now be calculated in the run without period data. They were already available in the GV-assisted branch.

| $(r,d,j)$ | $\Omega$ |
|---|---:|
| $(7,3,12)$ | 4073622595222305684 |
| $(9,2,21)$ | 17500583416884825163153965686371 |
| $(10,0,29)$ | −499065054052106923315734075875472510262 |
| $(10,1,26)$ | −1426057317196478001355097976491797456 |

## The smaller square at rank ten

The [marked square](MULTI.md) at squared radius $25/4$ extends through grades 36 and 37 with GV data. At centre $-9/2$ enumerate also the smaller squared radii at the nearest integral centre $-4$. At grade 36 both candidates at $17/4$ fail a shorter support bound. At grade 37 the four candidates at $9/4$ fail, and three groupings survive at $17/4$. Write
$$
 A=(1,-2,2),\quad B=(-1,7,-47),\qquad \chi_A=-4,\quad\chi_B=71 .
$$
The groupings are $(2A,2B)$, $(2A+B,B)$ and $(A,A+2B)$. The ceiling on $2A+B$ is 59 before its two splits at integral parameter four. It needs characteristic 63. The ceiling on $A+B$ is 65 before the unique split at four and it needs 67. Using the opposite presentation on the other side, assume the saturated stratum has only the pencil constituents $A,B$. Their pairing is $m=71-4+(14-94)/2=27$. The pencil weight is $a=3$ and the double logarithm is $b=21/4$ from the width-four neutral calculation.

Here is the finite flag test used in multi_square.py. Take $Q=1+t$, $D=a/t$, $w=Q^\sigma D^2$, $v=w/2+b/t$ and $L=(w-v,-w,v)$. The convention for this pencil is $\sigma=1$. The three terms of $L$ remove a whole or a one-dimensional kernel from the unrestricted two-dimensional choice. Apply the same removal on the target for cokernels. At a balanced line on both sides subtract half of the flag with its two nonzero diagonal maps. With this assumed virtual weight, the simple residues of
$$
 \sum_{i=0}^2 L_i DQ^{mi},\qquad
 \sum_{i,j=0}^2 L_i L_j Q^{mij}
 -\tfrac12 Q^{m+2\sigma}(Q^m-1)^2 D^4
$$
are $10692$ and $3751677/4$. All higher poles cancel. Direct expansion gives $m^2a^3/2+2mab$ and $m^3a^4/2+4m^2a^2b+4mb^2$, respectively. The simple control with $(m,a,b,\sigma)=(7,1,-1/4,-1)$ gives $21,497/4$. These are two evaluations of the same flag prescription. An independent virtual count of the compact stratum is still needed.

Only the second residue enters the grade-37 kernel column. The overall MSW sign is negative and the proper cover there is $-120796941/4$. The corrected [primitive indices](multi_gv_poles.csv) are

| $(r,d,j)$ | $\Omega$ |
|---|---:|
| $(10,5,36)$ | 172809666369400522930517357411851537225561792760 |
| $(10,5,37)$ | −2988077998377860818956733481914976346593498178654 |
