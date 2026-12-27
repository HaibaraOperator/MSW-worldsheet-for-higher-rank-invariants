# Two rank-five coefficients at grade seven

[Primitive indices](seventh_poles.csv) · [Both charge orientations](seventh_terms.csv) · [Restriction tests](seventh_exclusions.csv) · [Permitted prefixes](seventh_prefixes.csv) · [Degree 23](seventh_check.csv) · [Degree 26](seventh_26.csv)

These conditional predictions use the fixed section and determinant hypotheses. The two period checks are performed afterwards. Their inputs overlap the derivation, and the period tables were available while the proposal was being tested.

| $(r,d,j)$ | Exponent | Earlier pairs | Intermediate pair | Last pair | Primitive index |
|---|---:|---:|---:|---:|---:|
| $(5,1,7)$ | $-563/120$ | 1592083396994262 | 6195825 | 3510 | **1592083403193597** |
| $(5,2,7)$ | $-587/120$ | 218786315672942 | 3703023360 | 273 | **218790018696575** |

There are no proper covers. The scripts in the archive are restriction_test.py, seventh_five.py, seventh_check.py and seventh_26.py.

## A stronger restriction test

Write $(r,a,b)$ with $b=2H\operatorname{ch}_2$. Define $c=(a-b)/2$. We use the ordinary slope bound on the decantic in decantic-bounds.tex, proved by elementary modifications following the [Brill–Noether argument](https://arxiv.org/pdf/2612.41451#page=61). Here is a refinement on a general hyperplane $S$. It uses no change-of-stability identity. Write $x=a/r$, $z=\operatorname{ch}_2/r$ on $S$, and $v=\min(x,1-x)$. For $0<x<1$ the proposed stronger inequality is
$$
 z\le x/2-D(x),\qquad D(x)=\min((1+3v)/2,1).
$$
At integral slope zero use $D(0)=0$ and extend by twist. In particular there is a jump at the integer. The parity $c\in\mathbb Z$ on $S$ follows by adjunction with $K_S=H$.

Here are details of the argument. Choose a stable counterexample of smallest rank and then smallest discriminant. Twisting and dualizing the double dual reduce to a bundle with $0<x\le1/2$. Restrict to a general smooth member of the canonical pencil, a genus-two curve. Its slopes must lie in
$$
 l=1-D(x)/x\ \le u\le\ h=D(x)/(1-x).
$$
Indeed, take the last curve quotient of relative rank $t$ and slope $u$. Its elementary kernel has coordinates $(x-t,z-t(u-1/2))$. All its slope factors are in $[x-1,x]$. The permitted graph on that interval is below $y(1/2-D(x)/x)$ by monotonicity on the positive part and the classical bound on the negative part. If $u<l$ the kernel lies strictly above the line. It also has smaller discriminant since the change is $2t(u-1/2-x+t/2)<0$. Similarly the inverse image of the first curve factor in the twist has coordinates $(x+t,z+t(u+1/2))$. For $[x,1+x]$ use $y/2+(y-1)D(x)/(1-x)$ and the change $2t(x+t/2-u-1/2)$. The two graph comparisons use that $D(y)/y$ is nonincreasing and $D(y)/(1-y)$ is nondecreasing on the open unit interval. They hold at the integer as well. This proves the band by the minimal choice and the slope filtration.

The lower endpoint can be below $-3$. On the curve the sum of sections per rank for a semistable factor and its dual twisted by $H$ is bounded by $2+(-2-u)_+$ for all $u\le2$. For $u<-2$ the dual twist has slope above three so Riemann–Roch gives $-u$ exactly. In the remaining range use the one-point or two-point restriction bounds of the appendix. The upper endpoint is at most two. Sections of both surface bundles inject on restriction by stability. The chord on $[l,h]$ has weight $x$ at $l$ for mean $x$, so
$$
 3-x/2+z\le2+(D-3x)_+\le3-D .
$$
This contradicts the strict violation. The stronger inequality matters only in the additional restriction test here. Earlier bounds in the archive are retained for replay.

### Prefix enumeration

Now let $E$ be stable on the threefold, $0<x\le1/2$. For a prefix of the ordinary slope filtration of $E|_S$ of rank $k$, first degree $d$, the inverse elementary modification on $X$ has rank $r$, degree $a+k$ and cost $c-d$. Its factors have slopes in $[x,1+x]$, with the endpoints excluded for a proper factor by stability and the two inclusions. Each has nonnegative cost in that interval by the original threefold bound. Consequently $1\le d\le c$, $rd>ak$. For each $(k,d)$ minimize the sum of the integral threefold costs over all possible ranks and degrees of those factors. Reject the prefix if this minimum exceeds $c-d$. For the remaining sequences, test strictly decreasing slopes on $S$ and sum the surface costs using the improved bound. The continuation rule for either cost is $c(r,a+r)=c(r,a)-a$.

The finite test excludes stable reflexive triples of cost two and degree one at ranks five through eight, of cost three and degree two at rank seven, of cost five and degree four at rank eleven, and of cost four and degree three at rank nine. At $(r,a,c)=(8,3,4)$ it leaves only the two surface factors $(4,3,4)$ and $(4,0,0)$, in that order. These triples in this paragraph use **cost** in the third slot.

### The remaining rank-eight possibility

Suppose $E$ has triple $(8,3,-5)$ in the twice-second-character convention. The degree-zero quotient on $S$ has cost zero, hence is locally free, with vanishing numerical Chern classes by Bogomolov and Hodge index. Its Euler characteristic is 12. The elementary kernel on $X$ is reflexive with triple $(8,-1,-1)$. Its slope factors have slopes between $-5/8$ and $3/8$. In these ranks all costs are nonnegative in this open interval, and they sum to zero. The only possible negative-degree factor has rank two and degree $-1$ since the total degree is $-1$. The slope-zero subobject is a trivial rank-six bundle, using the same flatness and simply-connectedness assumption as the slope-zero lemma.

The last quotient $F$ is reflexive. Its double dual can add no curve by the integral slope bound, and an extension by the trivial bundle extends across a finite defect since the relevant first and second Ext groups from points into a free sheaf vanish. Reflexivity of the middle term excludes that defect. Now $F(1)$ has triple $(2,1,-1)$ and Euler ceiling three. The shift by $-1$ is $-5$, and rank-two duality gives $2\chi(F(1))=5+\ell(\mathcal Ext^1(F(1),\mathcal O))$. Hence $\chi(F)=-2$ and the Ext length is one. The two exact sequences give $\chi(E)=10$ and $\ell(\mathcal Ext^1(E,\mathcal O))\le1$. In the latter step the surface quotient has projective dimension one. Therefore $\chi(E^\vee(1))\le20-10+1=11$.

### Application to the limiting sections

At grade seven, after translation by two, the width-five rows have second characters $-3/2,-1/2$ and Euler characteristic 12. At the first ratio the negative rank magnitude five is excluded by the degree-one quotient argument. At the second ratio magnitude six requires a rank-six degree-one sheaf of cost two, excluded above. Thus the positive universal kernel must attain rank eight or seven respectively. The ordinary last quotient test forces the full width at that rank. Use the same strict rank-nine bound at degrees four and five as the earlier section calculations. The integral bound precludes a curve defect. Filling points can only raise the required characteristic. The twisted dual of the reflexive hull has triple $(8,3,-5)$ or $(7,2,-4)$. The former gives at most 11 on dualizing back and the latter is excluded by the prefix test. Both terminal contributions vanish under the stated kernel hypotheses.

## The two last pairs

The earlier rank-one rows agree in both charge orientations. For the first residue the intermediate squared radius is $69/100$. The pairing at one loss is 27 and the two marked choices give $27(229472+3)$. For the second residue, at $121/100$ the repeated-line contribution is $-\binom{16}2[x^3]p_X^2(1+x)$.

At $49/100$ and $81/100$ the larger width is outside the range justified by the ordinary quotient computation. Accordingly the last pair is counted directly. Its rank-one intermediate at the integral centre has translated width four and Euler characteristic nine. The terminal term vanishes, and the only remaining split consists of the rank-two object $U$ and the shifted line $J=\mathcal O(-3)[1]$. The total is $U+2J$. The two translated rank-two characters are $(2,3,-1)$ and $(2,3,1)$, both of Euler characteristic six. The earlier plane family gives $3\binom62=45$ and 3 respectively.

For the plane family there is a bundle $F$ with resolution $\mathcal O(-2)\to\mathcal O^4\oplus\mathcal O(-1)$. The entries are the plane and four quadrics modulo the plane. In the first orientation the sections come from $F^\vee(2)$ modulo two copies of $\mathcal O(1)$. The map to quartics is onto because the linear form times cubics and the quadrics times quadrics span every weighted quartic. This gives $4m_2+m_3-m_4-2m_1=13$. In the other orientation the presentation is the quotient of $\mathcal O(1)^6$ by $F$, giving $6m_1-4=14$. Here $m_j=(j^3+17j)/6$. The reverse first extensions vanish from the same resolution and the surjectivity onto quadrics. Under the fixed repeated-line assumption the two independent arrows therefore give ordinary Grassmannians. Their Euler numbers are $\binom{13}2$ and $\binom{14}2$. This determines the two last entries without extrapolating the large-width formula.

## Two different period tests

At degree 23 and loss 173 the rank-four series through grade nine is needed. The [additional comparison](seventh_check.csv) extends the [degree-23 calculation](higher_23.csv). At parameter $5/4$ the new smaller terms contribute $27(17\cdot8\cdot12+3\binom{11}4)=70794$. They come from the positive rank-two intermediate with further parameters one and one half. At $2/3$ the width-six and width-seven extremes are excluded by the prefix bounds. The final ordinary count is **2705296644177746**. A unit change of the proposed rank-five value would change this comparison by 23.

For degree 26 use width $153/20$ and the corrected degree-26 high-genus boundary. The ordinary formula uses the rank-four Jacobi series and the rank-five charge-one inputs. Its fixed incidence comparison uses the [first-pair support](seventh_26_support.csv). At parameter four include the four smaller surface degrees with their proper groups. If $S_l$ is the degree-$l$ term at characteristic $u$, its weight against the first pencil is $(u-l)S_l$. The code expands the exponential of these commuting surface weights, pairing each coefficient with the corresponding closed positive rank-one series. It removes the unit and pencil incidences from the remaining degree-five surface. In the repeated pencil term it averages the two orders of marked contributions, including their Euler pairing. At $13/5$ and $22/9$ a three-unit flag gives the corresponding rank-two intermediate. At $5/3$ the final shifted unit term uses the width-four row and the three-line correction from the pencil. The [five comparisons](seventh_26.csv) agree through loss 226, including **−424886341815552** at the last loss.

The period checks supply tests of aggregate contributions. The compactification and virtual signs of the filtered spaces, the lifting of the two-plane presentations and the identification with the MSW index are still assumptions.
