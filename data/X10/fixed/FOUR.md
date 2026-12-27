# Fourth width at Euler characteristic eight

[Charged section values](four_next_charged.csv) · [Neutral subspaces](four_next_planes.csv) · [Rank-four coefficient](four_next_charge.csv) · [Ordinary counts](four_next_curves.csv)

These are conditional fixed-polarization calculations. Use triples $(R,a,b)$ with $b=2H\operatorname{ch}_2$. Translate the integral centre to zero. The width is $h=a$, the second character is $z=b/2$, and $N$ denotes the Euler characteristic. The auxiliary presentation rank $R$ is distinct from the MSW divisor rank. The source is width_four_next.py in the calculation archive. The bounds used here are the ones developed in terminal-four.md, small-width.md and sharp-endpoint.md in that archive.

## Charged case

Take $(h,z,N)=(4,1,8)$. Use the kernel $B$ obtained after removing all quotients $\mathcal O[1]$, of rank $n$. Write $H=h^0(B)=n+m\ge N$. With the unrestricted section hypothesis the contribution at rank $R$ counts $\binom H{n-R}$ choices. This ratio is coprime, so no equal-ratio filtration is needed.

The original caps are $n\le4$, $m\le6$. At $n=4$ the slope-one kernel twisted by $-1$ would have trivial determinant and second Chern number one. The slope-zero lemma and exclusion of a point ideal force the trivial hull. Its degree-one quotient has Euler characteristic at most three and cannot have the four independent sections required from the trivial bundle. On the genus-two support this follows from duality and Riemann–Roch, and on the rational support the bound is even smaller. Thus $n\le3$.

At $m=6$ the negative sheaf, twisted by one, has triple $(6,2,-4)$ and Euler characteristic at least seven. The all-quadrics argument forces the resolution
$$
 0\to\mathcal O(-2)\to\mathcal O^7\to G\to0.
$$
The seven quadrics have no common zero. The resulting bundle has Euler characteristic seven. There is no additional point part. The dual presentation has $3\cdot7-13=8$ sections, since multiplying the quadrics by linears spans the cubics. This gives $Y_{-6}=1$ in the assumed sign convention.

At $n=3$ twist the positive object by $-1$ to $(3,1,-3)$ with Euler characteristic zero. At integral centre $-1$ the only eligible ordinary split at this bound has $i$ units against $(3-i,1,-3)$ at parameter two. As in width_three_third.py assume that the unit contributions, after removing the free point series $p^3$, carry $\binom{0}{i}=0$ at Euler characteristic zero. The stable slope-$1/3$ object has no curve defect by the integral second-character inequality. For its reflexive hull $F$ the triple of $F^\vee(1)$ is $(3,2,-2)$ with Euler ceiling six. The identity
$$
 \chi(F^\vee(1))=7-\chi(F)+\ell(\mathcal Ext^1(F,\mathcal O))
$$
bounds the stripped support below by one under the finite-point quotient hypothesis. There are no higher terminal terms above $N=8$ to restore. This gives $Y_3=0$. The virtual restriction and point-removal assumptions enter here.

The possible $(n,m)$ are $(2,6),(3,5),(3,6)$. Pascal's identity reduces the last vector to the sum of the first two. The two extreme values therefore yield $Y_R=\binom8{2-R}$. In particular $Y_0=28$ and $Y_1=8$.

For $(r,d,j)=(4,1,6)$ the four rank-one contributions sum to $-11612433800364$ before the repeated line and terminal term. The second kernel is $-131984256$. Including $-\binom{10}2$ times that kernel and the 28 gives **$-11606494508816$**. There is no proper cover. This agrees with the separate degree-23 inversion. The grade-six number in this derivation requires no period data.

## Neutral case

At $(4,0,8)$ the extremal exclusions at slope zero give $n=m=4$. Here an additional geometric assumption enters. Identify the category of the extremal kernels, after twisting by $-1$, with the opposite of the semistable pencil presentations of class $(2,0,-4)$ and Euler characteristic two. The proposed map takes the cone of the evaluation by units on the derived dual. On one pencil it produces the kernel of two generators of the canonical pencil. For a stable two-pencil presentation the linear resolution gives a two-dimensional extension space, and dualizing the universal extension gives the proposed rank-four kernel of Euler characteristic $-2$. These constructions motivate the assumption. Exhaustion of the compactification, compatibility with all extension strata and the virtual weights are open.

In the three-arrow matrix model the pencil has dimensions $(1,2)$ and Euler count 3. Its double has dimensions $(2,4)$ and rational logarithmic count $21/4$. For a $k$-plane in eight sections, remove flags whose four-section subobject receives $i>k/2$ selected generators. At $2i=k$ use the logarithmic half weight. The lift factor is
$$
 Q^{(4-i)(k-i)}{4\brack i}_Q {4\brack k-i}_Q .
$$
The double pole cancels in each case. Alternatively put $a_i=3\binom4{2-i}$. The simple pole at $R=4-k$ is
$$
 Y_R=\frac{21}{4}\binom8k-
 \sum_{i<j,\ i+j=R} 2(i-j)a_i a_j .
$$
The two computations agree for $R=4,3,2,1,0$ and give $21/4,114,363,942,2031/2$. The check concerns two evaluations of the assumed incidence model.

## Two new ordinary counts

* For degree seven and loss 14 the four parts are $60461931936-193728145746+55294680+8=-133210919122$. The previous two losses are recomputed in the same normalization.
* For degree eight and loss 18 the parts are $1288061795696+13\cdot1847890+942=1288085819208$. The loss-17 control gives $-9694089166$.

These values extend the geometric input before the higher-rank evaluation. The [period comparison](closure_tests.csv) is performed afterwards. Agreement of the aggregate count cannot establish the underlying compactification or virtual weight.
