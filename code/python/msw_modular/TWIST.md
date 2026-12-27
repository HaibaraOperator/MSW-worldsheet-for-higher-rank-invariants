# Checking the negative twist at the same polynomial

[Current tables](COMBINED.md) · [Earlier restriction](BOUNDARY.md#surface-tests-and-negative-twists) · [High-degree ideals](OUTER_AXES.md) · [Tilt bounds](twist_ideal.py) · [Rank two](twist_second.py) · [Audit](twist_audit.py)

## What changes

Let $k=H^3$ and $P(n)$ be the curve genus-minus-one bound, and let $m_r=\chi(\mathcal O_X(r))$ for $r>0$. Throughout, $i$ measures loss from the first possible grade. The column $j$ records the absolute Fourier grade. For the original rank-$r$ polynomial put $e=kr+d$. Then
$$
\begin{aligned}
H\operatorname{ch}_2(F)&=d-kr^2/2,\\
\chi(F)&=m_r-rd+P(d)-i,\\
\chi(F(1))&=\chi(F)+d-kr(r-1)/2\\
&=m_r-re+P(e)-i-(r-1)d .
\end{aligned}
$$
The historical negative-twist test dropped the last term. This gives too little loss in charged sectors. The neutral case is unchanged. The full-pair cost $r\min(x,y)+P(|x-y|)-P(x)-P(y)$ in the original and complementary charts is valid for twists zero and one. For twist $-1$ one must subtract $(r-1)d$. All tests of the *existence* of a map still use the original $i$.

The previous tables and their search files supply candidate equations. The correction is applied to both branches before the final coverage and elimination steps. No GV datum is used to decide whether a map is possible. We count neither changes of stability nor jumps of an index. The auxiliary slope comparisons below concern the Chern characters of one sheaf at one chosen point. All signed-incidence hypotheses of the individual formulas remain in force.

## The two rank-one sides

Use the ordinary exact sequences, purity and finite-defect dualization of the [fixed map calculation](BOUNDARY.md#surface-tests-and-negative-twists). In particular we require the stated slope conditions and Euler upper estimates also on repeated or singular supports. Write $t$ for the surface degree of the torsion on the source, $v$ for the missing surface degree, $c=r-t-v$, $\beta=1+d/(kr)-r/2$ and $\beta'=-c-\beta$. The rank-one sources on the two normalized sides have a sequence
$$
0\longrightarrow T_s\longrightarrow V\longrightarrow I_Y\longrightarrow0,
\qquad s=t\ \text{or}\ v .
$$
Use $\lambda=\beta$ or $\beta'$ respectively. The surface torsion is pure with maximum slope at most $\lambda$. A pure surface quotient of $V$ whose kernel has ordinary slopes above $\lambda$ must have slope above $\lambda$ on the positive side and at least $\lambda$ on the reflected side. We use the earlier duality hypothesis in this last assertion. Slope here is $H\operatorname{ch}_2/(ks)$ for a surface sheaf of degree $s$. For positive rank it is the ordinary normalized first Chern class.

For $t>0$ enumerate the earlier deficits $p,q$ with $q-p=kc(\beta+c/2)$ and the ideal degrees $x,y$. Bound $\chi(V)$ by the sum of the torsion ceiling and the ideal genus bound. Use the [primitive restriction](DUAL.md#paired-restrictions-and-the-neutral-range) where applicable. For an ideal $I_Y$ apply the following improvement. Compare the two sides with the corrected target using
$$
\chi(F(1))\le\chi(V_+)+\chi(V_-)+m_c+c(k\beta'v-q)+kc^2v/2.
$$

### Inherited cuts of an ideal

For any equation of degree $a<-\lambda$, the quotient of the ideal on the divisor after removing lower-dimensional torsion has slope $-a/2-B/(ka)$ where $B$ is the degree cut. Its kernel has rank one and slope $-a$. Thus $B<ka(-\lambda-a/2)$, with weak inequality on the reflected side. This argument also applies to the ideal quotient of $V$ when the kernel contains the original surface torsion.

Use the [minimal-equation bounds](BOUNDARY.md#curves-meeting-a-hyperplane-in-large-degree) with these extra inequalities. Keep the degree $l$ of an equation already multiplied into the cut and the degree $b$ already removed. For an additional equation of degree $a$ cutting the whole remaining curve of degree $n$, compare $b+n$ with the bound for $l+a$. In an unstable split with quotient equation of degree $c$ and kernel curve degree $x$, the quotient inherits $(l,b)$ and the kernel inherits $(l+c,b+n-x)$. Indeed multiplication by the quotient equation maps into the kernel, and a further equation killing a piece there bounds the degree of the resulting image. Bounds on the Hilbert series and the first-equation estimates remain necessary. For first degree above ten we use the Hilbert tail. This counts degrees with multiplicity. It does not assume transverse intersections.

### One test for all three remaining reverse maps

Now take $t=0$ and $0\le v\le2$. Put
$$
 h=1+r/2+d/(kr),\qquad n=e+x,\qquad W=V_-(-v).
$$
This sheaf has rank one, trivial determinant, $H\operatorname{ch}_2(W)=-n$, and pure torsion of degree $v$ with slopes at most $-h$. Its rank-one quotient is $I_Y(-v)$. The same quotient inequality holds at $-h$. Since $q=n-kv(h-v/2)$ and $\chi(V_-)=\chi(W)+m_v-vn$ (here $m_0=0$), the necessary inequality is
$$
 \chi(W)\ge M=P(e)-(r-1)d-i+rx-P(x).
$$
Thus the test uses the *same* $M$ for all three values of $v$. When the corrected direct restriction and division tests suffice we can use them without the following argument.

## A fixed tilt inequality

Take $0<u<h$ with $u>v$ and $Q=u^2-2n/k>\{u\}(1-\{u\})$. At tilt parameters $(\alpha,\beta_{\rm tilt})=(\sqrt Q,-u)$ the object $W$ is a sheaf in the tilted heart, with tilt numerator zero. If semistable it satisfies
$$
 \chi(W)\le u(2n/3+k\gamma).
$$
Indeed $\operatorname{ch}_3^{-u}(W)=\chi(W)-un+ku^3/6$ and $H\operatorname{ch}_2^{-u}(W)=kQ/2$. Substitute these in the tilt inequality. For the quintic use [Li, Theorem 1.2](https://arxiv.org/pdf/1810.03434#page=2) with $\gamma=0$. [Koseki, Theorem 1.2](https://arxiv.org/pdf/2007.00044#page=3) gives $\gamma=2/9,1/3$ on the sextic and octic. The weighted zero-correction option is an **additional hypothesis** as in [the earlier calculation](LIFT.md). We select a rational $u$ strictly below both $h$ and $M/(2n/3+k\gamma)$. No boundary equality is discarded by rounding.

If the semistable inequality fails, take the full positive part $A$ and nonpositive quotient $B$ of the tilt filtration at this point. The former is a sheaf. A rank-zero positive part would inject into the torsion of $W$, whose slope is at most $-h<-u$. Thus $A$ has rank $N\ge1$. The sheaf $K=H^{-1}(B)$ has rank $N-1$ and is torsion free. Let $j$ be the surface degree of the torsion of $A$ and write $-\ell,-m$ for the first Chern classes of its torsion-free quotient and of $K$.

The last ordinary slope factor of the torsion-free quotient is a positive tilted quotient. The first ordinary factor of $K$, shifted, is a subobject of the nonpositive part. Ordinary Bogomolov bounds on them give
$$
 \ell<N(u-\sqrt Q),\qquad m\ge(N-1)(u+\sqrt Q).
$$
The first inequality uses positivity of the tilt numerator. A first slope exactly $-u$ in $K$ would have infinite tilt slope after shifting and is excluded. Comparing the image in the rank-one quotient of $W$ gives $\ell-m-j\ge0$. Thus $(2N-1)\sqrt Q<u$. All rank decisions use exact squared comparisons.

### Rank one

Here $K=0$ and $B$ is a pure surface sheaf of degree $a=\ell-j>0$. Otherwise a nonzero subsheaf of dimension at most one would have infinite tilt slope. All surface slopes of $B$ lie in $[-h,-u]$. For the lower bound compose a quotient of $B$ with the map from $W$. Its kernel has rank-one slope $-\ell>-u$. For the upper bound each surface subobject of $B$ has nonpositive tilt slope. Write
$$
 H\operatorname{ch}_2(B)=-b-ka^2/2,\qquad z=n-b .
$$
Positivity of $A$ and the lower slope bound give
$$
 ka(u-a/2)< b\le ka(h-a/2).
$$
The torsion of $A$ injects into that of $W$ and its torsion-free quotient maps into $I_Y(-v)$. Hence $\max(0,v-a)\le j\le v$ and $\ell=a+j$. The code sums the Euler ceilings along every possible slope filtration of $B$ using the allowed energy at each rank, with rational covers allowed in the bound.

The sheaf $A(a)$ has determinant zero and second degree $-z$. If $j=0$ apply the inherited cuts of its ideal with strict slope parameter $a-u$. If $j>0$ its torsion has maximum slope at most $a-h$. At ideal degree $w$ the torsion deficit is $z-w-kj(h-a-j/2)\ge0$. Use the ordinary torsion estimate and $P(w)+jw-m_j$. For $j=1$ also bound the extension $A(a+1)$ by the primitive restriction at slope $a+1-u$ when this slope is below $-1$. This restriction uses positivity of $A$, so the quotient bound is strict. The two ceilings bound the same characteristic independently. Reject a split only if
$$
 \chi(B)+\chi(A(a))+az-m_a<M .
$$
Here and in the rank-two calculation the displayed rejection inequality refers to the upper estimates for its terms.

### Rank two

Here $K=\mathcal O_X(-m)$. Indeed $K[1]$ is a tilted subobject of $B$. The quotient of the double dual of $K$ by $K$ would be an infinite-slope subobject of $K[1]$, since the double dual still has slopes below the cut. The double dual of a rank-one sheaf on the smooth threefold is a line bundle.

Let $D=H\operatorname{ch}_2(A/\mathrm{tors})$ and $T$ be the torsion of $A$. It injects into the torsion of $W$. Thus
$$
 D+H\operatorname{ch}_2(T)> ku(\ell-j)-2n,\qquad
 H\operatorname{ch}_2(T)\le -khj .
$$
In particular $D>ku\ell-2n$. Use the ordinary [refined slope bounds](../fixed_msw/bounds.py) for rank two. For a proper ordinary filtration the two integral slopes must each be above $-u+\sqrt Q$. If the last is $-b$ and its ideal has degree $y$, also require $kb^2/2-y>kub-n$ because that quotient has positive tilt numerator. The Euler bounds for the two line ideals include both twists.

For an ordinary semistable factor of rank two, twist by $c=\lceil\ell/2\rceil$ and denote the result by $E$. Use the [extension bounds](ORDINARY_AXES.md) for determinant zero or one. When $c_1(E)=H$, $E$ is stable of minimal positive tilt denominator at $\beta=0$. The same [unit-denominator inequality](SECTION_AXES.md) used at rank five yields
$$
 \chi(E)\le\left\lfloor m_1-k/6+2(H\operatorname{ch}_2(E))^2/(3k)\right\rfloor .
$$
At nonzero $\gamma$ the modified inequality contains another term involving $\gamma$ and $H\operatorname{ch}_2(E)$. We use the displayed estimate only for $\gamma=0$.

Set $Q_0=H^0(B)$ and let $w=\ell-m-j$. In the rank-two trials used here $w=0$ or $1$. The second degree of $Q_0$ is
$$
 -n-D-H\operatorname{ch}_2(T)+km^2/2.
$$
Its maximal subsheaf $U$ of dimension at most one has degree $y$ and satisfies $\chi(U)\le P(y)-my$. To see this, a zero-dimensional subsheaf lifts into $B$ by the vanishing of its second Ext into $K$. For the pure curve part the induced map $\mathcal O_X(m)\to\mathcal Ext^2(U,\mathcal O_X)$ must generate up to a finite defect. Otherwise the pure curve quotient of its cokernel dualizes to a nonzero subsheaf of $U$ lifting into $B$. Both lifts contradict nonpositive tilt slope. The image is a twisted structure sheaf of degree $y$, giving the bound by duality. If $w=1$, the pure quotient of $Q_0$ has slope at least $-h$ by the quotient bound for $W$, since the kernel contains the rank-one image whose torsion-free quotient has slope at least $-w-v$. We check $-w-v>-h$. Add the primitive Euler bound for the quotient and $m_m$ for $K[1]$.

Retain a possible map if the summed bounds for $A$ and $B$ reach $M$. For ranks above two we keep any possibility left by the integer slope test and the ordinary Chern bounds. Failure to exclude a map is not an index evaluation.

## Results of the audit

| Model | Passed | Independent fixed calculation | Cubic frame needed | Choices of fixed parameters | Rank-one trials | Rank-two trials |
|---|---:|---:|---:|---:|---:|---:|
| [X5](../../../data/X5/modular/twist_audit.csv) | 1,369 | 0 | 2 | 14,835 | 35,120 | 135 |
| [X6](../../../data/X6/modular/twist_audit.csv) | 517 | 0 | 1 | 3,942 | 6,939 | 54 |
| [X8](../../../data/X8/modular/twist_audit.csv) | 228 | 2 | 1 | 1,335 | 2,044 | 33 |

We checked the 2,120 charged proposals of rank at least four and nonnegative loss admitting an auxiliary rank-one map of twist $-1$ in the initial list. Two original X8 calculations at $(r,d,j)=(4,1,5),(5,5,8)$ are independent of this exclusion. Of the 17 initially unresolved positions, [section tests](TWIST_SECTIONS.md) exclude the seven rank-two splits. The [third-twist argument](TWIST_CUBIC.md) excludes six rank-five cases where the numerical tilt test fails. Four positions at rank seven still allow an auxiliary cubic presentation. Multiple trials can refer to the same position.

For example, at $(5,1,13)$ on X6 the corrected threshold for $\chi(F(1))$ is four lower. The [extra argument](TWIST_CUBIC.md) recovers the earlier result even at this threshold. All rank-ten covers temporarily affected by this review have been reevaluated. The remaining four entries were equations in the geometric calculation and numbers with GV. The [rank-seven matrix calculation](SEPTIC.md) corrects their constants under an additional signed boundary hypothesis. Use `--without-septic-frames` to retain them as free inputs.

The original entries are preserved in `twist_review.csv` and `twist_gv_review.csv` on [X5](../../../data/X5/modular/twist_gv_review.csv), [X6](../../../data/X6/modular/twist_gv_review.csv) and [X8](../../../data/X8/modular/twist_gv_review.csv). The 333 original polynomial terms are in `combined_review_terms.csv`. The corresponding GV term files have a header only. Use the [combined tables](COMBINED.md) for actual assignments. Earlier individual calculations and unfiltered tables remain available for comparison.

* `twist_positive.csv` contains the best Euler bound for $t>0$. `twist_direct.csv` records the direct tests for the remaining reverse maps.
* `twist_ideal.csv` lists the fixed parameters and outcome. `twist_one.csv` and `twist_two.csv` contain the trial summands. The additional rank-two exclusions are recorded in `twist_sections.csv`. The degree-three twist uses `twist_cubic.csv` and `twist_filtration.csv`.
* [Verification](verify_twist.py) matches the audited slots to the map list, checks parameter and slope conditions, sums the trial bounds and checks the decisions against the two final tables.

## Reproduction

Run in this directory with the [calculation dependencies](README.md). The first command writes the unfiltered proposals to a separate folder. The second recreates the audit in the data directories. The remaining commands rebuild the rank-seven frame data, recombine and check the results. To test only the existing data use the last command.

```sh
python -B combined.py --gv --before-twist --dest proposals
python -B twist_audit.py --gv --proposals proposals
python -B septic_frame.py --gv
python -B combined.py --gv --verify
python -B verify_septic.py
python -B verify_twist.py
```

The diagnostic `--weighted --dest comparison` on `twist_audit.py` changes the rank-one tilt comparison only. Other parts of the geometric calculation still have their own hypotheses. It cannot establish an unconditional weighted result.
