# Direct MSW windows on X5, X6 and X8

[Repository guide](../../../README.md) · [Generator](build.py) · [Coverage by rank and degree](COVERAGE.md) · [First three terms](FIRST_TERMS.md)

These are research calculations on **generic** hypersurfaces, in the same convention as *Higher-Rank D4 Counting* (sections on fixed flux, projection and charged residues). The program regenerates the tables from the weights, Chern numbers and the indicated geometric rules. It reads no reference coefficients, GV/PT archive or X10 output. Every D4 count uses the given reduced Hilbert polynomial. The tests on filtrations bound possible sheaves at a fixed charge. No change of stability, wall term or inversion of a curve series enters the count.

These new geometric arguments are intended for independent review. The program checks numerical identities and selected local polynomial calculations. The interpretation as MSW coefficients uses the geometric assumptions and modular inputs below. The [degree-three octic note](OCTIC.md) treats the two octic local sign cases and the [neutral note](NEUTRAL.md) treats the two missed directions at $j=r+3$. See also the [rank-two calculation on X5](QUADRIC.md), the [neutral cubic and the further neutral grades on both covers](CUBIC.md), the [rank-four calculation on the covers](QUARTIC.md), the [neutral pencil terms on X8](OCTIC_PENCILS.md), [the contact calculation in rank seven](OCTIC_SEVEN.md), [three marks at the rank-two middle degree](THREE.md) and [two marks on a primitive line bundle in quintic degree 23](TWO.md). The [point on a graph presentation](GRAPH_POINT.md) gives twelve more coefficients in degrees 16 and 21 on X5 and 10 and 13 on X6, plus [one in degree nine on X8](GRAPH_POINT.md#degree-nine-on-x8-in-rank-ten). The [two-point calculation](GRAPH_TWO.md) adds twelve quintic terms at degrees 11, 16 and 21. A [joint calculation of the neutral incidences](PAIR_PROJECTION.md) extends 14 series by a total of 57 coefficients. The [degree-two pair in the neutral series](TWO_PAIRS.md) adds 22 further terms. Its [degree-one counterpart](CHARGED_PAIRS.md) adds 44 terms in twelve series. The [ribbon calculation](RIBBON_PAIRS.md) adds 28 more in degree two on X5 and X6. The [next charged calculation](QUINTIC_PAIRS.md) extends 17 quintic series by 32 terms. The [elliptic and pencil pairs](SEXTIC_PAIRS.md) add 14 terms to eight sextic series. The [rank-ten graph poles](OCTIC_PAIRS.md) add three octic terms in degrees one and two. The [marked pencil poles](MARKED_POLES.md) add nine neutral terms on the covers. The [two-skew-line calculation](SKEW_PAIRS.md) gives eleven more quintic coefficients at degrees zero and one. The [sextic ribbon pole](SEXTIC_RIBBON.md) adds three degree-one terms. The [double octic normal derivative calculation](OCTIC_POLES.md) adds four neutral terms. The [space cubic calculation](OCTIC_CUBICS.md) extends degree seven on X8 at ranks eight through ten. The [residual-line calculation](QUINTIC_FLAGS.md) treats degrees 13, 14, 17, 18 and 22 on X5, including the [ordered complements in ranks six and eight](QUINTIC_FLAGS.md#complementary-ordered-lines-in-ranks-six-and-eight). The [longer graph calculation](LONGER_GRAPHS.md) adds eight complementary terms in the three models, then combines the two orientations for [three more rows](LONGER_GRAPHS.md#first-sextic-residuals-at-degree-11). The [six-mark calculation](SIX.md) extends the rank-ten middle sectors of X5 and X6. The [residual calculation](RESIDUAL.md) handles the moving pencil on the two covers and checks the [two orientations of all marked pairs](RESIDUAL.md#orientation-of-the-marked-pairs). No row in the current three exports has an additional conditional flag. When a sufficient test fails, the uncomputed grades remain open.

## Files and usage

Run from the repository root with Python 3.10 or newer and the standard library.

```sh
python code/python/fixed_msw/build.py --output new-data
```

This creates three directories inside `new-data`. Use a fresh destination since existing files of the same names will be replaced. `--grade 32` makes a short primitive expansion for development. This option changes only the rank-one preview file and the corresponding availability fields.

* `X*.csv` is the contiguous polar prefix in each charge sector, including the rank-one polar part.
* `X*_primitive_j1000.csv` gives every independent rank-one sector through absolute Fourier grade 1,000, including the polar part **again**. Join on `(X,r,d,j)` to avoid duplication.
* `X*_coverage.csv` gives one record per series. `last_j` is the last polar grade written. `last_available_j` also takes account of the primitive file. `three_terms` counts nonzero rational MSW coefficients, including qualified terms. `qualified_grades` lists the absolute grades requiring additional assumptions, separated by spaces. `three_without_extra_assumptions` omits these. The original geometric hypotheses and rank-one modularity apply throughout. `reason` records the first obstruction or the end of the chosen window.
* `X*_rank2_constraint.csv` gives a [separate consequence of the rank-two modular anomaly](RANK_TWO.md). Its predictions are conditional and never enter these direct data or their coverage.

## Lattice and first allowed grade

Write $H$ for the hyperplane class and $k=H^3$. The projection to ordinary projective three-space has one extra coordinate of weight $w$.

| Model | $k$ | $c=c_2 H$ | $e=e(X)$ | $w$ | $\eta(d)$ in order of $d\bmod k$ |
|---|---:|---:|---:|---:|---|
| X5 | 5 | 50 | −200 | 1 | $0,8/5,12/5,12/5,8/5$ |
| X6 | 3 | 42 | −204 | 2 | $0,5/3,5/3$ |
| X8 | 2 | 44 | −296 | 4 | $0,7/4$ |

For $a>0$ set $m_a=(2ka^3+ca)/12$, with $m_0=1$ and $m_a=0$ for $a<0$. Define

$$
P(d)=d/2+d^2/(2k)-\eta(d),\qquad
E_0=rd/2+d^2/(2kr)-P(d),\qquad
M_r=(kr^3+cr)/24 .
$$

The representatives satisfy $0\le d\le\lfloor kr/2\rfloor$ and $\mu=-d\bmod kr$. Write $\delta=\{d^2/(2kr)-rd/2\}$ and $i=j-\lfloor E_0\rfloor$. Then $E=j+\delta$, $\widehat q_0=M_r-E$, $q_1=kr^2/2-d$ and the term in the series is $\overline\Omega\,q^{-\widehat q_0}$. Only $E<M_r$ is polar. The finite tests below give the lower bound $E\ge E_0$. Thus a zero below threshold is different from an open grade. The quintic primitive $d=2$ series first contributes at $j=2$, outside its polar window.

The conversion to integers tests divisibility of $r$, $\chi=\widehat q_0+cr/24+q_1^2/(2kr)$ and the shifted flux lattice. For a divisor $a$ use $u=r/a$, the conjugacy class of $ku^2/2-q_1/a\bmod ku$, and $\widehat q_0/a$. Subtract $\Omega_{\rm lower}/a^2$ from the rational index for each valid divisor $a>1$. The build fails on a missing constituent or a nonintegral result.

## Primitive modular calculation

[primitive.py](primitive.py) uses the rank-one theta and Serre derivative basis of [Alexandrov, Feyzbakhsh, Klemm, Pioline and Schimannek](https://arxiv.org/abs/2301.08066) with its normalization fixed by the polar inputs. In the program's normalization set

$$
\theta_d=\sum_{t\equiv k+2d\bmod 2k} A(t)q^{t^2/(8k)},\qquad
A(t)=
\begin{cases}
(t/2)(-1)^{(t-1)/2}&k\ {\rm odd},\\
(-1)^{t/2}&k\ {\rm even}.
\end{cases}
$$

Start at weight $3/2$ for odd $k$ and $1/2$ otherwise. Apply $D_\nu=q\partial_q-\nu E_2/12$, increasing $\nu$ by two at each step. The columns are

$$
\eta_{\rm Dedekind}^{-4k-c} E_4^a E_6^b D^\ell\theta_d,\qquad
4a+6b=2k+c/2-3-2\ell+[2\mid k],\quad 0\le\ell\le\lfloor k/2\rfloor .
$$

`orders(k)` and `fit(k)` give the exact exponents and coefficients in corresponding order. In addition to the absence of negative absolute grades, impose only the polar vacuum, point and line counts. The rank-one positive and negative charge conventions are related by conjugation. The solver checks uniqueness, every redundant equation and integrality throughout the expansion. No higher-rank modular completion is used.

The line multiplicities $N$ are 2,875, 7,884 and 29,504. [geometry.py](geometry.py) integrates the top Chern class of $\mathrm{Sym}^5 U^\vee$ on the quintic Grassmannian. For a weighted graph, with Chern roots of $\mathrm{Sym}^{kw}U^\vee$ denoted by $x$ and of $\mathrm{Sym}^wU^\vee$ by $y$, take the degree-four part of $k^{kw+1}\prod(1+x/k)/\prod(1+y)$ on $\mathrm{Gr}(2,4)$. The quintic conic count 609,250 is the top Chern number of the quotient of quintics on the plane by conic multiples of cubics over $\mathbb P(\mathrm{Sym}^2 U^\vee)$. The implementation evaluates it by localization with distinct weights.

### Independent rank-one trace check

[free_field.py](free_field.py) expands the fixed actions and insertions of *MSW Worldsheet Construction* directly. It uses neither the theta-basis solver nor its polar normalization. The choices of actions themselves are inputs. Agreement checks their expansions and normalization, and does not establish the uniqueness of the worldsheet construction. The CSV files are read only after the characters have been computed.

The optional check uses `python-flint` for exact integer polynomial multiplication. It was run with version 0.9.0. From the repository root in an environment with that package, run

```sh
python code/python/fixed_msw/free_field.py
```

`--model X6 --grade 36` selects a smaller test. The complete calculation matched **7,007 of 7,007 entries** at $0\le j\le1000$, including every zero.

* X5 combines the nine signed Wilson traces before the oscillator product. For an active block put $u=2m+\sigma$ with a common spin $\sigma$. Average the two insertions $(\pm1)^{\sum m_i}$ to enforce the even lattice. The temporal trace uses $u^2/8$ and the fifth-root phase from $u\cdot w/10$. The spatial energy in units of $q^{1/5}$ is $(5u+2w)^2/40$. The four nontrivial phase multiplicities agree and the code checks this before reducing to integers.
* X6 and X8 use the glued three-block lattice and keep phases in $\mathbb Z[z]/(z^8-z^4+1)$. The difference of the first $k-1$ selected coordinates from the reference fixes the weight. The norm per coordinate in units of $1/288$ is $(6u+ax)^2$, with doubled shift $x$ and phase $z^{bux}$. For each oscillator sector the code retains only integral grades after the shift, pairs the conjugate weights where necessary, verifies reality and divides exactly by the projector normalization. The final Euler product has exponent $k-48$. The charged numerator starts one grade later.
* In both calculations the Euler product is expanded by the pentagonal number theorem. Negative powers use formal Newton inversion. No modular differentiation or coefficient interpolation enters this check.

## Finite support tests

[bounds.py](bounds.py) checks the genus bound $p_a(C)-1\le P(n)$ up to degrees 36, 24 and 18 respectively, including auxiliary curves. The following are sufficient tests. A rejected sector may still be computable with stronger information.

### Genus and hyperplane containment

Cut a Cohen–Macaulay (CM) curve by a general $S\in|H|$ and let $Z$ have length $n$. On this $S$ any hyperplane curve $B$ is integral. A reducible plane quintic would contain a line or conic. A split degree-three or degree-two cover over a line would contain a graph. Their finite sets are avoided by the general $S$. We have $\omega_B=\mathcal O_B(2)$ and $p_a(B)=k+1$.

On $B$ the bound $b(t)$ on sections of a rank-one torsion-free sheaf of degree $t$ vanishes for $t<0$ and obeys $b(t)=t-k+b(2k-t)$ for $t>k$. Through degree $k$ the rows are $(1,1,1,1,2,3)$, $(1,1,1,2)$ and $(1,1,2)$ respectively. A section dualizes to an ideal of length $t$. Use the independent conditions on canonical quadrics on the quintic, the canonical embedding on the sextic slice, and the degree-two pencil on the octic slice. Thus $h_Z(i)\ge b(ki)-b(ki-n)$ on a pencil curve.

`tail` bounds $\sum_{i\ge l}(n-h_Z(i))$, taking $h_Z(i)=0$ for $i<0$. For a largest proper linear cut of length $j$, use the pencil bound on the cut plus the residual tail starting at $l-1$ with next cut at most $j$. Maximality forces the cut to span its hyperplane, giving at least $m_1-2$ conditions from degree one on, increasing by at least one until saturation for the ordinary plane quintic. For a curve with first equation of degree $a$ this yields

$$
p_a(C)-1\le(a-1)n-m_{a-1}+\mathrm{tail}(n,a,n).
$$

Test $a=2,3,4,5$ and use the same estimate at 6 for no equation through degree 5. On $aH$ a semistable ideal gives $an/2+n^2/(2ka)-E_{\min}$. Use the original rank-two threshold for quadrics and the weaker Chern bound $E_{\min}\ge-ka\gamma$ otherwise. An unstable ideal has a residual split with $0<x<bn/a-kb(a-b)/2$ for $0<b<a$ and upper bound $P(x)+(a-b)x+P(n-x)$. With nonconstant global functions subtract an eigenvalue of a nonconstant function. Its image and quotient give the bound $\max_x(P(x)+P(n-x))$ after removing finite torsion. With constant functions a linear equation on the slice lifts. These comparisons give `gap`, the guaranteed genus loss off a hyperplane.

`section_gap` also tests the following refinements.

* On the sextic at degrees 4 and 5 filter the finite slice by $1,z,z^2$ in the weight-two variable. For a nonplanar cut the lengths $u\ge v\ge t$ satisfy $u\ge3$. The tail is at most $u-1+\binom{u-2}2+2v+\binom v2+4t+\binom t2$. Take also every split from nonconstant functions.
* At $2k$ on X5 and X6 the rank-two neutral CM ideal through cost two is the unit up to twist, hence has a hyperplane equation. Check the residual split and the no-quadric bound separately.
* For X5 degrees 18 and 21 and X6 degree 14 test the no-cubic loss, the original quadratic and cubic thresholds, and the possible splits. In a minimal cubic split the component on the quadric still needs a quadratic equation, so subtract its own hyperplane gap.

### Fixed-charge map test

At the test grade put

$$
b=-r/2+d/(kr),\qquad q_* =r^2/4-6(E_0+i)/(kr)-6\gamma .
$$

Use $\gamma=0$ on the [quintic](https://arxiv.org/abs/1810.03434) and $\gamma=2/9,1/3$ on the [sextic and octic](https://arxiv.org/abs/2007.00044) respectively. Only the numerical Chern inequalities are used. When $q_*>\{b\}(1-\{b\})$, test the filtration at a single auxiliary point immediately below this bound. A torsion-free factor of rank $j$ and first Chern class $uH$ has rounded upper bound

$$
Z(j,u)=u/2+\lfloor k(u^2/(2j)-u/2)\rfloor/k-bu+jb^2/2 .
$$

Let $Z_\pm(N,a)$ maximize the sum over decompositions of $(N,a)$ with slopes $>b$ or $\le b$, respectively. For a positive-rank map of rank $N$, torsion degree $t$ and image degree $s$, `maps` tests

$$
1\le N\le r^2/(4q_*),\quad 0\le t<s\le r,\quad 0<a-Nb\le s-t,
$$

$$
L=k[Z_+(N,a)-Nq_*/2]\ge\{k(t/2+bt)\},\quad
R=k[Z_-(N,a+t-s)-Nq_*/2]\ge\{k(s/2+bs)\}.
$$

These are necessary inequalities obtained by adding ordinary Bogomolov bounds on both sides of the map. A surviving unclassified signature blocks extraction. For rank one and full image the two curve degrees $x\le L,y\le R$ obey $y-x=d-kra$ and cost at least $r\min(x,y)+P(|y-x|)-P(x)-P(y)$. When $a=0,x=0$ this gives the desired section. For $a=1$ a hyperplane equation of the complementary curve produces a section in the required orientation.

For a proper image or primitive kernel set $h=d-k(r-1)+x-y$ and $C(h)=m_1+(h^2-kh)/(2k)-\eta(h)$. The upper bound is

$$
\chi(F)\le m_{r-1}+P(x)+P(y)-(r-1)y+C(h),
$$

to compare with $m_r-rd+P(d)-i$. The proper case has $y\le x$. At the middle residue the constant-term gap is at least $k(r-2)/24+\eta(d)/r-i/(r(r-1))$. The square at $r=2$ is treated separately.

For a primitive kernel, the unit must lift. A finite residual obstruction dualizes to evaluation of the dual primitive kernel twisted by one on the cyclic image of the unit. Surjectivity excludes it by CM depth. For the remaining $H^1$ test a nonzero class in degree $k+A$ (or dually $-A$) gives a nonsplit extension with the unit, of degree $A$. Its rank-two energy would be $\eta(A)+c'+k/4-A^2/(4k)$ for CM cost $c'$. Compare with the rank-two threshold in class $A+k\bmod 2k$. A destabilizing quotient of positive degree $x<A/2$ requires $\eta(x)+\eta(A-x)+x(A-x)/k\le\eta(A)+c'$. The degree-zero case splits. `lift_bound` uses this test and the low primitive classifications.

At cost zero these are the unit, line or conic ideal and their duals up to twist. In the neutral class the CM unit is rigid through cost two. At cost one there is no new CM module for a quintic or octic line. A sextic conic, a quintic twisted cubic or a pair of disjoint quintic lines can occur in the other classes. For the pair the exceptional first cohomology occurs at $A=2$. At $(k,A,c')=(5,4,2)$ use the connected elliptic quartic ideal. The small-degree arguments use the primitive classification in *Higher-Rank D4 Counting* and the associated neutral and line calculations. `primitive_eval` uses the degrees of the ideal generators and the sequence $\mathcal O_S(a)\to D_R(a)\to\omega_R(a-1)$ for the dual. Both the divisor and the complementary high row must pass the required evaluations.

### Filtered projection for small ranks

[projection.py](projection.py) adapts the filtered projection in *Higher-Rank D4 Counting* to all three weights. For a general projection forgetting coordinates $x,z$ of weights $1,w$, the CM hull gives a bundle on the plane. Let $G$ denote its surface dual before projection. The plane dual is twisted by $-r-3$. Write $V(a)=(a^3-a)/12$, $N=kr$ and $m=-(r+3)/2+d/N$. The filtered plane terms of rank $n_i$, slope $\alpha_i$ and discriminant $\Delta_i$ obey

$$
2E=kV(r)+rw^2 V(k)-\sum_i n_i(\alpha_i-m)^2+\sum_i\Delta_i/n_i .
$$

A slope gap greater than $w$ would make a destabilizing prefix invariant under $x,z$. For a prefix of rank $g$, degree $u$ and last slope $\alpha$, generate by weighted monomials and saturate. If the successive increments are $a_j$ with $a_0=g$ and total $ks$, test

$$
u+(ks-g)\alpha-\sum_j ja_j\le ksm,\qquad
\sum_{l\le j}a_l\le\sum_{\alpha_i\ge\alpha-j} n_i .
$$

A generator gives a quotient of the weighted binary complete intersection of degrees $kw,s$. Substitute $z=y^w$ and sum the shifted Hilbert functions through shift $w-1$. Ratios to the ordinary binary complete-intersection dimensions are nonincreasing, by growth of a space of binary forms and the dual growth in complementary degrees. The code combines $g$ such vectors. It discards only dominated cumulative vectors. These weaken neither test. The first slope is at most $d/N$, with equality only for one generator on full support.

`plane_norm` uses the plane Euler inequalities on the two neighboring twists. The search joins prefixes of the bundle and its dual at the central slope. It keeps suboptimal predecessors whenever they can still reach the required energy. Empty lists with neither section force a section. Otherwise a first dual term $(1,-1)$ or positive Euler surplus after one twist forces a section of $G(1)$. Its full image must lie on a complementary curve of degree $kr-d$. The hyperplane gap then gives the required section of the original hull. For a proper section `projection_test` tests the primitive remainder and the lifting bound separately.

There are three additional kernel tests. If both $F$ and $G(1)$ have no sections, subtract the unused allowance from the sum of the two first-twist Euler bounds. This leaves at least $h$ independent sections of $F(1)$.

| $(k,r,d,i)$ | $h$ |
|---|---:|
| $(5,3,2,2)$ | 4 |
| $(3,4,2,1)$ | 3 |
| $(3,4,3,2)$ | 3 |

Write $K$ for the kernel of $\mathcal O_X^h\to J\subset F(1)$ with image of surface degree $s$. Then $c_1(K)=-sH$, $1\le s\le r$ and $H\mathrm{ch}_2(K)\ge s[k(r/2-1)-d/r]$. A first factor of degree zero in $K$ gives a constant relation. A first factor of degree $-1$ and rank at least two has linear Plücker coordinates. A constant span gives at most one section on a primitive support by restriction to the pencil curve. Otherwise, since no quadratic relation holds among the ordinary coordinates, the linear space in the Grassmannian either fixes a vector or comes from a row of at least three independent linear forms. This gives an ideal mapping into $F$ with finite base locus except possibly for one quintic line. Depth handles a finite base locus. For the line, a proper image violates slope and full image costs at least three.

For X5 use the strengthened quintic bound in the charged calculation. At absolute slope $x\le1$ the upper bound on $H\mathrm{ch}_2/(5\,\mathrm{rank})$ is $x/2-\min(v,1/8+2v/5,2/7)$ for $v=\min(x,1-x)$. At $s=3$ the semistable upper bound is 3. The split $(3,-2)+(1,-1)$ gives at most $1+5/2$. Both are below $11/2$. Smaller $s$ is excluded by the same test. On X6 ordinary Bogomolov excludes $s<4$ and at $s=4$ gives at most 9. Equality requires $d=3$ and factors $\mathcal O(-1)^2,\mathcal O(-2)$. Then $J$ is CM, and $\chi(J)=19$ while $\chi(F(1))=20$. The difference would be a finite quotient, impossible by depth.

## Evaluation at a fixed polynomial

The original cells `D`, `L` and `S` use direct geometry, an exceptional local presentation and the connected matrix stack respectively. `F` denotes the extension by the section and evaluation tests. `Q` and `H` use the regular marked incidence argument below. `J` uses the local arguments below for missed evaluations on a graph, the two pair calculations, generated pencil quotients and quintic degrees seven and twelve. `Y` includes the first pair of nonzero curve degrees, the marked pairs and the longer series at [degree zero](PAIR_PROJECTION.md) with its [degree-two pair](TWO_PAIRS.md), [degree one](CHARGED_PAIRS.md) and [degree two](RIBBON_PAIRS.md), plus the [next three quintic intervals](QUINTIC_PAIRS.md), [the sextic pencil calculation](SEXTIC_PAIRS.md), [the octic graph calculation](OCTIC_PAIRS.md), [marked pencil poles](MARKED_POLES.md), [skew pairs on X5](SKEW_PAIRS.md), [the sextic ribbon pole](SEXTIC_RIBBON.md) and [octics with up to five pencil marks](OCTIC_POLES.md), including the missed evaluations. `V` uses the calculations in [the octic note](OCTIC.md). `G` treats complementary matrices on a graph, an elliptic curve or the double cover. Their absolute grades are also listed in `marked_incidence_grades` so that these arguments can be tested separately. `I` uses the conjugate surface ideal and the explicit local tangent calculation on isolated curves. All signs use the original identification of the fixed MSW index with the signed sheaf count. None of the deformation arguments is a formal verification in Lean.

### Maximal curves

Write $d=ka+h$ with the nearest multiple, choosing $h=-1$ at an octic tie other than $d=1$. Let $s=m_1$, $b=m_a-m_{a-1}$ and $V=m_r-rd+P(d)$. For a complete intersection use $\mathrm{Gr}(2,s)$ when $a=1$ and a projective bundle of vector rank $b$ over $\mathbb P^{s-1}$ when $a>1$. For $h\ne0$ the residual curve has degree $\ell=|h|$ and is a rigid line or quintic conic. At $a=0$ take this curve alone. At $a=1,h<0$ take $\mathrm{Gr}(2,z)$ for $z=s-\ell-1$. Otherwise take a hyperplane through the residual curve, followed by a projective choice of vector rank

$$
L_0=b+\max(0,(a-1)\ell-1)\quad (h>0),\qquad L_0=b-a\ell-1\quad(h<0).
$$

These spaces parametrize inclusions on the primitive support. The exceptional Grassmannian avoids counting the same pencil twice. At the first level multiply the Euler number by $V$ and the sign $(-1)^{\dim(\mathrm{base})+V-1}$. The middle rank-two case instead has two sections. [fixed_quiver.py](fixed_quiver.py) excludes positive dimension deficiency by inclusion and exclusion on flags, divides by the two general linear groups and takes the connected logarithm at that single slope. `quiver(s,n)[n][0]` gives the rational index.

### Finite modifications

Set $p_j=[t^j]\prod_{l\ge1}(1-t^l)^{-le}$, the point Euler numbers. For the neutral sector use $(-1)^{m_r-1}(m_r-i)p_i$ whenever the hull and evaluation tests hold. For a length $n>0$ scheme the maximum degree needed for a standard monomial is bounded by

$$
\max_{0\le j<\min(k,n)}\left(wj+\lfloor n/(j+1)\rfloor-1\right).
$$

Indeed the exponent of the extra coordinate is less than $k$. Every divisor of a standard monomial is also standard. Work on an ordinary affine chart meeting the finite support. For a rigid graph use its ideal generated by the ordinary linear equations and the graph equation of weight $w$. On X6 the quotient by the linear equations is the residual elliptic double cover with twist $-2$. Degree $r-2$ evaluates on every length $i<2(r-2)$ there. On X8 it is the conjugate graph with twist $-4$, requiring $i\le r-3$. For X5 only linear equations are needed. The graph factor is $N/(1-t)^2$.

For clarity, use the CM hull $D_C=\mathcal Hom_{P_r}(I_{C/P_r},\mathcal O_{P_r})$ on the degree-$r$ surface. The curve has genus loss $\alpha=P(d)+1-p_a(C)$ and the quotient $D_C\to Q$ has length $i-\alpha$. Apart from the explicitly separated cases $2P(x)<rx$ for $1\le x\le d$, so the section is unique up to scale. The determinant lifts the surface, $H^1(I_C(r))=0$ lifts the section by duality, and CM duality recovers the curve ideal. These arguments work over small extensions as well.

The unit in $Q$ has image $\mathcal O_Z$ of length $z$. The remainder is a quotient $B=L/A$ of $L=\omega_C(-r)$ of length $v=i-\alpha-z$. Write $h(U,W)=\dim\operatorname{Hom}(U,W)$. The Euler number of the support and lifts over $Z,A$ is

$$
V-i+h(I_Z,B)-h(A,\mathcal O_Z).
$$

Indeed present $L$ locally by a matrix with $b$ columns and $b-1$ rows. The square presentation of $D_C$ adds one row for the support equation. Let $J$ be the kernel of the $b-1$ generators mapping to $B$. A lift is a map $J\to\mathcal O_Z$ restricting on the columns to the negative support row. This imposes $bz-h(J,\mathcal O_Z)+h(A,\mathcal O_Z)$ conditions on a vector space of dimension $V-\alpha$ when the high row evaluates onto the restricted ideal. The remaining choices are affine. Apply the two Hom sequences and finite-length duality to get the displayed formula.

The two Hom terms cancel in the same incidence. A nonzero map $I_Z\to L/A$ up to scale has kernel $I_{Z'}$ and image $A'/A$. Invert its isomorphism on the image to obtain a nonzero map $A'\to\mathcal O_{Z'}$ with kernel $A$ and image $I_Z/I_{Z'}$. This is reversible, preserving $z+v$. Thus for the signed curve-and-mark count $B_c$ at $c=\alpha+v$ one obtains

$$
\overline\Omega_i=(-1)^{V-1}(V-i)\sum_{c=0}^i p_{i-c} B_c .
$$

For $\alpha=0$ and a smooth rigid rational curve, $B_c=c+1$ per curve. Direct point weights can also be checked with the point calculation of [Behrend and Fantechi](https://arxiv.org/abs/math/0512556) and the smooth rigid curve Quot calculation in [Ricolfi, Theorem 4.1](https://arxiv.org/abs/1610.08403). Only the Hilbert and Quot geometry is used here.

### Local sign test for the regular marked incidences

This is the length-at-most-two version of the deformation test used in the longer X10 calculation. Let $F\subset D$ have quotient $Q$ of finite length, with $D$ simple CM on a smooth hull chart. In local volume coordinates let $T_Q$ be the infinitesimal translations and shears of the point module. The sufficient test is surjectivity of

$$
\operatorname{Ext}^1(D,D)\oplus T_Q\longrightarrow\operatorname{Ext}^1(D,Q),
\qquad (a,b)\longmapsto\rho_*a-\rho^* b,\qquad \rho:D\to Q.
$$

To see the test, lift $F$ across a small extension and choose any lift of $D$. Modulo changing the latter, the obstruction to lifting the inclusion maps to $\operatorname{Ext}^2(Q,D)$ and pairs trivially with $\rho_*\operatorname{Ext}^1(D,D)$. Its pushforward to $\operatorname{Ext}^2(Q,Q)$ is the obstruction to lifting $Q$, by squaring a lifted mapping-cone differential. In a Koszul resolution for three commuting matrices this obstruction consists of their lifted commutators. The trace pairing with a shear vanishes by $\operatorname{tr}(Y^j[Y,Z])=0$. Duality and surjectivity kill the obstruction. The two groups $\operatorname{Hom}(Q,D)$ and $\operatorname{Ext}^1(Q,D)$ vanish by depth, giving uniqueness up to the isomorphism over $F$.

For a square presentation of size $b$ and a quotient of length $n$, the $bn$ generator entries and $bn$ equations cancel in the signed dimension. The test is exactly the surjectivity of the equations after allowing the hull to move, changing generators and adding shears as smooth parameters. The remaining point chart is the commuting triple with the frame removed. Its intrinsic sign factor is $1-\chi(\mathrm{MF}(\operatorname{tr} X[Y,Z]))$ by the [critical-locus formula](https://arxiv.org/abs/math/0507523). For a cyclic length at most two the point scheme is smooth of the expected even dimension after the frame correction. At the split length-two module the traceless potential is a determinant of order three with Milnor fibre of Euler number zero. Both give factor one. For the larger neutral and graph windows the point or rigid ideal version gives the integrated sign. Evaluation makes the supports a projective bundle over the point or curve-ideal incidence. One may use the conjugate representative $I_{W/P_r}$ in those two cases.

The high row of the presentation supplies all relations on the cyclic bottom image. Modulo that image one needs surjectivity for the curve generators on $B$. The following checks explain the flags `Q` and `H`.

* For a complete intersection the two low equations are the two defining forms of the curve. For an ordinary separated pair, or for one point, they evaluate independently. A vertical length-two scheme imposes only one condition on linear forms. Its locus in $\mathrm{Hilb}^2 X$ is smooth of codimension three. For X6 it is $X$ by residual length one in a triple fibre, and for X8 it is the base $\mathbb P^3$ by the full double fibre. Scheme-theoretically these are exactly the loci on which all ordinary coordinate differences vanish. Their three differentials span the missing linear conditions. Two independent linear forms therefore give two independent missing equations when needed. For a second form of degree at least $w$ there is no missing equation. Nonlinear second forms below weight four on X8 are kept separate at length two. Motions of one or two points on a smooth threefold, including a double point with its tangent, are supplied by translations and trace-free linear motions.
* For a smooth rigid small curve the same motions give the two normal directions on every mark. A residual plane quartic is allowed to be singular. Vary the quintic through the line in a chosen plane. The residual quartic varies freely, so the incidence over the relative Hilbert scheme of at most two points in that plane is smooth of the expected dimension for a general quintic. The marked family is transverse also at singular members.
* For the hyperplane reduction let $S$ be the unique hyperplane, $K=\mathcal Hom_S(I_{C/S},\mathcal O_S)$ of degree $d$. The sequence $\mathcal O_S\to K\to\omega_C(-1)$ identifies a low mark with a quotient of $K$ on which the chosen section vanishes. Section evaluation supplies those vanishing conditions. It remains to check the primitive relations. At CM cost zero or one and with positive marking length, the primitive hull is a unit, a small curve ideal or its dual up to twist. These rigid curves are smooth, possibly disjoint. At CM cost two there are no marks left, so one uses the intrinsic primitive index itself.
* For an ideal, a cyclic quotient is a lifted subscheme in the blowup along the small curve $R$, projecting isomorphically onto its length-one or length-two image. Work first inside the **ambient** hyperplane through $R$. The blowup of this smooth ambient space along $R$ is smooth. The strict-transform equation of $X$ evaluates freely on these lifted schemes. In fact the ambient ideal generators together with the complementary degrees in the hypersurface equation supply a unit on each chosen lift and separate two points or a tangent. The generators are ordinary linear forms and quadrics for lines, conics, twisted cubics and skew lines, with a graph equation of weight $w$ where needed. The available complementary degree is at least $w$. One can also work chart by chart with an invertible generator and the ratio of the other generator to it.
* For the dual, use normal equations $a,b$ of $R$ in the ambient hyperplane and write the hypersurface equation as $ap+bq$. Locally the quotient in the chart with unit generator has equations $p=bt,\ q=-at$ after choices of sign. The coefficients $p,q$ vary independently on the marked scheme. In the other chart write $b=pt,\ a=-qt$. At $t=0$ the two normal motions suffice, also over a curvilinear scheme by reduction at the closed point. At a split quotient of length two one needs all four entries $a,b,p,q$ to vanish. Two normal motions and the two coefficient variations are independent. The same four-entry test applies to the ideal.
* These universal incidence checks descend to a general $X$ by generic smoothness in characteristic zero. The small curves deform with the generic equation and are isolated and reduced for that equation. The nonsplit two-point case needs only the ordinary motion of a curvilinear subscheme. The split case needs translations and variations of the defining equations. Thus the test uses the allowable local motions also when the primitive quotient is noncyclic.

For the hyperplane contribution put $L=m_1+P(d)-d$ and $\ell=\min(d\bmod k,-d\bmod k)$. The primitive section dimension is $L-\alpha$ by the vanishing tests. Imposing the low mark leaves $L-c$. The high section dimension before marking is $V-\alpha$. The two shifts by $\alpha$ cancel in the parity, giving

$$
B_c=(-1)^{L-1}(L-c)h_{1,\ell}[\lfloor E_0(1,\ell)\rfloor+c].
$$

The same vanishing tests lift the hyperplane and the complementary section over infinitesimal extensions. This explains why an intrinsic primitive index suffices at cost two even without a smooth primitive CM chart there.

### Small curve counts

Let $C$ count conics, $T$ quintic twisted cubics and $U=\binom N2$. For a fixed rigid line the length-two point factor is $B=p_2+2e+3$. In the following table the primitive coefficients are entries of the series computed above, including their signs.

| Model and degree | $B_0$ | $B_1$ | $B_2$ |
|---|---:|---:|---:|
| X5, 2 | $C$ | $2C-U$ | $3C-4U-2N$ |
| X5, 3 | $C$ | $-T$ | $NC-2T$ |
| X5, 4 | $3N$ | $(e+2)N$ | $h_{1,1}[3]-BN$ |
| X6, 2 | $N$ | $-C$ | $U-2C$ |

Here $C=h_{1,1}[2]+(e+2)N$ on the sextic and $T=h_{1,2}[3]+(e+2)C-U$ on the quintic. These are fixed primitive incidences. A conic or twisted cubic is rigid by the generated restriction of the hypersurface equation on the parameter space. Two disjoint lines have a unique spanning three-space on the quintic. The residual quintic plane cubic and the residual sextic double cover over a projected line are smooth elliptic curves, so their positive symmetric powers have Euler number zero. The disjoint line and conic contribute $NC$ in degree three. A ribbon on a rigid line of smallest possible characteristic comes from a surjection $\mathcal O(1)^2\to\mathcal O(1)$. Its choices form $\mathbb P^1$ and its normal bundle has just the one tangent direction on the nilpotent part, hence the term $-2N$.

For degree four the residual plane quartics have parameter space $\mathbb P^2$ per line. The once-marked family is the blowup along the line. At cost two also allow a rigid elliptic quartic, a complete intersection of two quadrics in its span. In the primitive calculation a length-two quotient of the line ideal generically leaves one hyperplane. When the three linear equations have image of rank one it leaves two, and the extra choice is precisely the length-two scheme on the residual quartic. The rank cannot be zero since the linear equations generate the ideal. The marked family is transverse as above. Thus removing the ordinary factor $BN$ leaves exactly the sum of the elliptic quartics and the twice-marked plane quartics.

For a complete intersection take zero, one or two marks on the threefold and then the defining equations through the marks. A length-two vertical fibre has Euler multiplicity $0,e,4$ respectively. It decreases the linear rank from two to one. The second rank drops only below degree $w$. This gives `intersection`, including the pencil Grassmannian when the two degrees coincide. The program also compares with the hyperplane reduction when both computations apply.

## Marked square, flag S2

[marked_square.py](marked_square.py) computes the third coefficient at $r=2,d=k$ by a connected count at one reduced Hilbert polynomial. The fourth coefficient uses the odd-characteristic calculation [with three marks, flag S3](THREE.md). We retain the label S2 to distinguish the two-mark values. They were originally conditional on the marked chart. The projection and deformation tests and the separate flag count below remove that additional hypothesis.

### Why the hull is a square

The threshold is $E=k/4$ and the two marks give $\chi=2s-2$ with $s=m_1$. The CM hull has the same slope $-1/2$ and is slope semistable. Its normalized dual has slope $-3/2$ so cannot have a section, even on a proper subsupport. The sectionless plane lists are empty up to cost one. At cost two there is only one list, with zero slack,
$$
 (2,0),(2,-2w),\ldots,(2,-2(k-1)w).
$$
The top bundle $A$ is a saturated subsheaf of a bundle on the plane, hence locally free. It has no maps to the unit. Indeed a nonzero map would have degree-zero image by semistability and the saturated kernel would be the unit, contradicting absence of sections. All lower plane factors are sums of the indicated line bundle by the discriminant equality. Thus neither remaining coordinate can take $A$ out of itself. Even the maximal drop $w$ would require a map from $A$ to the unit. This contradicts slope semistability on the threefold. The hull has a section.

For a full section the CM curve has degree $k$ and loss at most two. The off-hyperplane gap is four on every model. On a containing hyperplane its ideal twisted by one is primitive and neutral. The primitive sectionless lists through loss two are empty, so this CM module or its dual has a section. Degree zero forces an isomorphism by depth. The curve is a linear pencil and the full hull has cost zero.

For a proper section the image is the unit of a hyperplane. A saturation gain in dimension one would violate slope semistability and a gain only at points is impossible by depth. The quotient is primitive neutral. At least one of the two losses must be a point removed from the unit, since its characteristic $s$ would otherwise destabilize. Thus the primitive quotient is either a unit or a unit with one point removed. In the latter case an extension by the first unit cannot be CM. To see this, write the units as $\mathcal O_H,\mathcal O_S$ and the quotient as $I_{p/S}$. Every extension pulls back from $\mathcal O_S$. The map $\operatorname{Ext}^2(k_p,\mathcal O_H)\to\operatorname{Ext}^2(\mathcal O_S,\mathcal O_H)$ is injective, since the dual map evaluates linear forms at $p$ when $p\in H$, and the source is zero otherwise. The pullback has finite colength one in a CM module. This proves the assertion.

The resulting CM hull is a square of linear forms $\mathcal O_X(-1)^2\to\mathcal O_X^2$, by the pencil presentation or the extension of units. These presentations lift with the hull by vanishing of first cohomology of the hull and rigidity of the free kernel. The quotient of the hull by the original sheaf is a length-two module. A proper quotient in dimension two has a generated rank-one image on a hyperplane, hence slope at least $-1/2$ and equality only for a unit. Equivalently its kernel comes from a one-dimensional subrepresentation of the square. Every such line must receive at least one mark, and this suffices for semistability. A common kernel or common image line gives zero determinant. These exhaust zero determinants of two-by-two linear squares, as one sees by evaluating the determinant on the span of the coefficient matrices.

### Germs at the two marks

With two independent generator values in the length-two module, varying each column supplies all relations, even at the split module. With dependent values the module is cyclic and the same holds unless the ordinary linear forms have evaluation rank one. This last condition is exactly the vertical locus of the regular incidence calculation. Normalize the generator values to $(1,0)$. The two entries of the first row are independent linear forms through the projected point. A dependence would give an unmarked subrepresentation or a zero determinant. Varying the vertical length-two scheme in the three directions normal to the vertical locus gives both missing values independently. This uses the scheme-theoretic description by the three ordinary coordinate differences, including at ramification.

The local deformation test for finite quotients therefore applies to the whole stack. It also works with automorphisms, since the two vanishings from depth give uniqueness of lifts up to isomorphism over the sheaf, and automorphisms extend to the CM hull. In the cyclic case the stack is smooth of dimension $4s-4$. At the split module the smooth ambient stack of the trace chart has dimension $4s$. Its nonconstant potential at the origin is the determinant of three traceless matrices viewed as three vectors. Its Milnor Euler number is zero, for instance by scaling two columns oppositely. Hence the stack Behrend function is $+1$ throughout, including all extensions at this polynomial.

### The fixed-polynomial logarithm

Here $q$ denotes the affine-line class and $G(l)$ the class of $\mathrm{Gr}(2,l)$. Independent generator vectors leave a space of dimension $2s-2$ for each column. After quotienting the columns, start with $G(2s-2)$. Write $\delta$ for the evaluation rank of linear forms on a cyclic length-two quotient.

| Position type | Excluded common image | Automorphism class of the quotient |
|---|---|---|
| Two distinct points | $2G(s-1)+(q-1)G(s-\delta)$ | $(q-1)^2$ |
| Curvilinear | $G(s-1)+qG(s-\delta)$ | $q(q-1)$ |
| Split at one point | $(q+1)G(s-1)$ | $[\mathrm{GL}_2]$ |

For dependent generator vectors exclude a common marked kernel line. The first row then spans a two-plane in the kernel of evaluation. The second row is a graph, with the scalar multiples removed. Its contribution for a cyclic quotient is $(q^{2s}-q)G(s-\delta)/(q(q-1)^2)$.

To take the connected coefficient, subtract one half the stack of flags of two equal-polynomial primitive factors. A factor is a hyperplane with a point removed. At a fixed point its class is $[\mathbb P^{s-2}]/(q-1)$. The extension fibre has class $q^{s-2}$ for different points and $q^s$ for coincident points. Indeed compute the dimension of $\operatorname{Ext}^1$ minus that of Hom from one off-diagonal block at the direct sum. There are $s$ matrix variations, two changes of row and column basis, and one quotient value paired with one relation. For coincident points add the three tangent coordinates and subtract the change of point basis. The trace equations have zero differential at the split point. This is a count of the flag fibre at the given polynomial. No slopes are varied.

For unordered distinct points the two flag orders cancel the half. One may compute on the ordered cover and divide by two at this residue. The transposition term has at worst a simple pole because swapping two scalar groups gives denominator $q^2-1$, and the trace at one on the base vanishes by freeness. At coincident points subtract half a flag at the split module. A curvilinear module contributes only a simple pole. The double poles cancel at both position types. Taking the negative simple residue gives weights
$$
\begin{array}{c|rrr}
s&\text{distinct}&\text{one point, including tangents}&\text{vertical increment}\\\hline
5&-72&-131&-24\\
4&-24&-183/4&-12 .
\end{array}
$$
Multiply by $\binom e2,e$ and the vertical Euler number, respectively. The latter is $0,e,4$ on X5, X6 and X8. `fixed_log` implements this calculation with ordered column frames and the explicit extension stack. The older derivative calculation in `weights` gives the same result. It absorbs the two extension powers by multiplying the cyclic and split terms by $q^{-2s+2},q^{-2s}$ and the product by $q^{-s}$. These changes leave the simple residues unchanged precisely because the double poles cancel in each case.

## Additional local hypotheses

The following sections record the original local models. Later arguments check the additional hypotheses at the grades included in these tables. The coverage field `qualified_grades` is reserved for grades that still require an extra local assumption. It is empty in this release. The common assumptions on genericity and the geometric interpretation apply to every row.

### Isolated quadric calculations, flag L2

[low_rank.py](low_rank.py) treats exceptional low charges. This section records the original L2 formulas. The neutral three-point rows use the alternating-net calculation and flag J. The [two-section calculation](#rank-two-with-two-generated-sections-flag-g), [residual lines](#rank-two-residual-lines-with-two-marks-flag-g) and [marked cubic](#the-marked-rank-two-cubic-on-x5-flag-g) establish the charged two-column counts with flag G. No L2 entry remains in these exports.

A quadric through $W$ of degree $d$ has a projective space of equations with Euler number $m_2-2d-\chi(\mathcal O_W)+h^1(I_W(2))$. Use this actual incidence for $I_{W/P_2}(1)$. For another presentation with a plane of columns in a fixed relation space, **delete the zero determinants**. The two spaces are counted at the same polynomial. The program keeps the projective excess and the deleted families visible in separate variables.

For three neutral points the excess on X6 is four, from a full triple fibre. Add $\mathrm{Gr}(3,6)$ with its four zero determinants removed in Euler number. The wedge chart has weight $(-1)^{9+a}$ at radical dimension $a$. All twenty coordinate planes have rank zero or two, giving positive integrated sign. On X8 the exceptional flags are a double fibre followed by another point. Their Euler number is $4e+2e$, since the fibre has three normal generators at a point on it. The extra planes with one mark give $3\binom52 e-6e$. Use the overall sign $(-1)^{m_2-1}$, including the parity of the three marks. For one mark on the X8 graph the ordinary Euler factor is $6(e+2)+2$ and the moving planes give $\binom52-2$ per graph.

For two distinct line targets, let $a=m_1-2$. Both projections of the column plane must be nonzero. With $G$ as above the numerator is $G(2a)-2G(a)$ over $(q-1)^2$, normalized by $q^{-(2a-3)}$. The constant numerator is $a^2$. Subtract the product of the two primitive normalized projective spaces and take the negative simple residue. This gives $-a^2(a-1)$ per unordered pair. Identical targets instead use the connected square with $a$ arrows. Write

$$
D_a=-a^2(a-1)U+\overline K_{a,2}N .
$$

The following cases then use these strata.

* X5 at $(d,i)=(2,2)$ gives $-8(BC-(e+4)U-2N)-6NC+10T$. The last two terms come from an injective projection with a nonzero second map up to scale and from $\mathrm{Gr}(2,5)$ respectively. The exceptional conic quotients are length-two divisors on a residual elliptic cubic. Both this locus and the elliptic pencils have Euler number zero.
* X5 at $(3,1)$ gives $-8(T-eC)+2C+D_3+(15-2)C$. The jump is a point on the residual conic, and the deleted planes have a common direction in the two equations of its plane.
* X6 at $(1,2)$ gives $-6BN+D_2+6C-4N$. The ranks on the smooth elliptic residual curve are constant except at $A=\mathcal O_R(1)$ in $\operatorname{Pic}^2 R$. Away from it the Euler factor is $6-2$ after deleting a projective line. At the jump use the local critical model $t\,z\cdot y+y^t Q|_U y$ with Picard coordinate $t$, extra relation coordinate $z$, and determinant form $Q$ on the ordinary four-space. The ordinary planes give $-(6-2)$ by the coordinate-plane test. A plane using the extra direction meets the four-space in a line. Its isotropic locus has Euler number four, its complement zero. The transverse product with a square has Milnor Euler number zero, giving the remaining $-4$. The [elliptic potential](#the-elliptic-potential-on-x6) below derives this chart.

For the remaining four two-mark rows a residual rational curve $J$ meets the original curve $C_0$. For each residual support let $b$ be the Euler number of the choices of plane, $u$ the integrated $e(C_0)$, $t$ the Euler number of contact incidences and $v$ the vertical excess.

| $(k,d)$ | $b$ | $u$ | $t$ | $v$ | Point flags | Pencils | Fibre family |
|---|---:|---:|---:|---:|---:|---:|---:|
| $(5,3)$ | 1 | 0 | 6 | 0 | $20e+20$ | 10 | 0 |
| $(5,4)$ | 3 | $e+2$ | 4 | 0 | $30e+30$ | 15 | 0 |
| $(3,2)$ | 1 | 0 | 4 | $e+2$ | $12e+12$ | 6 | $4(e+2)$ |
| $(2,1)$ | 1 | 2 | 4 | 2 | $12e+20$ | 6 | 8 |

A first quotient at a point of $J$ followed by one further quotient has Euler number $f=2((e+2)b+u)-t$. At the first point the kernel adds two generators off the original curve and one at a contact. Double divisors on $J$ add $2b$. Thus the excess is $f+2b+v$. For the deleted planes the direction is in $\mathbb P^1$. Off $J$ the number of marks is two with two more on $C_0$. On $J$ it is four with one more at contact. Integrating gives $2((e-2)b+u-t)+8b+t$. The coprime quadratic pencils delete $2b$ and the vertical maps delete $v$. The vertical bases are the blowup of X6 along the graph with the strict elliptic residual removed, and ordinary three-space minus a line on X8. This gives the identity checked in `residual_marks`.

For the X5 point flags the evaluation kernel has dimensions 4 and 3 off and on the conic, or 5 and 4 off and on the line. A second direction contributes 5 or 6. When the distinguished direction vanishes include all 15 or 21 planes on that curve. On X6 the ranks on the complement, residual curve alone, line alone and intersection give weights $12,16,18,22$. On X8 they give $12,18,16,22$. For X5 degree three one must also impose the subobject test on both line components. For distinct targets this gives $20(e-4)+4(10+6+18)$, and for a repeated target $5(e-2)+2(3+15)$. The last terms 18 and 15 are nonzero graphs modulo the relative scalar or the shear at a vanishing column direction. Each of these two types has four further choices from a line and point or ribbon direction and point, with negative sign. The ordinary ideal factors for the four rows in order are

$$
7(p_2 C-(e+2)T+NC),\quad
7(h_{1,1}[3]+(e^2+2p_2-3)N),\quad
5(U-(e+2)C+p_2 N),\quad 5BN .
$$

Add the marked families per conic in the first row and per line in the other three. In particular the quarter contributions in the rank-two data arise from the equal-polynomial logarithm and the charge-lattice conversion.

### First losses of section independence, flag B

The original flag B assumed both completeness of the listed strata at the stated loss and the indicated signed weights at nontransverse intersections. In particular a smooth piece alone would not justify exporting a coefficient. `first_boundary` handles only the stated exceptions to the ordinary hyperplane test. The special cases separately marked J have a direct argument below.

* **X8 in degrees four and six at loss two.** The hyperplane calculation for two marks retains the actual rank of both low rows on each of the four vertical pairs in Euler number. Off the hyperplane the models are full inverse images of skew lines or a degree-three curve with a Hilbert–Burch presentation. For skew lines use the Euler number 3 of unordered skew pairs. Double lines with the same Hilbert polynomial have an isomorphism of two-dimensional spaces up to scale, of Euler number zero. For cubics enumerate the monomial three-spaces of quadrics with no common factor and two linear syzygies. The test is that the twelve products by the variables give ten distinct monomials. There are 46 such spaces. The calculation assumes the signed incidence extends over the degenerations and the dependent vertical marks.
* **A residual curve at the first missing evaluation.** For $d=2k+1$ at $i=1$, $d=3k+1$ at $i=2$, and $(k,d,i)=(3,8,2)$ put $d=ak+\ell$. The model for the extra curves is $I_C=H I_R+(T_a)$ with $T_a\in I_R$ and $H\nmid T_a$. Here $R$ is the graph for $\ell=1$, and the residual elliptic curve for $(k,d)=(3,8)$. The degree-$ak$ part lies on $H$. The dimension for $T_a$ modulo $H I_R(a-1)$ is $b-\ell$ with $b=m_a-m_{a-1}$. The deleted choices for $H$ through $R$ have Euler number $(s-2)h$, $h=a$ for a line and $h=2$ for the elliptic case. The missed direction in evaluation of $D_R(a)$ is the canonical quotient on the line or the special degree-two pencil on the elliptic curve. These marks restore $(s-2)h$. Add $(-1)^{s+b-\ell-2+i}Ns(b-\ell)$ to the last $B_i$.
* **Degree $k+1$.** Here the low sections are just the unit times the hyperplane sections. With $z=s-2$, the first missed direction along the graph has Euler number $2z$. A disjoint pencil curve adds one. Subtract $N(2z+1)$ from the regular $B_1$. At the second loss let $Y=(2,-2,0)$ be the Euler number of the base locus over a projected line and $J=(2,4,4)$ the extra generator incidences in X5, X6, X8 order. A first primitive quotient has factor $M=(z-1)e+Y+J$. The code verifies it with the primitive series, adding the sextic conic when appropriate. For two marks first force a quotient along the graph that kills the unit. The next quotient contributes $2M+2z-J$, the double divisor contributes $2z$, and the cyclic vertical failure contributes respectively $0,e-Y,z$. On the sextic the ordinary vertical count off the projected line is $e-Y$. Over the line the lost simple points and the four singular lifts cancel after integrating the hyperplanes. Off the hyperplane the marked disjoint line and pencil have factor $e-Y+2$. The nilpotent cases use coprime pairs in the quotient of $\mathcal O_R(-1)^2$, with Euler number zero. Subtract $N$ times the sum of the listed factors from $B_2$. The [two-mark calculation](#two-marks-on-a-graph-pencil-flag-j) below supplies the local argument in this orientation. The additional complementary contribution in rank four on X6 is kept separate.

### A pencil subcurve with a small residual quotient, flag P

[pencil.py](pencil.py) concerns X5 at degrees 7 and 8 and X6 at degree 5. Flag P originally recorded an additional pencil hypothesis. The [rank-three calculation](#complementary-pencils-in-rank-three-flag-g) treats the last row that carried P. The later section on generated pencil quotients treats the regular opposite-row cases of quintic degree eight and sextic degree five under flag J. The first loss in degree seven is also treated separately below. The extra hypotheses of P are that the pencil subcurve and the residual types listed below exhaust the exceptional loci, that the displayed compactifications give their signed dimensions, and that the same signs extend to the incident marks and singular intersections. In particular the argument does not establish a general formula for singular or nonreduced curves.

Let $B$ be a pencil curve cut by two independent linear forms. For $d=k+q$ a CM curve containing $B$ gives a pure quotient

$$
I_B\longrightarrow A(-1),\qquad \deg A=q,\qquad \chi(A)=-P(q)+\alpha .
$$

The two generators of $I_B$ generate $A$. Their single Koszul relation requires a linear relation between these sections. A one-dimensional span gives the planar configuration. For independent sections retain only a relation whose two linear entries are independent. Conversely the kernel of this map recovers the curve. The pencil is unique in the ranges used. Two plane quintics in distinct planes have at most a line in common. Distinct projected lines on the sextic meet at most in a point.

One way to detect the pencil is a section of $\omega_C(-2)$. Its image on its CM support of degree $x$ requires $P(x)\ge x$. Only the full pencil can do this at the nonplanar losses considered here. For a connected curve with constant functions, compare the Hilbert function in degree two with $2d-P(d)+\alpha$. For X5 degree 8 a spanning cut has at least six quadratic values. For X6 degree 5 it has at least four, since the linear values already span three dimensions and the weight-two coordinate occurs. For X5 degree 7 at loss one, five quadratic values on the cut suffice. For degree seven at loss two see the [quadratic slice argument](#quintic-degree-seven-at-the-second-loss-flag-j) below. The corresponding restriction uses the small-curve argument for the quintic cubic charge in the earlier local calculation. When functions are nonconstant, also check the equality splits in the genus bound.

For a simple residual with its generating pencil fixed, let $p$ be the rank of multiplication by the ordinary coordinates, and $z$ the number of independent linear forms through its support. The relation space has dimension $n=2s-p$. Dependent entries account for $2z$ in Euler number, giving $(-1)^{n-1}(n-2z)$ when the parameter base is zero dimensional. The sign in $B_\alpha$ also includes the parity of the lost high sections. The simple relations used below have odd dimension at loss one and even contribution to the total parity there. In `simple` the degree-seven simple term has its sign adjusted for this shift.

At cost two in degree 8 on X5 there are the following corrections to the regular primitive expression. A mark on the twisted cubic loses a direction at each point. Its independent presentation uses $(p,z)=(5,1)$. A line and conic have disjoint spans, with $3\cdot2$ choices in Euler number and odd dimension. The elliptic pencils have constant relation rank and Euler number zero. The total correction is $5T-6NC$. For X6 degree 5 the corresponding conic mark and relation $(4,1)$ both contribute $-2C$. Two lines give $4U$. At the special degree-two bundle on each residual elliptic curve the extra relation gives an affine family of Euler number one. The repeated-line target contributes a second copy of $N$. The correction is $-4C+4U+2N$. See the revision below.

For X5 degree 7 the cost-one conic has $2(s-3)$ missed marked directions on the ground family and two independent relations per conic. The skew pair family is the blowup of $\mathbb P^2\times\mathbb P^2$ at the pair of equal hyperplanes. Its exceptional $\mathbb P^3$ is the dependent limit. Count $-12U$ and undo the $-3U$ already in the primitive expression. A repeated line contributes $-3N$, so add $6C-9U-3N$. At cost two the corrections are as follows.

* For a conic the two possible low hyperplane directions have fixed base of Euler number $-4$ and six extra generator incidences. Thus $M=e-4+6$. The ground marked excess is $2M+8-6$. In the cost-one independent family the pencil points integrate to $2(e+4)+2$. Residual points away from the pencil and the extra canonical generators give $2+(2-6)$. In fact away from the fixed base the restriction parameter is a linear form on the abstract conic up to scale. On the conic itself it must vanish at the marked point. Vanishing of the normal differential then fixes the two lifts except at the six contacts. A coprime pencil of quadratics contributes one more. The total is $(4e+15)C$.
* For two lines, their common hyperplane section has Euler number $S=55$. The pencil-point Euler numbers over the complement, the surface away from the lines and the lines are $4,6,8$ respectively. This gives $4e+2S+8$. On each line there are eight residual points in Euler number and four extra generator incidences. Undo the regular primitive term by adding $2S$ per pair. The choice of which line has a degree-one pencil and its zero contributes $-4$. The net correction is $(-4e-36)U$.
* A ribbon is specified by a conormal quotient direction. The projective three-space of sections occurs where the three linear normal restrictions to the line become dependent. Their determinant has three simple roots for generic coefficients. Count $3\cdot4$ dependent choices. In the independent case choose the direction, a zero on the line and a hyperplane in the remaining pencil, deleting the dependent lift over each root. This leaves $2\cdot2\cdot2-3\cdot2=2$. The ordinary primitive term was $-6$, so the net change for the ribbon is $-8N$. The marked repeated target adds $-(e+10)N$ separately. The assumed weights include rigidity at the three simple roots and the dimension-five incidence across both types.

These formulas are restricted to ranks where the complementary section and the high evaluations are available. For the generated quotient the high test uses restriction of forms of degree $r-1$ to the small residual curves and their pencils.

### Residual quadrics at cost two, flag R

[quadric.py](quadric.py) treats $d=2k+1$ and quintic degree 12. Here $b=m_2-s$, $s=m_1$. The degree-twelve argument and the [two-mark graph quadric on X5 and X6](#two-marks-on-a-graph-quadric-flag-j) are given in detail below under J. The [degree-five argument on X8](#degree-five-on-the-double-octic-flags-j-and-g) treats the remaining residual types and their intersections. At lower ranks the opposite orientation needs its own argument. See the [complementary pencils](#complementary-pencils-in-rank-three-flag-g), [elliptic matrices](#elliptic-matrices-on-x6-flag-g) and [marked matrices](#marked-matrices-on-x5-and-x6-flag-g). The closed simplifications in the code check the arithmetic of this model. They are not independent checks of its hypotheses.

A nonplanar curve at these losses must lie on a quadric by the no-quadric estimate. The rank-two bound costs at least $q$ for $d=2k+q$. At equality the ideal on the quadric is a twist of the minimal residual ideal. An unstable split leaves a line at $q=1$ or a line or conic at $q=2$. The other component at the allowed loss contains a complete intersection $D$ of degrees one and two. This uses the absence of a cost-one neutral primitive CM defect and the description of a maximal curve of degree $2k+1$ on a hyperplane. We count the pure quotient $I_D/I_C$. The applicable primitive CM vanishing and the absence of extra support types are part of this extension's hypotheses.

#### A residual graph

At loss one $I_C=H I_R+(Q)$ with a graph $R$ and a quadric $Q$ through it modulo $H I_R(1)$. Put $h=b-1$ and $z=s-2$. The loss-two marked integral has the following contributions before the common sign $(-1)^{s+b}$. Here $Y,J$ are the base and generator numbers of the degree-$k+1$ boundary, $A=(z-1)e+Y$ and $M=A+J$.

* The ground low-section defect is $2M+4z-J$, with $z$ further vertical quotients on X8. The residual quotient of $D_R(2)$ is $\mathcal O_R(-1)$, so only sections of the unit contribute. On X6 the weight-two coordinate now separates the entire fibre.
* Integrating a point on $D$ gives $(b-2)(s-1)e+(s-1)e_{\rm base}-2A$. The base of quadrics through $R$ has Euler number 2 on X5 and X6, and 0 on X8 where the conjugate graph meets $R$ four times. The subtraction removes multiples of $H$.
* Along $R$ add $2h+2(s-1)(h-2)-2z-J$. Off $H$ a point has $h$ choices. On $H$ the extra canonical generator requires the two normal derivatives of the quadric to vanish. For the deleted multiples of $H$ the derivative vanishes if the other factor vanishes there or $H$ is singular. On X8 the four branch points lower the normal rank by one, adding $4(s-1)$.
* At loss two the surjection to $\mathcal O_R$ uses a linear and quadratic section without common zero. For nonzero restriction to $R$ this gives the disjoint union of $D$ and the graph, with Euler number two per graph. When both equations vanish identically on the graph, the coprime choices have Euler number zero.
* On X8 one must also allow a nonplanar quadratic residual in the ordinary projection. For a degree-five curve filter $\pi_*\mathcal O_C$ by the unit and the extra generator of weight four. The high-genus nonplanar case has projected degree three and residual degree two. A planar residual already gives $D$. For a skew residual the two lines meet the projected graph in distinct points and have distinct plane directions about that line. Each ordered choice has affine fibres. Unordered choices have Euler number $2\cdot2/2=2$. The ribbon stratum has Euler number zero from the projective isomorphism of conormal directions, also with one incidence prescribed.

Combining gives the correction to the regular $B_2$

$$
(-1)^{s+b} N\left((s-1)(b-2)e+2s(b-1)+10[k=2]\right).
$$

The earlier cost-one correction is retained separately.

#### A residual conic or two lines

On X5 at $d=12$, the ground conic has one extra low section restricting to the constant on the conic. It fails to separate a length-two quotient there. This adds the signed $3(s-3)$ incidences deleted from the quadratic family. Together the two contributions give $-s(b-2)C$.

For the two-line strata the quotient $(I_D/I_C)(1)$ has degree two, Euler characteristic one and generators of degrees zero and one. For different lines its summands are $\mathcal O_\ell$ and $\mathcal O_{\ell'}(-1)$. Choose which line is which, a hyperplane through the second, and the quadric through the first modulo multiples of the hyperplane. Delete two choices at the common hyperplane. This gives $2((s-2)(b-1)-2)$ per unordered pair. The four missed directions in the once-marked primitive pair bring this to 54.

For a repeated line use an extension of $\mathcal O_\ell(-1)$ by $\mathcal O_\ell$. Its two normal parameters $v$ satisfy $Q|_\ell=\partial_v H$. This leaves $b-1$ projective choices in Euler number for each hyperplane through the line. Delete the three dependent cases from the simple roots of the conormal determinant. In the cyclic limit the ribbon has one additional section because $h^0(\mathcal O_{\rm ribbon}(-1))=1$. Under the incidence sign hypothesis this restores three. Thus the repeated line gives 27 and the net correction is $27N^2-40C$.

## Two refinements of the section test

These use only inequalities at the **same** auxiliary point as the first test.

1. Take the whole strictly positive part of the auxiliary filtration. The last ordinary slope factor of its torsion-free quotient is a tilted quotient of that part. The first ordinary factor of the shifted kernel is a subobject of the nonpositive part after shifting. Thus classical Bogomolov bounds every ordinary slope on the two sides by $b+\sqrt{q_*}$ from below and $b-\sqrt{q_*}$ from above, respectively. In the lattice rounding also use the quintic inequality above, or [Koseki, Theorem 1.1](https://arxiv.org/abs/2007.00044). With $x$ the fractional slope and $v=\min(x,1-x)$ the latter subtracts $3v/2-v^2$ for $v\le1/4$ and $3/8-v/4$ otherwise from the chord bound. Semistable factors use the same bound by additivity at equal slope. The recursive maximum permits any ordering of the ordinary factors, including the ordering ending at the requisite extreme factor.
2. [filtration.py](filtration.py) bounds $\chi$ of the positive part and of its quotient separately. For a tilted factor of rank $n$, first Chern class $aH$ and $H\mathrm{ch}_2=h$ let $x=a-bn>0$, $u=\lvert h/k-ba+(b^2-q_*)n/2\rvert$, and $\varepsilon$ be the sign on the part under consideration. Substitution into the Chern inequality gives

$$
\mathrm{ch}_3^b/k\le(q_*/6+\gamma)x+
\frac{((q_*-3\gamma)n\varepsilon+2u)u}{3x}.
$$

Undo the twist, add $ca/12$ and round down on the Euler lattice. The classical tilted discriminant $ka^2\ge2nh$ bounds each absolute rank by $2u/q_*+x/\sqrt{q_*}$. The implementation weakens the denominator $\sqrt{q_*}$ to $\min(1,q_*)$ to stay rational. The absolute numerators sum on each part, and their two totals agree. All factors have positive denominator since a factor of infinite slope would give such a subobject of the original pure sheaf. These finite inequalities allow the limit to $q_*$ from below, including zero numerators. A recursion on the remaining rank, first Chern class and numerator maximizes the sum of the integer bounds over all possible lists.

For an ordinary rank-one source take the smaller of this bound and the ideal estimate plus the upper bound for its torsion. The torsion bound adds the earlier support estimates on all ordinary slope factors at slopes at most $b$. A signature is discarded only if the joint maximum is below $m_r-rd+P(d)-i$. This procedure never attaches enumerative weights to filtration factors.

## Complementary graph matrices, flag G

[complement.py](complement.py) concerns a first high-row failure at $D=kr-d=ka+1$, $a=2,3$, $i=a-1$. Put $b=r-a$ so $d=kb-1$. The [lifting and smoothing argument](#first-complementary-graph-matrices-flag-g) below gives G on seventeen rows, including the [degree-five calculation at rank six](#degree-five-on-the-double-octic-flags-j-and-g).

The section test now needs a section of either the hull or its surface dual twisted by one. In the full two-ideal description a hyperplane through the positive curve gives a section of the twisted dual. If the positive curve vanishes, dualize the inclusion into the unit. The same argument works on the degree-$(r-1)$ quotient in the primitive kernel case. For a proper image at zero remaining loss and zero positive curve, lift the dual section using the extremal primitive $H^1$ vanishing. The program retains any other numerical possibility unless the individual-factor bound excludes it.

Let $R$ be a graph, $s=m_1$, $A=m_a-m_{a-1}$, $B=m_b-m_{b-1}$ and $M=m_{r-1}-r$. A complementary curve at this first failure has ideal $H I_R+(Q_a)$. A support equation through it is $H g_{r-1}-Q_a F_b$. The presentation is

$$
\mathcal O(-a)\oplus\mathcal O(1-r)
\xrightarrow{\left(\begin{smallmatrix}Q_a&g_{r-1}\\H&F_b\end{smallmatrix}\right)}
I_R\oplus\mathcal O(1-a).
$$

The upper row vanishes on the graph. Modulo row and column operations, the dimensions of the $Q_a,F_b,g_{r-1}$ choices after fixing $H$ are $A-1,B,M$. Retain also the proper-section limits. If $F_b$ vanishes modulo $H$, the degree-$(r-1)$ subobject has slope $-k(r-1)/2-1/(r-1)$. If $Q_a$ vanishes modulo $H I_R(a-1)$, the primitive subobject has slope $k(1/2-a)$. Comparing both with $-kr/2+d/r$ requires the first pivot $F_b$ for $b<a$ and $Q_a$ for $b\ge a$ in these rows. For $b=1$ the independent linear equations span a pencil. Quotient by their change of basis.

| Regime | Parameter Euler number per graph before deleting zero determinants | Dimension |
|---|---:|---:|
| $b=1$ | $\binom s2(M+A-1)$ | $2(s-2)+M+A-2$ |
| $1<b<a$ | $sB(M+A-1)$ | $s+B+M+A-4$ |
| $b\ge a$ | $s(A-1)(M+B)$ | $s+B+M+A-4$ |

A zero determinant at a fixed nonzero pivot requires $Q_a=Ht$ and $g_{r-1}=tF_b$, with the restriction of $t$ to $R$ nonzero. Thus $H,F_b$ vanish on $R$ and the remaining choice is a projective degree-$(a-1)$ section on the line. The deleted Euler number is $a\binom{s-2}2$ for the pencil and $a(s-2)(B-b-1)$ otherwise. In the original incidence the high row misses one dimension on a length-$(a-1)$ quotient on the graph. Those schemes are exactly the zero divisors of these line sections, with the same low equations through the graph. Their excess restores the deleted number under the common sign hypothesis. The code checks the two parities and adds only the resulting correction to the low-row calculation.

## Further projection exclusions

The additional entries of `kernel_test` use the same first-twist test, now allowing a section in either orientation. The minimum numbers of independent sections checked are

| $k$ | $(r,d,i)$ | $h$ |
|---:|---|---:|
| 5 | $(3,3,2)$ | 4 |
| 5 | $(3,6,1)$ | 5 |
| 3 | $(4,2,2)$ | 2 |
| 3 | $(4,4,1)$ | 3 |
| 3 | $(4,5,2)$ | 3 |
| 3 | $(4,6,2)$ | 4 |
| 2 | $(5,5,2)$ | 3 |

A linear relation on two independent sections produces a map of the pencil ideal into $F$, hence an ideal of degree at most $k$. Three independent linear entries leave at most a quintic line, and only a finite locus on the two covers. For a degree-$x$ ideal mapping to the orientation $d'$ use $0\le X\le x$ for the intersection degree. A full image has loss at least $rX+P(d')-P(X)-P(d'+X)$. A hyperplane on the positive curve gives the opposite section. For a proper image of surface degree $s$, its positive curve degree satisfies $0\le y\le X+s(d'/r-k(r-s)/2)$. When $s=r-1$ compare with $m_s+P(X)+P(y)-sy+C(d'-ks+X-y)$. If $y=0$, use the unit in the dual and the primitive lifting test on the complement, of degree $k-d'-X$. All these estimates refer to the actual CM hull.

* At $(5,3,3,2)$ the full-support kernel needs $H\mathrm{ch}_2\ge9/2$. The same bounds as for degree two give at most $3$ or $7/2$. A degree-one map with positive intersection leaves a maximal quartic, hence gives the opposite section. At $(5,3,6,1)$ the rank-five kernel has upper bound $3/8$ in the semistable case, below $3/2$. The possible split after excluding first degree $-1$ is $(4,-2)+(1,-1)$, with upper bound $-1+5/2$. Equality leaves only a finite cokernel of $J\to F(1)$. The last factor maps to $\mathcal O(-1)$. Dualizing gives a section of $G(1)$ since a finite cokernel contributes no second Ext. Smaller surface degrees fail the same bounds.
* At $(3,4,4,1)$ the three sections need $H\mathrm{ch}_2(K)\ge2s$. Only $s=4$ can reach this, with upper bound 9 and a last factor mapping to $\mathcal O(-2)$. In the semistable case the shifted bound at slope $-1/3$ is already too small. Duality yields a map to $G(1)$ from an ideal of degree at most one, the degree of the possible curve cokernel. At $(3,4,5,2)$ the corresponding bound is $7s/4$. The semistable bound at $s=4$ is below 7. A split starting with a linear relation gives the pencil ideal test, with $X\le3$. Otherwise the last factor gives a map from an ideal of degree at most two to $G(1)$. For these two tests every surviving full image has planar positive curve. At proper degree the surviving cases have $y=0$ with the lift as above. At $(3,4,6,2)$ one needs $3s/2$. At $s=4$ a split with first degree $-2$ and rank three contributes at most zero, so the last degree $-2$ forces equality and the opposite section. The semistable equality kernel is $\mathcal O(-1)^4$. This follows by flatness at discriminant zero and simple connectivity. It gives $\chi(J)=16$ instead of 17 with only a finite difference, impossible by depth.
* At $(3,4,2,2)$ a rank-two kernel needs $5s/2$. The unstable case gives the pencil ideal test. The only full-image exception has $X=1$ and a planar cubic. If semistable one needs $s=4$, with $U=K(2)$ reflexive of first Chern class zero and $Hc_2(U)\le2$. Such a $U$ cannot be stable. A nonsplit extension by $\mathcal O(-1)$ would be stable of rank three, since a same-rank lift off codimension two would split it by depth. The strengthened slope bound excludes that Chern character. Hence $H^2(U(1))=0$ by duality. Riemann–Roch gives at least six sections of $U(1)$. A section cuts a curve of degree $n=3+Hc_2(U)$ with $p_a-1\ge n$, since $\chi(U)\ge0$ by reflexivity and rank-two self-duality. In this degree range such a curve has a hyperplane equation, giving a section of $U$ and contradicting stability. For a strictly semistable $U$ a saturated unit leaves an ideal. At second Chern degree two the curve cokernel of $J\to F(1)$ has degree zero, so duality already gives the opposite section. A degree-one ideal has no nontrivial such extension since a line has no canonical sections. For $U=\mathcal O^2$ the cokernel has degree two and Euler characteristic $-2$. Its second Ext into $\mathcal O(-2)$ would be a generated curve quotient of degree two and Euler characteristic $-2$. This contradicts the degree-two genus bound, applied successively to its generators.
* At $(2,5,5,2)$ the bound is $2s$. After excluding first degree $-1$ of rank at least two by the Plücker test, the only possibilities at $s=5$ require a linear relation or an initial rank-two term of degree $-2$ with second Chern degree at most one after twisting. In the latter case the rank-three extension bound above and Riemann–Roch exclude stability. Indeed a section would cut degree two or three with $p_a-1$ at least its degree, giving a hyperplane as before. A linear relation with $X\le2$ supplies a planar positive curve or the dual unit lift. Smaller $s$ fails the bound without a linear relation.

Two further bounds in [filtration.py](filtration.py) use the same arguments. At rank two and first Chern class $-2H$ the source with no torsion and defect at most one has double dual $\mathcal O(-1)^2$. A quotient supported on at most a line has nonnegative Euler characteristic after this twist, since it is generated before twisting. In rank one at full image with saturated right bound, the residual finite sheaf would split off the shifted line kernel by vanishing of second Ext. This contradicts the absence of an infinite-slope subobject. Use the actual line Euler characteristic in that case.

## Vertical marks and proper sections on X8, flag V

This section records the original three-stratum model. The [even-degree argument](#even-complements-on-the-double-octic-flag-g) below gives the deformation and sign calculation in the four even sectors. For the odd first loss see the [degree-three argument](#the-first-middle-cubic-on-x8-flag-g). In particular the dimension of the proper stratum alone does not determine its Behrend weight.

Let $D=2a$, $d=2b$, $r=a+b$ and $W=V_D-2$ with $V_D=m_r-rD+P(D)$. The pairs $(a,b)$ used are $(2,1),(3,1),(3,2),(3,3)$. The inequality on the middle slope is strict in these rows.

1. A deficient high evaluation needs a vertical pair $Z$ and a hyperplane $S$ through it. This has Euler number $4\cdot3=12$. With $B=m_b-m_{b-1}$ there are $12B$ excess incidences. In the pencil case count the ratio of the two generators on the vertical quotient. It is fixed off the projected line and has a projective line of choices on that line. This gives $6(2+2\cdot2)=36$.
2. In the opposite orientation a proper section has degree $r-1$. At the missing vertical direction the original extension has kernel $\mathcal O_S(1-a)$ and quotient $I_{Z/P'}$ with $P'$ of degree $r-1$ through $Z$. The surface contributes $m_{r-1}-\tau$ where $\tau=1$ for $r-1<4$ and 2 otherwise. The extra extension component is the functional on the length-two fibre killing constants. It must be nonzero, leaving an affine choice of the ordinary extension after scaling. There are $12(m_{r-1}-\tau)$ such incidences. With the preceding excess this is $12W$.
3. A full section without a complementary hyperplane gives the nonplanar family of degree four or six, contributing $3W$ or $46W$ respectively.

Multiply their sum by $(-1)^{W-1}$. The difference between the full and proper stratum dimensions is three for $a=2$ and seven for $a=3$. The resolution below computes the dimension of the entire germ in both cases.

For $(r,d,i)=(3,3,1)$ use also the graph calculation in the opposite orientation. There are four missed point incidences per graph, each with three low choices and nine choices of a quadric through that point on the proper branch. The disjoint graph and pencil give twelve further choices. The sign is negative. This produces the same additional term as the correction in the first orientation.

## Regular incidences through four modifications

This extension of flags `F`, `Q` and `H` uses the same fixed-polynomial sign convention. It concerns selected coefficients at larger ranks. An allowed length in one argument does not make all sectors available at that length.

### Evaluation of primitive quotients

Let $J$ be rank one torsion-free on $S$ of degree $k+A$, with $A>0$. Write its energy as $\eta(A)+c$. A length $z$ quotient gives a kernel of the same degree and cost $c+z$. The numerical part of `lift_bound` applies to this **kernel**. Indeed, nonzero first cohomology would give an extension of the kernel twisted by $-1$ by the unit, by Serre duality on the Gorenstein surface. The middle term is still torsion-free. If slope semistable, its rank-two energy is

$$
\eta(A)+c+z+k/4-A^2/(4k).
$$

This must be at least the bound in residue $A+k$ modulo $2k$. At equal slope the same comparison follows by applying the rank-one bounds to the factors. A strictly smaller quotient slope requires a rank-one quotient of degree $0\le x<A/2$ receiving the unit. If $x=0$, composition with its double dual splits the extension. Otherwise one needs

$$
\eta(x)+\eta(A-x)+x(A-x)/k\le \eta(A)+c+z.
$$

Failure of all these tests gives $H^1=0$ on the kernel and hence evaluation onto the quotient. This argument does not assume that the modified sheaf is CM. For a proper-section test the same computation is made at each intermediate CM cost. For the hyperplane computation it is made in both degrees $d$ and $kr-d$. The other incidence tests, including separation by the high multiples of the hyperplane equation, are still needed. In the longer neutral rows $r-1$ is always at least the standard-monomial bound for the indicated length.

### Point weights for the longer rows

Here are further details for the regular deformation test above. All finite modules of length at most four have the required factor one in the trace chart.

* For a direct sum, conjugate the summands by different circle characters. Euler localization on the Milnor fibre gives the restricted sum of traces, and the product rule for $1-\chi$ reduces the assertion to indecomposables.
* For a cyclic or dual cyclic module use transposition and the cyclic framing. Except for the first infinitesimal neighbourhood of a point at length four the local algebra is planar. After a local volume coordinate change one coordinate acts as zero. The trace potential is linear in that matrix. At the zero section the Milnor fibre projects with contractible fibres onto a ball with a small tube of the zero locus of its coefficient removed. Its Euler number is zero by conical structure and the vanishing Euler number of the complex link in the boundary sphere. The nonplanar case is the monomial ideal $\mathfrak m^2$ and has the usual sign by the isolated fixed-point calculation of [Behrend and Fantechi](https://arxiv.org/abs/math/0512556).
* An indecomposable with top and socle both of dimension at least two now has length four with radical equal to socle. If the three maps from the two-dimensional top to the two-dimensional socle are dependent, use the zero-coordinate argument. Otherwise the span is a hyperplane of two-by-two matrices. Reduce its annihilator by row and column operations to rank one or two in diagonal form. Choose opposite off-diagonal units and a diagonal matrix as the three arrows. There is a circle with coordinate weights $(1,-1,0)$ fixing this triple up to conjugation. In its fixed locus the potential pairs the diagonal blocks with $UV,-VU$ for the two opposite maps $U,V$ between the two weight spaces. Near this point $U,V$ have rank one on the zero locus of the products. This incidence is smooth, specified by their two image lines and two nonzero maps on the quotients. With one entry in each map invertible, the two kernel-equals-image conditions hold scheme-theoretically. Eliminating the independent equations and their dual coordinates leaves zero potential. The fixed Milnor Euler number, and hence the original one, is zero.

For a smooth curve the two normal variations on any finite curvilinear quotient can be lifted to divergence-free vector fields by integration in the tangent direction. Their finite jets are spanned by the shears used in the deformation test. Indeed an element of the dual annihilating all $v\otimes\ell^j$ with $\ell(v)=0$ is a polynomial divisible by $\ell(v)$, the dual of the divergence map. This suffices for all the smooth marked small curves below.

### Further small curves

On X5 at $d=3$ set $W=\binom N3$. The additional signed factors are

$$
B_3=-3T+4NC-W,\qquad
B_4=-4T+10NC-6W-2N(N-1).
$$

For X6 at $d=2$ the new factor is $B_3=-3C+4U+2N$. These use the same geometric counts as the degree-two table. The two elliptic families contribute zero at positive marking length. A smooth rational component contributes $1/(1-t)^2$ for its marks. Three disjoint lines cost three and a disjoint line with a minimal ribbon costs four. The ribbon on X6 already occurs at cost three. No positive-length quotient on a ribbon is required in these two formulas.

For completeness, the reduced possibilities in quintic degree three are a plane cubic, a twisted cubic, a conic and a line, or three lines. A plane cubic is residual to a conic. The isolated lines and conics are disjoint from one another on a general threefold, by imposing containment of an intersecting pair on the equation. The same dimension count excludes singular residual cubics. For sextic degree two, projection gives a conic graph or the double curve over a line residual to a graph, in addition to the two-line case. For double structures on an isolated line the nilpotent quotient is a line bundle of degree at least one. A triple structure on a single line has characteristic at least five. In the filtration by the ideal of the reduced line each nonzero successive generic layer is a quotient of a sum of positive line bundles and zero-dimensional torsion only raises the characteristic. This leaves exactly the minimal ribbons above. The conormal quotient for the minimal ribbon is $\mathcal O(1)$. Its unmarked deformation space is the smooth pencil used at cost two on the quintic.

On X5 the plane cubic ideal is generated in degrees one and three, the twisted cubic ideal by quadrics. Products generate the ideal of disjoint components locally and the component restrictions separate in the stated degrees. For an unmarked ribbon one uses the conormal quotient as well. On X6 the double curve ideal modulo the two linear equations is supported on the graph with twist $-4$. The remaining degree $r-4$ on that line separates length three for $r\ge6$. The conic is cut out by a plane, a quadric and a weight-two graph equation. The line pair can be treated by products. These checks give the high-row variations used with `regular_small`.

### Neutral primitive reduction

Use the neutral primitive formula only when $d$ is a multiple of $k$, the nonplanar gap is strictly greater than $i$, and both evaluation tests pass. At $i=3$ or $4$ this gives
$B_c=(-1)^{L-1}(L-c)h_{1,0}[c]$. Here the unit has the only CM chart of cost less than three. A cost equal to $i$ is used with its intrinsic primitive index and no residual marks.

For the unit and a low quotient of length at most four, one must vary the equation of $S$ on that quotient. One can see the required transversality by working over the space of ambient hyperplanes first. Stratify the finite configurations in a smooth ambient hyperplane by abstract local algebra and multiplicities. Through length four there are finitely many types. Besides the curvilinear types and square-zero algebras the only case has Hilbert function $(1,2,1)$ and a symmetric form of rank one or two. The stratum for a fixed type is a smooth orbit of local coordinate jets at each point with moving supports. The ambient hypersurface equation evaluates freely on it. On an ordinary affine chart this follows by the standard-monomial bound, using $w=1,2,4$ and ambient degrees $5,6,8$ respectively. In the weighted case one uses $y^k$ reduced by the equation on the chosen scheme. A general hypersurface misses the weighted vertex.

Thus by generic smoothness the incidence of these configurations in the hyperplane section of a fixed general threefold has its expected differential rank on every such stratum. Equivalently, work with the configurations in the threefold and vary the hyperplane. The two ambient equations are transverse on the same configuration stratum, first imposing one equation and then the other. In the threefold the motions on that stratum are available by volume-preserving coordinate changes. For embedding dimension below three correct the volume in an unused normal coordinate. For the square-zero algebra of embedding dimension three the ideal is $\mathfrak m^2$ and only translations are needed. This proves the required variation on the low quotient, including vertical configurations and singular hyperplane sections. The high-row conditions and the other low equation use the evaluation tests separately.

Only cost-three CM terms with one further mark need an additional check at $i=4$. Let $K$ be the degree-zero primitive CM sheaf. A nontrivial such $K$ has no section. Since $\chi(K)=s-3>0$, $K^\vee(1)$ has a section. This gives a nonplanar degree-$k$ curve of characteristic $3-k$ inside the primitive hyperplane. A second independent hyperplane containing the curve would give the complete intersection and cost zero.

* On the quintic the curve has genus three and spans a three-space. The strict split bound $P(x)+P(5-x)<2$ gives constant functions. Its plane section has five points spanning the plane, with Hilbert values at least $3,4,5$ in degrees one to three. Equality at genus three forces equality throughout and saturation in the section estimate. In particular there are two independent quadrics through the curve. They have a plane factor in common, since a proper intersection has degree four. Residuation by the plane leaves a line, and the plane part is a quartic residual to another line. The primitive class is the difference of the two lines up to sign. Coincident lines would give the trivial class. For distinct lines their span is the unique hyperplane, smooth on the general quintic by varying the equation through two skew lines.
* On X6 the genus-one curve has degree three. A component covering a projected line twice is residual to a graph. A further line meeting it would have to project to a line meeting that graph's projected line. Distinct graph projections are skew on the general sextic by the dimension count for a pair, and the same pencil gives the trivial class. The split and multiple line cases do not have characteristic zero. The remaining curve projects birationally to a plane cubic. Equality of arithmetic genera identifies it with that cubic and the extra coordinate is a section of degree two.
* On X8 the genus-zero degree-two curve projects to a conic, since the whole double fibre over a line has the wrong genus. Distinct projected graph lines are skew and the two sheets over the same line give the full pencil. A ribbon has characteristic at least three. The extra coordinate is a section of degree four on the conic.

The cubic and conic graphs are isolated and smooth on a general hypersurface. For the sextic their parameter count is $3+9+6=18$ and for the octic it is $3+5+9=17$. Restriction of the defining equation is onto and has these dimensions. Singular members have smaller parameter count. The primitive supporting section is smooth for a general equation through the graph, and restriction of its hyperplane forms to the graph is an isomorphism. The same smoothness argument works through the pair of lines on the quintic.

One can also check the primitive tangent space here. For an isolated smooth graph $R$ the connecting map from $H^0(\mathcal O_R(1))$ to $H^1(N_{R/S})$ is an isomorphism by the normal sequence and the vanishing of both cohomology groups of $N_{R/X}$. The obstruction to lifting its divisor class is restriction to $R$, followed by this connecting map and the boundary to $H^2(\mathcal O_S)$. The last map is dual to restriction by adjunction. For the two skew lines the two restrictions together form an isomorphism. Taking their difference gives two nondegenerate blocks with opposite signs. No supporting-section tangent survives in either case. As $H^1(\mathcal O_S)=0$, the cost-three charts are isolated and reduced. A single mark on them uses just a smooth surface equation. At cost four the primitive term itself is used without a smoothness assumption on its CM locus.

## Complementary contributions at the next loss, flag G

The original predictions used the boundary assumptions in both orientations. For the first row see [complementary pencils](#complementary-pencils-in-rank-three-flag-g), for the next two see [marked matrices](#marked-matrices-on-x5-and-x6-flag-g). For X8 see [the rank-five calculation](#the-middle-quintic-on-x8-flag-g), including the two simultaneous misses. The identities here check the multiplicities separately from the local signs.

| Model | $r$ | $d$ | $D=kr-d$ | Low term at $i=2$ | Extra contribution | $\overline\Omega$ |
|---|---:|---:|---:|---:|---:|---:|
| X6 | 3 | 4 | 5 | 86,893,193,556 | −1,202,413,248 | 85,690,780,308 |
| X6 | 4 | 5 | 7 | −447,587,711,928 | −1,621,013,472 | −449,208,725,400 |
| X5 | 4 | 9 | 11 | 921,527,947,500 | −1,760,650,000 | 919,767,297,500 |
| X8 | 5 | 5 | 5 | 2,320,024,427,520 | 11,119,467,520 | 2,331,143,895,040 |

Use $V_x=m_r-rx+P(x)$, $L_x=m_1+P(x)-x$. Write $B_x$ for the signed marked curve factors including the stated boundary model, and $B_x^0$ for the regular primitive reduction. With $\delta_j=B_D[j]-B_D^0[j]$, the extra contribution in [complement.py](complement.py) is

$$
(-1)^{V_D-1}(V_D-2)(\delta_2+e\delta_1).
$$

This expression subtracts the planar part already included in the original orientation. It is used only in the four rows above. In the three graph cases the check at the preceding grade is $(-1)^{V_D-1}(V_D-1)\delta_1$ equal to the independently assembled graph matrix. The first row instead has $\delta_1=0$ and a second calculation by counting conic flags.

### Section and support conditions

Let $F_0$ be the CM hull. Use the section test in either orientation for $F_0$ and $G=\mathcal Hom_P(F_0,\mathcal O_P)(1)$. A full section of $G$ gives $F_0=I_{C'/P}(1)$ with $\deg C'=D$. Absence of a section of $F_0$ is equivalent to absence of a hyperplane through $C'$. For the additional proper map at $(k,r,d)=(5,4,9)$, the only positive intersection still to check is $x=1,y=0$ with primitive quotient $Q$ of degree $-5$ at remaining cost at most one. Push the extension out to the unit on its degree-three support. The vanishing $H^1(Q(3))=0$ follows by degree-ten evaluation, since the only possible primitive CM part is the unit up to twist. Thus the pushed-out class lifts from the ambient unit. Multiplication by the linear equation annihilating $Q$ gives the desired map to $\mathcal O_P(1)$. This is the extra numerical case in `both_orientations`.

In all four rows set $\Delta=k/2-d/r$. Then $0\le(r-1)\Delta<1$. A proper image of the unit in $G$ has degree $r-1$, with no curve gain on saturation. Equivalently on the original side a missing section gives

$$
0\longrightarrow K\longrightarrow F\longrightarrow I_Z/(P')\longrightarrow0,
\qquad K=\ker(T\to W),\qquad \deg T=d-k(r-1),
$$

where $T$ is primitive CM on $S$, $P'$ has degree $r-1$ and $W,Z$ are finite. The primitive cost plus the two lengths equals two. No finite gain on the unit is possible by depth. At the middle charge the constant-term inequality is also strict. A subsheaf on a surface of smaller degree already has smaller slope. On a degree-$(r-1)$ part a single lost curve degree suffices for strict inequality. Thus in the full case an equality would require the omitted hyperplane, and in the proper case it would require the extension to split on some finite-colength ideal after pushout to $T$. The latter condition is excluded by a nonzero image in $\operatorname{Ext}^1_X(I_Z,T)$, since restriction to a smaller finite-colength ideal is injective by depth.

For the nonplanar full case the number of support sections is $V_D-2$ after marks. In the graph family the ideal $H I_R+(Q)$ has sufficient degree for a single further evaluation. At loss two one uses the unmarked ideal. In the sextic pencil family, quadratic forms restrict onto the conic or the two skew lines. In the special elliptic pencil they give the two summands of the double cover, of degrees two and zero on the projected line. Multiplying by the two generating sections of degree one covers the two summands in degree three. The elementary one-point identity for the ideal is the free-point count plus the canonical generator count. Indeed at a point of a CM curve its ideal needs one more generator than its canonical module. This gives the nonplanar part of the displayed correction.

### High evaluation and proper sections

Put $K_d=T(r-1)$ and $K_D=T^\vee(1)$. Their sections give the low curve and the high support modulo the hyperplane. A finite quotient of $K_D$ with a missed evaluation accounts for extra high supports. For the proper image, pull back to $I_Z$ and push out to $T$. The nonzero direction must belong to

$$
\ker\left(\operatorname{Ext}^1_X(I_Z,T)\longrightarrow
             \operatorname{Ext}^1_X(I_Z,W)\right).
$$

For each projective direction the remaining lifts are affine if nonempty. Restriction from the ambient unit and threefold duality identify the finite functionals with the annihilator of the evaluation on $K_D\otimes\mathcal O_Z$. A CM primitive has a two-term local resolution, so this identification applies even at a nonfree point. An ordinary $H^1(T)$ obstruction is counted at primitive cost itself. The same functional measures the missing equation for the high support, using the presentation transposed under duality. If a low mark is present its effect is to keep only the kernel above. Equivalently, the translation of a relation by the affine lift of the low quotient removes any functional pairing nontrivially with it.

At length two, first take $W$ empty and $\ell Z=2$. Separate functionals with minimal support a point $p$ from those with minimal support all of $Z$. The latter give exactly the same length-two quotient on $S$ as the low primitive defect, using finite duality for a length-two local algebra or for two distinct points. For minimal support $p$ the choices of $Z$ have Euler number $e-1+3=e+2$ since the colliding choices form a plane. The rest of this comparison involves $\ell W=\ell Z=1$. For $q\ne p$ the quotient $T\to k_q$ is unrestricted. At $q=p$ let $b$ be the local minimal number of generators of $T$, equal to that of $K_D$, and $v$ the rank of the linear entries of the relation selected by the functional. The obstruction to lifting into $K$ keeps $b-v$ quotient choices in Euler number. Indeed the map to $\operatorname{Ext}^1_X(I_p,k_p)$ sends the selected relation to its entries paired with the quotient, modulo the square of the maximal ideal.

On the primitive side take $J=\ker(K_D\to k_p)$ for the same functional. Its fibre has dimension $b-1+3-v$. There are $b-1$ unchanged generators and the three coordinate multiples of the remaining generator modulo the $v$ linear relations. The identity $2+(b-v)=b-1+3-v$ accounts for the two extra colliding choices. In this comparison the data are projective functionals, so a higher evaluation deficiency is counted with its dimension. The Euler counts away from $p$ agree because the CM module and its transpose have the same number of generators there. This proves the free-point convolution for the defect at this length.

For a primitive CM cost $a$, put $w=\ell W$ and $z=\ell Z$. The high jump is multiplied by $L_d-a-w$ choices of the low section, and the proper extension by $m_{r-1}-z$ choices of $P'$. Their sum is $V_D-2$ because $a+w+z=2$ and $V_D=m_{r-1}+L_d$. The signs agree by $V_d+L_d=V_D+L_D$ under the common sign hypothesis. Extra low sections and failures to lift $P'$ must be paired before using this identity. The three relevant checks are as follows.

* **X6, rank three.** At degree five the ground module $I_L(2)$ on $S$ fails to separate a length-two scheme only along the residual elliptic double curve. In the chart of the graph equation the two low generators have ratio $t$ and the contraction is $t=0$. The residual equation there is the quadratic defining that double curve. In the other chart the ordinary coordinates and the ratio recover the point and tangent. Thus the deficient pairs form a symmetric square of Euler number zero. At cost one $K_D=D_C(1)$ for a smooth conic and all sections come from the unit. The two missed directions in Euler number on the conic have $L_d-1=2$ low sections and $m_2-1=10$ quadratic supports. This gives $4C+20C$. The nonplanar contribution is $-12(-2C+4U+2N)$ under the degree-five pencil assumptions. The total is $-12(-4C+4U+2N)$, checked by `first_pair`.
* **X5 and X6, rank four.** The first missed direction on the high side is on the graph. The other module is $I_L(2)$, which is generated. The quintic line has no cost-one CM term. On the sextic the cost-one conic gives $I_C(3)$ on the high side, also generated. Thus no simultaneous failure occurs. The terms at the second loss are those of the residual quadric computation. The low calculation is respectively the primitive reduction in degree nine or the pencil computation in degree five.
* **X8, rank five.** Write $L,L'$ for the graph and its conjugate on $S$. Then $T=I_L(-1)$, $K_d=I_L(3)$ and $K_D=D_L(2)$. A high miss at $p\in L$ and a low miss at $q\in L'$ can occur together. The high extension on $S$ is represented by
$$
0\to I_L(-1)\to I_L\oplus\mathcal O_S(-1)\xrightarrow{(1,A)} I_{p/S}\to0 ,
$$
where the restriction of the linear form $A$ to $L$ cuts out $p$. The map is onto since $I_{p/S}$ is generated by $I_L$ and $A$. Pull this sequence back from $I_{p/S}$ to $I_p$. If $p=q$ the selected relation maps nontrivially to the cotangent space, so there is no simultaneous lift. At a nonfree point write $x\ell=yz$ on $S$, with $I_L=(x,y)$ and $I_{L'}=(x,z)$. The first relation $(-y,x)$ paired with the low quotient killing $x$ has entry $x$ modulo the square of the maximal ideal. This also checks the singular chart. For $p\ne q$ the right support equation now has one extra linear condition for each lift. After twisting by four, the middle entries $I_L(4)$ and $\mathcal O_S(3)$ generate at $q$, including the weight-four graph direction. The sections of $I_{p/S}(4)$ lift to $I_p(4)$. Thus evaluation against the lifted quotient at $q$ is onto, and the resulting map to the one-dimensional $H^1(K(4))$ has rank one. The lost support dimension cancels the extra low section.

The original degree-five sextic calculation assumed there was no further unmarked primitive excess. See the [primitive calculation](#the-low-primitive-calculation) for the later argument. One test for this statement uses a pair of conjugate primitive CM sheaves $K_1,K_2$ in degrees one and two at cost two. Neither has a section. A degree-one curve has the wrong characteristic and the two lines with the required characteristic in degree two have skew projections. Both sheaves have Euler characteristic zero, so both are acyclic. If $H^1(K_2(1))$ were nonzero, restriction to every general pencil curve $B$ would force $H^0(K_1|_B)\ne0$. Indeed $K_2(1)$ has Euler characteristic two and $K_2$ is acyclic. Riemann–Roch on $B$ gives this conclusion by duality. The resulting degree-one divisor specifies a rationally varying point over each line in the projected plane. A dominant image would make $S$ unirational, impossible for an ADE surface with $p_g>0$. For a general sextic all these supporting surfaces have at worst isolated type A singularities. At a singularity the Hessian has corank at most one by the dimension count with free jets through order three, and the further condition of vanishing cubic in the null direction leaves only finitely many points in the universal family of hyperplanes of that fixed threefold. This excludes a positive-dimensional singular locus. A curve image would be a graph line. Indeed the incidence of lines with a point on the image curve is irreducible, and the rational section forces its generic degree to be one. Thus $K_1$ and the line class agree on a general pencil member. Choose a pencil avoiding every reducible fibre, possible since a reducible section projects to a line supporting a graph and there are finitely many. On the blown-up pencil a divisor trivial on the generic member is vertical. All fibres are integral, so comparison of degrees gives the original graph class, contradicting cost two. This test concerns unmarked evaluation only. It does not settle the intersection weights of the pencil model.

## A complementary curve with a degree-two residual, flag G

For the X5 rows see the [degree-twelve matrix argument](#degree-twelve-as-the-complement-on-x5-flag-g), including the correction in rank four. For X6 see the [elliptic matrix argument](#elliptic-matrices-on-x6-flag-g). In particular, the dimension of a locus of proper sections alone is insufficient to deduce its weight. The code in [complement.py](complement.py) checks both the matrix multiplicities and the sum over marked directions. No rank-one modular value of a higher-rank series is presumed.

| Model | $r$ | $d$ | $j$ | Regular low calculation | Complementary correction | $\overline\Omega$ |
|---|---:|---:|---:|---:|---:|---:|
| X5 | 3 | 3 | 6 | −1,834,531,944,000 | 411,069,375 | −1,834,120,874,625 |
| X6 | 3 | 1 | 4 | −2,823,055,416 | −567,648 | −2,823,623,064 |
| X5 | 4 | 8 | 11 | −104,712,733,537,500 | −6,017,065,000 | −104,718,750,602,500 |

### A pencil of sections in rank three

For $r=3$, $d=k-2$ and $k=5,3$ the complementary degree is $2k+2$. The two-orientation projection tests pass. First take the simple residual $R$ of degree two, a conic on X5 or an elliptic double curve on X6. Set
$a=h^0(\mathcal O_R(1))$, $q=h^0(I_R(2))$ and $z=s-a$. These are $(3,10,2)$ and $(2,7,2)$. The matrix has columns $(H,Q)$ and $(F,P')$ giving a map
$$
\mathcal O(-2)^2\longrightarrow\mathcal O(-1)\oplus I_R .
$$
The linear forms $H,F$ must be independent. Otherwise the image on the quadratic part has too large a slope. Quotient by column changes and by the lower-row shift by a linear form through $R$. Over the pencil Grassmannian the remaining vector rank is $2q-z$. A zero determinant has $Q=Ht$, $P'=Ft$ with $H,F$ both vanishing on $R$ and $t|_R$ nonzero. These choices have Euler number $\binom z2 a$. In the original low incidence the quotient by the linear generators has a single remaining generator supported on $R$. The missed high direction occurs on its length-two divisors cut out by a linear form. This restores exactly $\binom z2 a$ with the common sign. The net contribution is
$$
(-1)^{2q-z-1}\binom s2(2q-z)
$$
per simple residual.

Here is a separate count before restoring the missing directions. Mark a projective section of the complementary hull $G$. In the stated model its two sections multiply the Euler count by two. A full section corresponds to the nonplanar ideal $H I_R+(Q)$. Its hyperplane-quadric choices number $s(q-z)-za$, and the other linear form contributes $s-1$ after excluding the unstable multiples of $H$. The proper direction with saturation gain two is obtained by setting $Q=0$ after row operations. Its Euler number is $sq(s-1)$. For saturation gain zero one has $Q=Ht$ with $t|_R\ne0$. The quadratic determinant factor restricts to a nonzero section divisible by $t|_R$ on $R$. The dimension after deleting factors through $R$ is $m_2-2-q$. This gives
$$
(s(q-z)-za)(s-1)+sq(s-1)+za(m_2-2-q)
=2\left[\binom s2(2q-z)-\binom z2 a\right].
$$
For the conic the three terms are $136,200,18$. For the sextic they are $48,84,8$. The result after restoration is $-180C$ or $-72N$ respectively. The two-section count here uses $h^1(\mathcal O_{(1,2)}(3))=1$ on the complete-intersection part and vanishing on the residual twisted by two. In the proper presentation the additional primitive section is the section of the residual divisor and lifts through the quadratic piece. The primitive cone and its lower-rank limits are part of the stated exhaustion hypothesis.

There is also an ordered pair of graph lines $L,L'$ on X5. The linear row vanishes on $L'$ and the quadratic row on $L$. Its target is $I_{L'}(-1)\oplus I_L$ for distinct lines. This gives a pencil in a three-dimensional space and vector rank $2\cdot12-3=21$. Two independent hyperplanes cannot both contain two skew lines. For coincident lines allow the normal extension of $I_L(-1)$ by $I_L$. It has two parameters in $H^0(N_{L/X}(1))$. For a normal parameter $v$ require $Q|_L=\partial_v H$, $P'|_L=\partial_v F$ in compatible signs. The row changes now have dimension five, leaving the same rank $24+2-5=21$. A zero determinant would force both derivatives to vanish. The two independent linear forms leave only one ambient normal direction, on which a binary quadratic would have to be nowhere zero. Hence the normal parameter is zero and the entire lower row would be a row change.

The checks with a marked direction give $25\cdot2+3\cdot12\cdot2+2\cdot2=126$ per ordered distinct pair. For coincident lines they give $24\cdot2+3\cdot12\cdot2+3\cdot2=126$. The final summand in the latter case comes from the three roots where the conormal matrix drops rank. For each such root the derivative in the second linear direction ranges over a two-dimensional pencil on the line. Both counts give $+63$ after forgetting the marked direction. The total additional contribution from the lines is $63N^2$.

### A proper section with positive saturation in rank four

For $(k,r,d)=(5,4,8)$ the two-orientation test uses the Chern inequalities. The original low curve factor is that of degree eight in flag P. In the complementary degree twelve, $W=V_{12}-2=38$. For a subsheaf on a degree-three part, one lost curve degree is insufficient for stability, but two suffice. Thus in the pairs of lines of flag R remove the supports divisible by the hyperplane through the degree-eleven part. Only one such hyperplane is possible since two independent hyperplanes intersect in degree five. The residual degree-one ideal gives $M=m_3-4=31$ cubic equations. The simple conic residual does not require this deletion.

The proper-section gain can now be one. The remaining primitive and point cost is zero. The corresponding extension on the original side has kernel $I_{L'/S}(-1)$ and quotient $I_{L/P'}$ with $S$ through $L'$ and cubic $P'$ through $L$. For fixed choices put $K=I_{L'/S}(-1)$. The extension parameters are $H^0(K(3))$ of dimension seven. Indeed $\operatorname{Hom}(I_L,K)=0$ by degree and $\operatorname{Ext}^1(I_L,K)=0$. For disjoint lines the second assertion reduces to evaluation of quadrics on the intersection with $S$, or on the whole line if contained. For equal lines apply $\operatorname{Hom}(-,\mathcal O_L)$ to the presentation $\mathcal O_X(-2)\to I_L(-1)\to K$. The resulting first Ext is a quotient of the quadratic sections on $L$ since $N_{L/X}=\mathcal O(-1)^2$. Quadrics from $X$ cover it. Duality gives the asserted vanishing in both cases. There are three hyperplanes in Euler number per $L'$. The ordered proper contribution therefore has multiplicity $21M$ per pair.

With the same signs as the degree-twelve computation, the distinct and coincident multiplicities before the overall sign are
$$
25(W-M)+21M+2(W-M),\qquad 24(W-M)+21M+3(W-M).
$$
The last terms are the restored incidence defects, including the ordinary proper sections of gain zero. For a pair the high and stable proper ranks add to $W-M$. The [revision below](#revision-of-x5-rank-four-degree-eight) explains why the subtraction occurs here too. At the ribbon the degree-two conormal restrictions span the cubics on the line by the basepoint-free pair of quadrics. The program checks the result against the combined expression
$$
(-1)^{W-1}\left[(27N^2-40C)W-6MN^2\right].
$$
The positive-gain correction is essential. Keeping all $W$ supports for a nonplanar pair without accounting for the proper extension changes this row.

## Rank-three marked graph pencils, flag G

These values extend the first graph calculation in degree $d=k-1$ by one mark. For X5 and X6 the [marked matrix argument](#marked-matrices-on-x5-and-x6-flag-g) treats the exhaustion and weights of the additional families. The [octic argument](#marked-cubic-on-the-double-octic-flag-g) treats the additional vertical pairs and proper sections on X8. The two counts of marked matrices check the multiplicities separately.

| Model | $d$ | $j$ | Low term | Correction | $\overline\Omega$ |
|---|---:|---:|---:|---:|---:|
| X5 | 4 | 6 | 92,105,578,625 | −182,850,000 | 91,922,728,625 |
| X6 | 2 | 5 | −22,541,624,352 | 186,945,408 | −22,354,678,944 |
| X8 | 1 | 4 | −17,546,205,824 | 857,740,288 | −16,688,465,536 |

### A point on the existing matrix

Work per graph $L$. Use $z=s-2$, $q=m_2-3$, $W=2q-z$, $A=\binom{s-1}2$, $B=\binom s2$, $Z=\binom z2$, and $\nu=[k=2]$. Here $q$ denotes a vector dimension. Two independent linear entries $H,F$ and quadrics $Q,P'$ through $L$ present the cokernel of
$$
\mathcal O(-2)^2\longrightarrow\mathcal O(-1)\oplus I_L .
$$
The quadratic row has dimension $W$ modulo the common change of row. The contribution has sign $(-1)^{W-1}$, equal to the original high sign. The mark is a projective quotient $[a,\beta]$ of the target at $p$ annihilating both columns.

When $\beta=0$ the pencil must vanish at $p$. This gives $AWe$. Otherwise choose the projective direction of $\beta$ on $I_L$. Its space over $X$ has Euler number $e+2$. Both columns impose a condition. Off the pencil base one condition is absorbed by $a$. On X8 the quadratic row misses one generator direction over the conjugate graph of Euler number two. The sum before deleting determinants is
$$
P=AWe+\big(B(W-1)-A\big)(e+2)+2\nu(A+B).
$$

Write $C$ for the residual curve in a pencil containing $L$, and let $e_C$ denote the Euler number of the once-marked family per graph. It is $e+2,0,2$ respectively. The incidence of the pencil and a point of $C\cap L$ has Euler number four. On X5 one chooses the point on the line and a plane through it and the line inside the tangent hyperplane. On the two covers the intersection consists of the four coincidence points. At zero determinant the quadratic row is the linear row times a section $t$ on the graph. Away from $L$ there is one extra generator on the pencil base. On $L$ the normal rank drops at the incidence points and vanishes at the zero of $t$. Integrating gives
$$
D_{\rm del}=2Z(e+2)+2e_C-4.
$$

The original high-row excess is
$$
H_{\rm exc}=Z(2e+6)+2e_C-4+2\nu.
$$
Indeed the ideal of $C$ modulo the pencil equations is $\mathcal O_L(-4)$. At degree three the remaining generator is missed. For a length-two scheme $U$ integrate $\ell(U\cap L)$. Distinct pairs give $2(e-1)$. A double point on $L$ gives three tangent choices and one extra unit along $L$, giving eight. For separate single marks one gets $2e_C$ with four incidences removed by the nonzero linear relation at coincidence. On X8 the additional vertical pairs away from the projected line give $4-2=2$. Along the line the two pencil generators already have independent images on the vertical pair after accounting for the residual graph direction.

### Check by choosing a complementary section

A section of the complementary pencil multiplies the marked count by two. Classify its first column $(H,Q)$ by the quadratic entry modulo the linear one. In the full case its number of unmarked choices is $sh-2z$ with $h=q-z$. For a point on the ideal use the free-point count plus the complete-intersection marks and the extra canonical generators of the residual graph calculation, denoted $I$ and $J'$ here. Subtract the quotient on which the $Q$ generator survives but the $H I_L$ row is killed. It is supported precisely on $H$. With $O=(s-1)e$ and $A_L=(z-1)e+Y$ the resulting integral is
$$
(s-1)\big((sh-2z)e+I+J'\big)-(hO-2A_L).
$$

When $Q$ is zero after a row change the first equation is $aH=0$. At $a=0$ count quotients of the graph ideal annihilating $P'$. At $a\ne0$ impose $p\in H$, then the second linear entry must vanish at $p$ if $P'$ has zero image in the ideal fibre. The integral is
$$
s(s-1)((q-1)(e+2)+2\nu)+(s-1)((s-2)qe+e+2-2\nu).
$$

Finally take $Q=Ht$ with $t|_L\ne0$. The direction of $t$ on $L$ has Euler number two. At a point of $L$ the first equation on $\beta$ loses rank at the zero of $t$ or at a singular hyperplane through the graph. Counting their union with the generator incidence $J$ used earlier gives
$$
2z A_L+(s-1)(2z(e+1)+J)-2D_{\rm del}.
$$
The three expressions sum to $2(P-D_{\rm del})$. The calculation tests this equality separately for each model.

### Additional CM configurations

For the ordinary additional family the graph quotient has a linear generator $f$ and a quadratic generator $g$ without common zeros. Before taking this quotient the target has two free rows $\mathcal O(-1)\oplus\mathcal O$. The quotient to $\mathcal O_L(1)$ vanishes on the two columns. Thus the restriction of the linear pencil to $L$ has rank at most one. Rank one gives a line in the $z$-dimensional kernel of restriction and one in the two-dimensional image. The lift is affine. The nonzero value of $g$ at the zero of $f$ fixes the remaining scalar after row changes. No determinant is lost since $f,g$ are coprime. At rank zero the admissible lower rows are a vector space with a linear subspace removed and give Euler number zero. Hence the extra multiplicity is $2z$.

For the octic there are three further contributions with a unique projective complementary section.

1. For the skew residual of the degree-five calculation the projected configuration is a tree of three lines. Cubics through it give $m_3-10=10$ choices. The two skew choices in Euler number yield 20.
2. With one graph in the proper saturation a point quotient of its ideal can miss the quadratic generator over the conjugate graph. The corresponding scheme contains the whole vertical pair over that base point. The hyperplane must contain the point and a quadric through the graph contains the pair automatically. The new extension direction is the functional on that fibre annihilating the ordinary evaluations. Its nonzero projective lifts are affine. This gives $2(s-1)q=42$.
3. For zero graph gain, a vertical pair off the projected line in the primitive hyperplane gives one more direction annihilating constants. In the plane the complement of the projected line has Euler number one. On the projected line itself the missed direction already factors through the graph. This contributes $z(m_2-1)=18$.

The proper strata have dimensions nine and eleven. The alternating resolution below places both in the same smooth fifteen-dimensional germ as the skew family. The sum $20+42+18=80$ is included **once** per graph. With this convention the correction is
$$
(-1)^{W-1}N\left(P-D_{\rm del}+H_{\rm exc}+2z+80\nu\right).
$$

## The equal-slope octic coefficient, flag S4

[middle_octic.py](middle_octic.py) treats $r=d=4$, $i=2$, $j=5$. Here $\chi=24$ and the constant term per unit of surface degree is six. This calculation uses the fixed-polynomial connected stack, the [degree-four classification](#full-double-fibres-on-x8) and the [weight calculation at the jumps](#weights-of-the-middle-quartic-on-x8-flag-s4). The distinct label S4 records the size-four connected calculation.

### The no-section case

There is exactly one remaining profile when neither orientation has a section. It has zero slack and successive plane factors $(4,-4),(4,-20)$. The plane bundle splits as $\mathcal O(-1)^4\oplus\mathcal O(-5)^4$. Multiplication by the remaining ordinary coordinate preserves the first block. Multiplication by the double-cover coordinate from the first block to the second is constant in the shifted grading. It has full rank. Otherwise the first block together with its image would be an invariant subobject of strictly larger slope, using commutativity and the quadratic equation. Thus the sheaf is a pullback from the ordinary projection, presented by a linear square of size four
$$
\mathcal O(-2)^4\longrightarrow\mathcal O(-1)^4.
$$
At equal slope an invariant subobject has matching dimensions in the top and bottom blocks. The top ordinary-coordinate action gives the indicated subrepresentation. The square must have nonzero determinant.

The unrestricted fixed-slope calculation gives $-6545/4$. The singular size-four deletion is computed as follows.

* Generic matrix rank at most two is incompatible with a stable square. Differentiate the maximal minors of size one larger than the generic rank. The full arrow space sends the kernel at a general matrix into its image. This either violates semistability or gives equality for a proper subspace.
* For generic rank three the adjugate factors over the polynomial ring into primitive left and right kernels times a scalar. Their total degree is at most three. Neither is constant. Thus at least one kernel is linear. A linear kernel spanning two source directions gives two columns with common one-dimensional image. If it spans three, the syzygies of the three independent forms put their images in at most three directions. Neither is stable.
* For a spanning linear kernel choose coordinates making it $x$. The four rows are alternating forms on a four-space $V$. They are independent by stability. Their annihilator is a pencil in $\Lambda^2 V$. The stability test on one-dimensional source spaces excludes precisely pencils contained in $v\wedge V$. These are the lines on the Klein quadric. Tests on dimensions two and three follow from $\dim\Lambda^2(V/U)^*\le1$ for such $U$. Conversely a pencil outside the quadric has only finitely many decomposable points and gives generic rank three. The two choices of side are disjoint. If both kernels were spanning linear, the tensor would be alternating in all three indices after basis changes and have rank at most two on evaluation.
* The Grassmannian has Euler number $\binom62=15$. A line on the quadric specifies a one-space in a three-space in $V$, with Euler number $4\cdot3=12$. Thus six stable singular squares are deleted with correction $+6$.
* A singular size-three simple is the skew matrix in three independent variables. Its choices have Euler number four, as do the size-one simples. At each such pair the two extension spaces have dimension $3(4-2)=6$ by the arrow Euler form. With the quadratic normalization used in `fixed_quiver.py` the residue comes from $(2t^6-1)-t^6$ divided by $t-1$ at one. The subtraction is the product term in the connected logarithm. Deleting this type gives $+4\cdot4\cdot6=+96$. There are no smaller singular simples.

### Sections at equality

The other strictly semistable type has factors $A=\mathcal O_S(-1)$ and $J=I_{Z/P'}$, where $P'$ is cubic and $Z$ has length two. The primitive and square bounds in ranks one to three give the preceding list of factors. In particular removing fewer than two points on the cubic leaves too large a reduced constant. The other rank-three type with this polynomial is already a linear square. A nonsplit extension with $A$ as subobject and with the ordinary section is already in the low-incidence calculation.

For these distinct fixed factors there are no Hom terms between them. The extension spaces in the two directions have the same dimension by duality and the vanishing Euler pairing. Mapping from the ideal sequence of $J$ gives six ordinary parameters $H^0(\mathcal O_S(2))$ and one additional parameter precisely for a full vertical pair in $S$. A projective direction with nonzero extra component gives one more in Euler number. The connected logarithm at fixed polynomial counts a single projective extension space by the equal-integral argument below. At dimension $h$ its mass after the split and product subtractions has numerator $(2t^h-1)-t^h$. Dividing by $t-1$ at one gives $h$. This avoids counting the two extension orders independently.

Put $s=4$, $b=m_2-s=6$, $W=V_4-2=24$. Compared with `assemble` applied to the degree-four factors of flag B the further section terms, before their negative sign, are as follows.

* The high generators of the $(1,2)$ intersection have complementary degrees three and two. Both are pulled back. A vertical pair misses one direction, with another if on the curve. The excess is $4(sb+(s-1)(b-1))=156$.
* The extra extension has a vertical pair, a hyperplane over it and a cubic through it. This contributes $4(s-1)(m_3-1)=228$.
* The inverse images of a skew pair have one extra section of the ideal in degree four. On the two components only the common coefficient of the weight-four variable is supplied. The ordinary sections separate them. Add three for the jump in the first orientation, then $3(W+1)=75$ for the full complementary orientation. The ribbon locus has Euler number zero by the projective-isomorphism fibre.

The identities $156+228-96=12W$ and $3+75-6=3W$ check the two deletions separately. The numerical result is
$$
\overline\Omega=-64{,}618{,}728-156-228-3-75-6545/4+96+6
=-258{,}482{,}897/4 .
$$
The rank-two and rank-one subtractions add up to $-16/4-4/16=-17/4$ on the shifted lattice, giving $\Omega=-64{,}620{,}720$ at $q^{-23/3}$.

## The adjacent octic sector in rank four, flag V

For $d=3$, $D=5$ and $i=2$ there is one further profile. The [marked calculation](OCTIC.md) treats the matrix presentation and local weights, including the two-sheet intersections, and checks the count independently. The output at $j=6$ is $-216{,}419{,}364{,}608$.

### The graph matrix

The no-section plane profile has zero slack and terms $(3,-3),(1,-2),(4,-20)$. Let $A=\mathcal O(-1)^3\oplus\mathcal O(-2)$ be the first two blocks together. The ordinary coordinate acts on $A$. The weight-four map from $A(-4)$ to $\mathcal O(-5)^4$ has full generic rank. Otherwise saturate its image together with $A$. For lower rank $h\le3$ the resulting plane slope is at least $-(5+5h+1)/(4+h)>-25/8$, contradicting semistability. The single extra unit allows the linear column of this map. The first three columns are constant and the cokernel is a line with twist $-5$. Both coordinate actions on it give a graph $L$.

Equivalently the hull is an extension of $\mathcal O_L(-5)$ by the double-cover pullback of the ordinary module with plane bundle $A$. The ordinary module has its coordinate presentation with source $A(-1)$. Apply surface duality with twist one. The resulting quotient to $\mathcal O_L$ must use the constant generator, since otherwise the twisted dual has a section. After elementary row operations this replaces one target by $I_L$. Cancellation of the common degree leaves
$$
\mathcal O(-2)^3\longrightarrow\mathcal O(-1)^2\oplus I_L .
$$
Without this cancellation the extra linear entry gives $I_{L/S}$ of slope $-2$ in a module of slope $-11/4$. It is excluded. Write $M$ for the two linear rows and $Q$ for the three quadrics through the graph.

No column combination can vanish in $M$, and no two-dimensional column subspace can map to a single row direction. The corresponding subobjects in the displayed presentation have slopes $-5/2,-8/3$, respectively. These are precisely the two strict tests for the linear rows. To see the converse in the plane model, let the ranks of a subobject in the upper and lower blocks be $g,h$. The weight-four map forces $h\ge g$. Its slope is at most $-(g+5h)/(g+h)$. If $h>g$ this is strictly less than $-25/8$. Equality of the ranks requires both plane pieces to have their maximal degrees to threaten stability, by integrality and $g\le3$. This would leave a constant subspace in $\mathcal O(-1)^3$ invariant under the ordinary coordinate. Such a subspace requires as many linear relations as its dimension. The two linear columns in the presentation of the ordinary module are the transpose of $M$. One relation supported on one direction or two on two directions violates a strict test, and there are no three independent linear columns.

### Two counts of the linear rows

A three-space in the tensor product of a two-space and a four-space is excluded if it meets the four-space over some output line in dimension two or three. The line is then unique. With Gaussian binomials the good locus has mass
$$
{8\brack3}_t-(1+t)\sum_{j=2,3}{4\brack j}_t{4\brack3-j}_t t^{(4-j)(3-j)} .
$$
Divide by $t(t^2-1)$ for the projective row group and take the first Taylor coefficient at one. This gives 58.

For an independent calculation fix the projected graph at $x_2=x_3=0$ and use coordinate scalings on the row calculation. This is localization on linear and quadratic forms in the ordinary coordinates. It requires no torus symmetry of the double-cover equation. When the row weights agree, the three columns have distinct coordinate weights and distinct row directions, giving four triples. Otherwise the row weight difference allows one mixed column $(x_i,x_j)$. The pure columns must be $(x_a,0),(0,x_b)$ with $a\ne i$, $b\ne j$. After interchanging rows this gives $6\cdot3^2=54$ more. Repeated pure columns or a repeated mixed weight space of dimension two would fail one of the strict tests.

For fixed linear rows the quadratic vector rank is $3\cdot7-4=17$ after row shifts. The Euler number after deleting zero determinants is the rank of the map from the quadratic row to the determinant. Multiply the three maximal minors by all seven quadratic monomials through the projected line and count distinct monomials. The ranks $13,14,15,16,17$ occur $1,6,20,2,29$ times. Their sum with multiplicity is 922 per graph. The ordinary row quotient has dimension $24-9-4+1=12$ and the projective quadratic fibre dimension is 16. We use the resulting positive sign on this locus.

### The two section orientations

Use the regular degree-three answer with the degree-five excess as in the earlier section on complementary contributions. The extra checks in this row concern ordinary forms of degree three, which do not separate a vertical pair on the octic.

* In the low plane presentation $I_C=(H)+F I_L$ with $H$ containing $L$, impose a vertical pair over $p$. Before the one relation $(F,-H)$ the high generators miss a direction from each summand. The vertical multiple of the relation removes one deficiency unless both forms vanish over $p$. Thus the total missing rank is one plus the indicator of the projected pencil line. The complementary calculation already includes one over the hyperplane. The additional multiplicity is $2\cdot3(1+2)=18$, from the complement of the hyperplane and the pencil line.
* In the proper extension the cubic support has one additional choice on vertical pairs over the hyperplane. This adds $2\cdot3=6$.
* For simultaneous simple failures on the graph and its conjugate use the extension with middle term $I_L\oplus\mathcal O_S(-1)$ as before, now twisted by three. A low functional is zero on the sections of $I_L(3)$. If the two projected points differ, the coefficient on $\mathcal O_S(2)$ can vanish at a single affine lift. This leaves one extra choice. If the projected points agree and the lifts are distinct, that coefficient is fixed and nonzero. Coincident marks are excluded by the linear relation. This gives $2(2^2-2)=4$.
* The disjoint graph and pencil on the low side miss a point evaluation along the conjugate graph, adding two. On the complementary side each degree-five graph flag at loss one has the same missed generator, giving $2(4\cdot5-4)=32$. On the skew residual the common weight-four coefficient adds two more. Here the support dimension is larger by one on each of the two skew choices.

The section corrections thus total $18+6+4+2+32+2=64$ per graph. The arithmetic is
$$
-210{,}610{,}735{,}104-5{,}837{,}720{,}448+(922+64)\cdot29{,}504
=-216{,}419{,}364{,}608 .
$$

## The middle cubic on X8, flag V

For $(r,d,j)=(3,3,5)$ the [degree-three octic calculation](OCTIC.md) checks the vertical intersections and dimension of the family with neither section. The determinant multiplicity is calculated independently by two finite counts in `cubic_matrix`.

### The ordinary cubic module

The sole profile without a section in either orientation has zero slack and terms $(2,-1),(1,-1),(1,-4),(2,-9)$. Write $V=\Omega^1_{\mathbb P^2}(1)$. The two extreme factors are the minimal rank-two bundles, the outer terms of the Euler sequence up to twist. The bundles in the upper and lower halves are
$$
E=V\oplus\mathcal O(-1),\qquad B=V(-4)\oplus\mathcal O(-4).
$$
The relevant extensions of their adjacent factors vanish by the Euler sequence. The upper part is invariant under the ordinary coordinate $x$. The map from $E(-4)$ to $B$ supplied by the weight-four coordinate has full rank. A smaller image, after saturation together with $E$, violates the slope bound $-5/2$. The scalar on $V(-4)$ must therefore be nonzero. Eliminate this block to obtain a linear determinant and cokernel $\mathcal O_L(-4)$ on a graph.

Let $\pi:X_8\to\mathbb P^3$ be the double cover. Denote the ordinary module with plane bundle $E$ by $A$. It gives the extension
$$
0\to\pi^*A\to F\to\mathcal O_L(-4)\to0.
$$
Dualizing with twist $-2$ gives the kernel of a surjection $\pi^*A'\to\mathcal O_L$ with $A'=\mathcal Ext^1_{\mathbb P^3}(A,\mathcal O(-2))$. The target of this surjection uses $\omega_L(2)=\mathcal O_L$. The ordinary module $A'$ has plane bundle $V\oplus\mathcal O$ and exactly one section. Its projection to the graph must be nonzero. The ordinary projection line $\ell$ is therefore contained in the determinant cubic.

A presentation independent of the choice of projection centre is
$$
0\to\mathcal O(-3)\xrightarrow{x}\mathcal O(-2)^4
 \longrightarrow\mathcal O\oplus\mathcal O(-1)^2\longrightarrow A'\to0
$$
on ordinary three-space. One way to obtain it is to generate the section module over the plane polynomial ring. The unit and the three degree-one generators of $V$ have one plane relation in degree two. Adding the $x$ action gives one degree-one relation, three degree-two relations and one syzygy in degree three. Cancel the degree-one relation against a generator. This cancellation is necessary. If $x$ preserves the unit, then $V$ in $E$ is invariant. Its pullback has the same slope and Euler characteristic eight, which exceeds $2\chi(F)/3=22/3$. The four entries of the final syzygy have no common zero by local CM depth and hence are a coordinate basis.

Conversely projection away from the support splits off the single unit in the stated plane presentation. The Euler sequence gives the bundle $V$ for the remaining two ranks. More explicitly the displayed resolution has just one intermediate cohomology in degree one, a one-dimensional space at twist $-1$. Its plane bundle has rank three and first Chern class $-1$. Removing the Euler-sequence summand for this one cohomology leaves a trivial line. The unit has no linear annihilator since all remaining relations are quadratic.

For the stability test let $g,h$ be the ranks in the upper and lower halves of an invariant subobject. Full generic rank of the weight-four map gives $g\le h$. The degree ceilings in positive ranks $1,2,3$ are $-1,-1,-2$ and $-4,-9,-13$ respectively. The case $g<h$ is strictly below slope $-5/2$. Equality at $g=h=2$ requires the invariant $V$ just excluded. At $g=h=1$ equality forces the lower $\mathcal O(-4)$ and its corresponding upper line. Their combined Euler characteristic is three, below $11/3$. This also explains the asymmetry of the reduced-constant test.

### The determinant integral

The first map of the presentation has cokernel $T_{\mathbb P^3}(-3)$. The two linear rows are a pencil in $H^0(\Omega^1(2))=\Lambda^2\mathbb C^{4*}$. Change the quadratic row by the linear rows so that the chosen map to $\mathcal O_\ell$ uses the unit alone. The quadratic row now belongs to $H^0(I_\ell\Omega^1(3))$, of dimension twelve. If $J$ is the two-space of linear equations of $\ell$, its generators are the products of $J$ with the six alternating rows. The row changes have dimension four, so the projective fibre has dimension seven. The base dimension is eight. We use sign $(-1)^{15}$.

Fix $\ell$ by $x_2=x_3=0$. For coordinate pencils choose two of the six edges on four vertices. Each edge $(a,b)$ represents $x_a e_b-x_b e_a$. A third edge from the quadratic row contributes a nonzero determinant precisely when the three edges are a spanning tree. Expanding its minors and dividing by the corresponding coordinate gives the monomial with exponents $\deg(v)-1$. Multiply by $x_2$ or $x_3$ and count distinct monomials. This gives ranks five and six for six pencils each among the adjacent pairs, and ranks six, eight, eight among the disjoint pairs. The sum of ranks is 88. Taking the rank already deletes the projective kernel of zero determinants.

A second computation varies $J$ in a Grassmannian of Euler number six. For a pencil contained in the Klein quadric the quadratic determinant space before multiplication by $J$ is a fixed linear factor times a three-space $R$. The product rank is six, dropping to five when $J\subset R$, a locus of Euler number three. For a transverse secant it is the product of two complementary two-spaces. The rank is eight, dropping to six when $J$ equals either of the two spaces. These assertions follow by testing whether both generators of $J$ times the same linear form lie in the quadratic space. The tangent orbit has Euler number zero. Indeed the fibre of noncontained tangent directions is a three-space in projective coordinates with a smooth quadric removed, of Euler number $4-4=0$. The flag integral is therefore
$$
\frac{12(3\cdot5+3\cdot6)+3(2\cdot6+4\cdot8)}6=88 .
$$

### Combining the orientations

Here both curve degrees are three. The degree-three correction on the complementary side first reproduces the previously computed $i=1$ entry. At $i=2$ the two-row excess is computed after subtracting the ordinary primitive term. The extra high and proper multiplicities are 18 and 6 as in the adjacent octic sector. The two disjoint graph-and-pencil orientations contribute two each.

For the simultaneous misses the primitive kernel is now $I_L$ on the supporting hyperplane. The plane extension of the point ideal is the kernel of $\mathcal O_S^2\to\mathcal O_L(1)$ using two independent linear sections, one of which cuts out the high point. On twisting by two, the restrictions at the conjugate point obey the resulting single linear relation over the projected line. At distinct base points the low functional has one affine lift killing the whole evaluation. At the same base point with distinct lifts its value on the free entry is fixed and nonzero. For coincident points the local relation excludes the lift as before. This adds four. Using the negative sign for all these corrections, one obtains
$$
96{,}529{,}920{,}256+763{,}327{,}488
-(88+18+6+4+2+2)\cdot29{,}504
=97{,}289{,}707{,}264 .
$$

## Evaluation in the two orientations on X5 and X6

The following entries use [two_end.py](two_end.py). The section test is independent of the local counting hypotheses. The last X5 case here, rank three and degree seven at loss two, uses the [complementary pencil](#complementary-pencils-in-rank-three-flag-g). The sextic case is treated by [elliptic matrices](#elliptic-matrices-on-x6-flag-g). In this section $F$ denotes the CM hull and $G$ its untwisted surface dual. It suffices to find a section of $F$ or $G(1)$.

| Model | $r$ | $d$ | $j$ | Low term | Additional term | $\overline\Omega$ |
|---|---:|---:|---:|---:|---:|---:|
| X5 | 3 | 6 | 7 | 178,078,995,000 | 0 | 178,078,995,000 |
| X5 | 3 | 7 | 7 | 44,350,621,750 | 0 | 44,350,621,750 |
| X5 | 3 | 7 | 8 | 27,680,665,320,000 | −151,700,020,625 | 27,528,965,299,375 |
| X6 | 4 | 4 | 7 | 207,206,846,172 | −3,942,000 | 207,202,904,172 |

### Forcing a section

Use $n$ independent sections of $F(1)$ or $G(2)$ and form the evaluation kernel described above. For the latter orientation replace $d$ by $D=kr-d$. For image degree $s$ the required bound is
$$
H\mathrm{ch}_2(K)\ \ge\ s\left[k(r/2-1)-d/r\right].
$$
`pieces` tests every decomposition into ordinary slope factors of strictly negative, decreasing slopes, rounding the strengthened bound separately on each factor. A first factor of degree $-1$ and rank at least two gives the linear Plücker test. A constant span would put at least two independent sections on one hyperplane in degree at most three on X5 or zero on X6, excluded by restriction to a general pencil curve. A moving span gives an ideal map with at most a degree-one intersection on X5 or a finite base on X6. The latter extends by depth.

For the other possible decompositions a rank-one last factor of degree $2-r$ gives a map to $\mathcal O(2-r)$. It yields the opposite section away from the curve part of the evaluation cokernel. This follows by applying Hom to the evaluation sequence. The first Ext of its image contains the required surface dual, with quotient in the second Ext of the cokernel. The annihilating ideal of the image of this one section has degree bounded by the curve length there. This length is at most the difference between the kernel bound and its required value. The program checks this ideal bound separately in each orientation.

On X5, Serre duality at rank three gives
$$
h^0(F(1))+h^0(G(2))\ \ge\ \chi(F(1))
\ \ge\ V_d-i+d-15.
$$
The lower bounds in the first three rows are 11, 11 and 10. Use five sections on the first side if available. Otherwise use seven, seven or six on the dual side. Apart from the linear Plücker case, only a full image with factors of degrees $-2,-1$ survives. On the first side the kernel upper bound is $3/2$. On the second it is $-1/2$. The resulting opposite ideal has degree at most one. For degree one and $d'=6,7,8,9$ the full-image costs are respectively $3,2,1,0$ and the nonplanar gaps of the positive curves are $1,2,3,3$. Their sums exceed two. A proper image of degree two can reach the threshold only with zero positive curve. The primitive lift is tested at each allowed remaining cost, including cost two in the neutral class. Images of degree one violate the slope bound.

On X6 at rank four, five projected profiles survive the first test. For each, the Euler estimates for $F(1)$ and $G(2)$ involve disjoint plane factors, of original slopes at least $-1$ or at most $-5$. Subtract the unused allowance only once. Each profile gives a sum of at least seven. Test three sections of $F(1)$ or five of $G(2)$. Away from the linear Plücker case the only possibilities are a full image with factors $(2,-2),(1,-2)$ or $(4,-2),(1,-2)$ in the respective orientations. The kernel bounds are nine and six, and the requirements eight and four. The opposite ideal test therefore uses intersection degree at most one in degree eight and two in degree four. The full-image and hyperplane-gap sums are strictly greater than two. In the proper case only surface degree three and zero positive curve can reach the target. The primitive twists pass the evaluation test. This excludes a failure in both orientations.

### Application to the curve factors

In quintic degree six the complementary degree nine passes the regular tests. In degree seven include the [repeated graph target](#revision-of-sixteen-x5-values) in the pencil quotient calculation and at loss two the excess $5T-6NC$ from degree eight. The deficient pairs on the residual elliptic curve have Euler number zero. At a missed mark of the twisted cubic the opposite quadratic ideal is generated. In the ribbon case the quadratic layer on the line is generated as for degree eight above. There is no simultaneous missed mark. The proper image in the opposite orientation cannot gain a positive curve degree at these losses. For degree six such a gain would already cost three.

In sextic degree four use the graph-joining calculation. Its complement in degree eight first fails at loss two on the elliptic double cover. The section excess and the residual configuration give $-4(7-2)N$ times $V_8-2=25$. A proper saturation gain of one would cost three, and threefold sections in degree three already separate a pair. The [elliptic matrix calculation](#elliptic-matrices-on-x6-flag-g) gives the local signs for these contributions.

## Two successive twists on X6 at rank five

For $(r,d,j)=(5,7,11)$ the support threshold is $137/15$ and $i=2$. The original prediction used flags B and R. The [elliptic matrix argument](#elliptic-matrices-on-x6-flag-g) treats its weight together with two lower ranks. The section test in `sextic_five` is separate from the weights.

### Small ideals and the first twist

Suppose neither $F$ nor $G(1)$ has a section, again using the CM hull. Write $Y=F,G(1)$ with $d'=7,8$ respectively. For a nonzero map from an ideal into $Y$, denote the actual curve intersection degree by $x$. Zero gives a section by depth. For $1\le x\le 3$ use the full-image cost $5x+P(d')-P(x)-P(d'+x)$ and add the hyperplane gap in degree $d'+x$. For proper images use the slope and primitive inequalities of the earlier section test. Here are the sums in the full case and the only possible proper cases.

| $d'$ | Sums at $x=1,2,3$ | Proper $(x,y)$ | Residual cost |
|---:|---|---|---|
| 7 | 5, 5, 4 | $(2,0),(3,0)$ | 0, 0 |
| 8 | 4, 5, 5 | $(1,0),(3,0)$ | 1, 1 |

All sums exceed two. All proper images have degree four. In order, the dual primitive lifting tests use degrees $3-d'-x=-6,-7,-6,-8$ and pass. Thus `five_ideal` excludes every such map. In particular independent sections of $Y(1)$ have no linear relation in pairs. Two independent entries of a relation give a pencil ideal of degree three, and proportional entries would give a section supported on a hyperplane, excluded by slope.

Three independent sections of $Y(1)$ would give the first-twist evaluation kernel with $H\mathrm{ch}_2\ge s(9/2-d'/5)$. The first degree $-1$ possibility has rank two. A fixed two-space would give sections on a hyperplane, and a moving one gives three independent linear forms with finite base. In every other surviving case $s=5$ and the factors are $(2,-2),(1,-3)$ with bound $33/2$. The last factor maps to $\mathcal O(-3)$, giving an opposite ideal of degree at most one or two as above. Consequently both first-twist dimensions are at most two.

### Counting sections of the next twist

Put $(h,g)=(h^0(F(1)),h^0(G(2)))$ and $(f,b)=(h^0(F(2)),h^0(G(3)))$. For the plane filtration $A$ let $B$ be its dual with twist $-8$, and let $S(A,t)$ be the Euler sum `sections(A,t)` before subtracting the unused allowance $u$. Write
$$
l=\max(0,S(A,1)-h),\qquad v=\max(0,S(B,2)-g).
$$
The factors on the two ends used below are disjoint. Thus $l+v\le u$, $f\ge S(A,2)-u+v$ and $b\ge S(B,3)-u+l$. At the first stage 101 profiles survive. Requiring $S(A,1)+S(B,2)-u\le4$ leaves 25 before allocating the loss. Testing each $0\le h,g\le 2$ gives at least one of the following.

* $h=1$ and $f\ge11$.
* $h=2$ and $f\ge11$.
* $g=2$ and $b\ge11$.

When $h=g=2$ use $f+b\ge\chi(F(2))\ge 55-2+14-45=22$ by duality. The bounds allow all finite hull losses.

### Evaluation with generators of two degrees

Choose the resulting orientation and now denote its first-twist dimension by $a$. Use all $4a$ independent linear multiples and complete them to eleven sections by $11-4a$ new generators. Take the kernel $K$ of the map
$$
\mathcal E=\mathcal O(1)^a\oplus\mathcal O^{11-4a}\longrightarrow Y(2).
$$
For image degree $s$, the rank of $K$ is $11-3a$, its first Chern class is $(a-s)H$ and
$$
H\mathrm{ch}_2(K)\ge 3a/2+s(3/2-d'/5).
$$
Its maximal slope is strictly negative. Indeed a rank-one subsheaf of the old summands with nonnegative degree would extend to a constant or linear relation. A rank-two kernel there with nonnegative degree would put both generators on support of degree at most two. Only $d'=8$ could allow degree two, by slope. Either generator would already give $\mathcal O_{P_2}$ with no allowed curve gain, since $2(8/5-3/2)<1$. A finite enlargement is impossible by depth. There is then only one section. For a subsheaf involving new generators the projection to the trivial summands has nonpositive degree. Equality with nonnegative total degree requires zero intersection with the old summands and a constant projected space with no divisor of zeros. Its lift to the old summands extends across codimension two. This expresses a new generator as a linear multiple or combination of the old ones.

For $a=2$ only $s=5$ with factors $(4,-1),(1,-2)$ survives. The bound $7/2$ permits an opposite ideal of degree at most one. For $a=1$ the test is needed only for $d'=7$. Apart from a first factor of degree $-1$ there is only $s=5$ with $(7,-2),(1,-2)$, bound two and no curve allowance. In each case the last factor maps to $\mathcal O(-2)$ and $\operatorname{Hom}(\mathcal E,\mathcal O(-2))=0$, giving the opposite map as in the first twist.

In the remaining case the saturated first factor $A_1$ of degree $-1$ has rank $p\ge4$. Projection to the trivial summands has full rank on $A_1$. An intersection with the old summand would have degree at most $1-3=-2$ by the support bound. The projected Plücker coordinates are linear. In a moving span a fixed vector lifts across codimension two, which was excluded above. With no fixed vector the row description needs at least $p+1$ independent linear forms, but there are only four. In a constant $p$-space the quotient of $\mathcal O(1)\oplus\mathcal O^p$ by $A_1$ is torsion free of rank one, hence is $I_C(2)$, allowing a finite part of $C$. It still maps nontrivially to $Y(2)$ via the old summand. Its curve degree is
$$
9/2+H\mathrm{ch}_2(A_1)\le 2
$$
by the rounded ordinary-slope bound. This contradicts the small-ideal test and finishes the section argument.

### The two contributions

The low family has $K_7=D_L(2)$ and uses the residual quadric graph calculation of flag R. Its first three signed factors are $-110376,45536904,53720146188$. The complementary family has $K_8=I_{L/S}(3)$ on the primitive surface $S$. It first misses a pair on the elliptic double curve, as in flag B. It is generated at a single mark. The pair already uses both units of loss, so there is no extra low mark in this comparison. The degree-four support sections separate a pair, and the primitive cost-one calculation evaluates a single point. The proper orientation can only have degree four with zero positive gain, since $4(3/2-7/5)=2/5$. Under the signed incidence hypothesis the high and proper terms therefore have total multiplier $V_8-2=51$.

The low contribution is $2\,236\,080\,903\,372$. The correction is $-4(7-2)\cdot 7884\cdot 51=-8\,041\,680$. The rational index is **2,236,072,861,692**. Its charge is primitive and its exponent is $167/15-195/8=-1589/120$. The arithmetic check does not establish the local weights.

## Charged hyperplane terms with three modifications

Here the flag is H, with the same geometric status as the regular marked incidences. All the following checks are needed in addition to the primitive-series calculation. The new fourth terms occur at these absolute grades.

| Model | Rank | Degree and grade $(d,j)$ |
|---|---:|---|
| X5 | 8 | $(14,36),(18,40)$ |
| X5 | 9 | $(14,43),(18,48),(19,48),(22,50)$ |
| X5 | 10 | $(14,49),(18,57),(19,57),(22,60),(23,61),(24,60)$ |
| X6 | 9 | $(11,30)$ |
| X6 | 10 | $(11,36),(14,38)$ |

### Support and evaluation

For X5 in degrees 22 and 26 and X6 in degree 16 one needs a hyperplane gap of at least four. Use the earlier minimal-equation test up to degree three, or four for degree 26. The remaining case has the full initial Hilbert function through that degree. In a split at degree $a$ with pieces on degrees $b$ and $a-b$, if $a-b\ge2$ subtract at least one from $P(n-x)$. Otherwise the second piece would have a linear equation, whose product with the equation of the first piece annihilates the curve and contradicts minimality. This works for a residual exact sequence even on a multiple component. In `section_gap` the resulting minima for first equation of degree two, three and no equation through three are respectively $4,4,8$ for $(5,22)$ and $(3,16)$. For $(5,26)$ the bounds for two, three, four and no equation through four are $4,4,4,23$.

The section test, the low and high primitive evaluations and the high multiples of the hyperplane equation are all checked. At primitive CM cost three the primitive index suffices without further marks. At cost one at most two marks remain, already treated above. At cost zero one needs the following length-three check. At cost two there is a single mark and we check the primitive CM charts separately.

### Three marks on the ground primitive chart

The ground residual curve is a rigid smooth graph or conic. Work on the smooth ambient hyperplane through it and use the two normal equations $a,b$ of the residual curve. Write the hypersurface equation as $ap+bq$. For the ideal or its dual the two-by-two presentation uses these four entries up to transposition and signs. For a quotient $B$ of length at most three the scheme given by its annihilator has length at most three. Indeed a local module of this length is cyclic, dual cyclic or a direct sum of lower lengths. In the only indecomposable noncyclic case of length three the two-dimensional top maps to a one-dimensional socle.

At marks over the curve the values of $a,b$ on this scheme can be varied by normal motions. They lift to volume-preserving jets by integration in the tangent coordinate. The variations of the ambient equation through the curve then supply $p,q$ independently. To see the simultaneous surjectivity, take homogeneous generators of the ambient ideal. Their coefficients give a generating pair in the normal ideal at each point over the curve, and a unit off it. The remaining degrees are at least three in the quintic and four in the sextic. These evaluate onto the entire annihilator scheme, including a triple vertical fibre on X6. Away from the curve only the determinant equation is required. Thus the relation entries acting on the two chosen generators of $B$ vary onto $B^2$ at a nonfree point, and the corresponding one equation varies freely at a free point.

For descent to a general hypersurface, stratify by the local module type and multiplicities and allow the generating vectors to move. The types just listed are smooth orbits with moving support. The ambient relation equations imply that the hypersurface vanishes on the annihilator scheme. In the common ambient space first imposing the hyperplane and then these relations gives independent equations as above. One may first impose the hypersurface on the annihilator scheme instead. This removes one set of normal coordinates. Locally at a nonfree point the hyperplane restriction of the hypersurface has zero differential, so the removed coordinate is transverse to the hyperplane. The determinant condition there can replace the hyperplane equation. At a free point one simply uses the two equations of the surface. Generic smoothness on the strata now gives the required differential rank on the fixed general threefold. The embedded annihilator schemes have embedding dimension at most two. Their local motions can be realized by volume-preserving coordinate jets by correcting the volume in the unused coordinate. This proves the regular marked-incidence test with the length-three trace weight above.

### One remaining mark on a primitive CM sheaf

Here is a local argument that avoids assuming a smooth supporting surface at primitive cost two. This distinction matters, for instance, for a minimal doubled line in a special hyperplane on X5. The calculation compares deformation germs of individual sheaves at the prescribed polynomial. There is no count across stability conditions.

Take a primitive CM sheaf $T$ with $T(r-1)=K_d$ and $T^\vee(1)=K_D$ on $S$, at cost $c=i-1$. Set $l=L_d-c$, $h=L_D-c$, $M=m_{r-1}$ and $U=M+h=V_d-c$. The high and low evaluations at one point are onto, and $H^1(T)=H^1(T(r-1))=0$. The degree inequalities also give $H^0(T)=H^2(T(r-1))=0$. Use the two rows of the hyperplane presentation in the following order.

1. Form $0\to\mathcal O_X\to E_0\to T\to0$, with class $A\in H^0(K_D)$. Lift the low section to a map $\mathcal O_X(1-r)\to E_0$. The other entry of this map has $M$ parameters. Its cokernel is the unmarked sheaf. This follows by presenting $T$ on $X$ and adding the high row and the low column. Modulo the unit the resulting quotient is $T$ modulo the low section.
2. For a mark at $p$ take $E=\ker(E_0\to k_p)$, requiring the lifted section to land in $E$. Then $H^{>0}(E(r-1))=0$. Indeed the section evaluation at the mark is onto by the unit or by $K_d$. The vector space of lifts with both entries allowed has dimension $M+l-1$.
3. Passing between a cokernel $F$ and this last presentation is smooth up to the scalar choices. Put $L=\mathcal O_X(1-r)$. Serre duality gives $\operatorname{Ext}^{0,1,2}(E,L)=0$, so $\operatorname{Ext}^1(F,L)$ is generated by this extension and $\operatorname{Ext}^2(F,L)=0$. The extension therefore lifts uniquely up to scaling and the map $L\to E$ varies freely over the deformation of $E$. Openness preserves injectivity. This also gives the unmarked comparison with the dimension $M+l$ in place of $M+l-1$.

#### Local weight comparison

We give details because the product of ordinary Euler numbers would not, by itself, justify the result at a singular mark. Work with the simple collection $T,\mathcal O_X,P=k_p[-1]$. The only degree-zero maps are scalars and there are no negative maps, by depth and the vanishings just given. Use the analytic cyclic minimal model of the sum with a block-diagonal contraction, as in [van Garderen, Theorems 5.1 and 5.2](https://arxiv.org/abs/2306.00771). Only the analytic deformation potential and the [critical-locus formula](https://arxiv.org/abs/math/0507523) are needed.

For precision, the critical chart is also valid at the strictly triangular extension defining $E$. Twist the minimal model by its upper triangular degree-one matrix. For a deformation over an Artin ring only finitely many compositions contribute, since consecutive constant arrows have bounded path length. The twisted quasi-isomorphism is a quasi-isomorphism by the finite triangular filtration. Its degree-one deformation equations are the derivatives of the cyclic potential about that matrix. The gauge action in degree zero is the vertex rescaling by strict units. Thus this gives the completed germ, with the smooth lifts in step 3 and the free rescalings removed. The matrix can be rescaled into the convergence ball. Equivalently, analytic germs with these isomorphic completions agree by analytic approximation. One can use a local slice after adjoining the lifted section, since only the common scalar fixes the stable presentation.

Let $b$ be the number of generators of $T$ at $p\in S$. Its local square presentation gives $\dim\operatorname{Ext}^1(T,k_p)=b$. In addition to the loops of $T$ and the three position coordinates of $P$, the degree-one arrows are
$$
T\xrightarrow{A}\mathcal O_X,\quad
T\xrightarrow{a}P,\quad
\mathcal O_X\xrightarrow{u}P,\quad
P\xrightarrow{t}T,
\qquad \dim(A,a,u,t)=(h,b,1,b).
$$
Here $a$ and $u$ are the components of the point quotient, with $u$ its value on the unit. At the sheaves being counted $t=0$. Every cycle through the unit contains both $u$ and an entry of $t$. With $W_0$ the potential on $T,P$ the full potential consequently has the form
$$
W=W_0+u\sum_{j=1}^b t_j v_j.
$$
The linear map from $A$ to the $v_j$ at the marked object is the Yoneda product with the unit evaluation, namely evaluation of $K_D$ at $p$ on the minimal generators. The square presentation identifies this with the projection of the high row to the cokernel of the transposed relation matrix at $p$. It is onto. Higher cycles containing only one return $t$ need a loop or give precisely this cubic term. Thus the $v_j$ can be used as independent analytic coordinates in place of $b$ high parameters. The restrictions are $W_0|_{t=0}=W_T$, since the point moves freely, and $W|_{u=0}=W_0$. With $a$ fixed up to scale at a nonzero value, $W_0$ gives the germ of the primitive modification $T_a=\ker(T\to k_p)$.

Write $\nu_T,\nu_a$ for the intrinsic Behrend functions at $T,T_a$. Suppress for now the common sign $(-1)^{U+l-2}$. The marked chart adds $3+2b+1+h+(M+l-1)-3$ variables to the primitive CM chart. The final subtraction removes the three relative scalars of the four objects, including $L$. The primitive point chart adds $3+2b-1$. These counts give the indicated relative parity in either comparison.

* At $u\ne0$ eliminate the $b$ paired coordinates $t,v$ by the nondegenerate quadratic summand. The remaining weight is $\nu_T$. Off $S$ the same conclusion follows with no $t,a$ coordinates.
* At $u=0,v=0$ use a circle with opposite weights on $u,v$. Euler localization of a small invariant Milnor fibre gives the fixed fibre of $W_0$. The weight is $\nu_a$, with $U-b$ projective choices in Euler number for the high row.
* For $u=0,v\ne0$ integrate over the directions $[v]\in\mathbb P^{b-1}$. The other high choices are affine. The coordinate transverse to the zero section is $u$, with $w=uv$ a vector in the tautological line. Changes of scale in $v$ are absorbed by $u$. The map $([v],w)\mapsto w$ is the blowup at zero. The potential is the pullback of $W_0+\sum t_jw_j$. The proper pushforward of the constant function is $1+(b-1)\mathbf1_{w=0}$. By proper base change for nearby cycles, the same linear combination applies to $1-\chi$ of the Milnor fibre, with the functions restricted to the respective pieces. The first piece reduces to $W_T$ by the quadratic pairs and the second is $W_0$. The codimension and the smooth parameters for the second piece are already included in the common ambient sign. Thus this stratum gives $\nu_T+(b-1)\nu_a$.

The sum over the high choices for each $a$ is therefore $(U-1)\nu_a+\nu_T$. There are $l-1$ choices in Euler number for the low section annihilated by $a$. The final $\nu_T$ cancels the corresponding Hom subtraction on the unit side. Explicitly, after integrating the low sections the subtraction at $p$ is $b(l-b)+(b-1)b=b(l-1)$. This leaves the primitive weight of the modification with multiplier $(U-1)(l-1)$ and the ordinary free point term. Twisting $T_a$ by $r-1$ preserves its intrinsic weight. The parity agrees with the low and high signs in the primitive formula. This proves the one-mark reduction without assigning a smooth weight at a singular point. `one_mark_test` checks the evaluations, dimensions, parity and multiplicities. The analytic local argument is a mathematical input to the code.

### Reverse arithmetic checks

The verifier also starts from the exported rational indices. It divides by the signed support multiplicity, inverts the point series by its logarithmic derivative and compares the resulting factors at fixed degree across ranks. In a regular hyperplane row it checks the answer against the separately exported primitive series. For the simple two-orientation cases it reconstructs the complementary excess from the curve factors at other ranks. A positive saturation gain, simultaneous evaluation failures and the equal-slope square require different formulas and are excluded from this last test. The [table check](check_tables.py) compares the numerical MSW tables in these notes with the exports, including the revised columns and recorded changes. It keeps the [rank-two predictions](RANK_TWO.md) separate. These comparisons test the arithmetic and the implementation. The geometric and local weight arguments require independent review.

## Length five in the middle sector of rank ten

The three additional regular H rows have $d=5k$ and $i=5$. The primitive degree is neutral in this reduction.

| Model | $d$ | $j$ | Power of $q$ | $\overline\Omega=\Omega$ |
|---|---:|---:|---:|---:|
| X5 | 25 | 61 | $-2015/12$ | −440,665,712,725,641,250 |
| X6 | 15 | 38 | $-415/4$ | −33,468,949,741,586,700 |
| X8 | 10 | 27 | $-445/6$ | −45,830,994,369,114,840 |

The fixed-charge inequalities, both primitive tests and degree-five evaluation on the finite configurations pass. For CM cost five use the primitive term with no marks. At cost four use the one-mark comparison, and at cost three use the isolated smooth charts described in the neutral calculation, now with at most two marks. The remaining CM chart is the unit. The low and high ordinary degrees are both five.

The ambient transversality argument extends to the unit through length five. In embedding dimension two the new local Hilbert functions are $(1,2,2)$ and $(1,2,1,1)$. In the first case the killed quadratic has rank one or two. In the second the cubic multiplication has rank one. Choose $x,y$ with $x^3\ne0$ and $y$ in the kernel of this cubic. Then $xy,y^2$ are multiples of $x^3$. Changing $y$ by a multiple of $x^2$ kills $xy$, and $y^2$ is zero or normalizes to $x^3$. The new embedding-dimension-three case is $(1,3,1)$ with a quadratic form of rank one, two or three. These give finitely many types. In dimension three the determinant of a linear change can be adjusted by a scalar preserving the ideal. A quadratic jet with prescribed divergence can be subtracted without changing the ideal, since all cubics vanish. The ambient equation still separates these schemes by the same monomial bound. Thus the neutral transversality and incidence argument applies once the point weight is checked.

### Length-five trace weight

Use the earlier direct-sum, transposition and zero-coordinate arguments. [five_points.py](five_points.py) checks the remaining fixed loci for $\operatorname{tr}(Z[X,Y])$. All choices of coordinate weights sum to zero. An invertible linear change of three coordinates multiplies the potential by a nonzero constant. A shear adding a multiple of $X^2$ to either other matrix preserves it.

With weights $1,-1,0$ the fixed potential pairs the weight-zero matrices with the commuting equations on the first two maps. When the zero scheme of those equations is smooth of the computed tangent dimension, use independent equations as coordinates and absorb their multiples into the paired variables. The potential splits into nondegenerate pairs and the zero function. The Milnor Euler number is then zero. For the other weights used below there is no triangle of fixed arrows and the fixed potential vanishes. Circle localization gives the original Milnor Euler number in either case.

For the commuting equations write the spaces in increasing order as $V,W,U$, with maps $b:V\to W$, $\alpha:W\to U$ of weight one and $c:U\to W$, $d:W\to V$ of weight minus one. The equations are
$$
db=0,\qquad \alpha c=0,\qquad bd=c\alpha .
$$
The following dimensions can be checked on the open sets specified. The code computes the Jacobian ranks over the rationals.

* In dimensions $(1,3,1)$ with all four maps nonzero, $b$ is a nonzero multiple of $c$ and $\alpha$ the same multiple of $d$. There is one equation $dc=0$, giving dimension six. When $\alpha,d$ are independent instead, $b=c=0$ and the dimension is again six.
* In dimensions $(2,2,1)$ take coordinates with $\alpha=(1,0)$. Write $d_1,d_2$ for the columns of $d$ and $b_1,b_2$ for the rows of $b$. In our chart $d_1,b_2$ are nonzero. Then $db=0$ eliminates three coordinates and gives $d_2=\lambda d_1$, $b_1=-\lambda b_2$. The first column of $bd=c\alpha$ fixes $c=(-\lambda s,s)^t$ with $s=b_2d_1$. The remaining equations generate exactly $(\lambda s)$. Both $\lambda$ and $s$ vanish at the representative and are independent coordinates there. The tangent dimension is seven before imposing this product. There are two branches of dimension six. After removing the independent quadratic pairs, the fixed potential is $w\lambda s$, with $w$ a free linear combination of the paired coordinates. If $w\ne0$ locally there is another quadratic pair. At $w=0$ the three-factor Milnor fibre has Euler number zero, for instance by the circle with opposite weights on $\lambda,s$.
* For just two spaces of dimensions two and three, with both arrows nonzero, they have rank one. Choose the two image lines, the kernel plane through the smaller image in the three-space and the two nonzero scalars. This gives dimension six. In dimensions $(2,1,2)$ with $b,c$ onto, the other arrows vanish and the dimension is four.

Here is the list of module types to which those checks are applied.

1. Cyclic and dual cyclic modules need only $(1,3,1)$. At quadratic rank one use weights $(3,-4,1)$ on the coordinates, giving weights $(0,3,-4,1,6)$ on the basis. At ranks two and three take the first two coordinates to form a hyperbolic pair and the third orthogonal to it. This gives the first $(1,3,1)$ commuting calculation.
2. For radical square zero, up to duality the top has dimension two and the radical has dimension three. A simple summand would have been removed. The actions on the two top vectors are a pencil of three-by-three matrices from the coordinate space to the radical. A common right kernel gives a zero coordinate and a common left kernel is excluded by generation. If the pencil is regular take an invertible member and put the other in Jordan form. For diagonal form choose independent rows of the two top functionals with weights $+1,-1$. If none exist there is a simple summand. For a single Jordan block of size three order the variables with weights $-1,0,1$ along it. For a block of size two and the same eigenvalue use $0,1$ on that block and $-1$ on the remaining coordinate. This gives the two $(2,2,1)$ representatives. For distinct eigenvalues put the simple eigenvalue at infinity by changing the top basis. Use $-1,0$ on the block and $1$ on the other coordinate, giving the two-space calculation. A singular pencil without common kernels has the two minimal indices one. Indeed the left and right singular blocks each need positive index, using all three rows and columns. In its elementary form one coordinate sends $p$ to $r_1$, a second sends $q$ to $r_1$ and a third sends $p,q$ to $r_2,r_3$. Take the top weights $-1,1$, giving the $(2,1,2)$ calculation.
3. Otherwise both top and socle have dimension at least two. The radical then has dimension three, the socle has dimension two and the second radical has dimension one. In fact if the middle layer had dimension one with the second radical two-dimensional, commutativity would make the successive products span at most a line. Write the basis as $p,q,z,y,w$, with $y,w$ in the socle. Commutativity makes the map from the top to the middle nonsocle line proportional to the map from it to the bottom. Normalize $Xp=z$, $Xz=y$, $Xq\in\mathbb Cw$. The other two operators $Y,Z$ map the top to the socle. Shears by $X^2$ kill their $p$-to-$y$ entries. If either has a $q$-to-$w$ entry, normalize $Yq=w$ and $Zq\in\mathbb Cy$. Change $p$ by a multiple of $q$ to kill $Yp$, and $X$ by a multiple of $Y$ to kill $Xq$, absorbing a $y$ component by changing $q$ by a multiple of $z$. What remains allows $Zp\in\mathbb Cw$. Use weights $(3,-4,1)$ on $X,Y,Z$ and $(0,5,3,6,1)$ on the basis. If there is no such entry, independence allows $Yp=w,Zq=y$, the other two images zero. The weights $(0,1,-1)$ give two spaces of dimensions three and two with both maps nonzero.

Thus every case has trace factor one. The middle-sector calculation still requires the numerical support and evaluation inequalities separately.

## A single missed evaluation on a graph, flag J

This argument concerns the first correction at $d=k+1,2k+1$ when the section in the original orientation is forced and the opposite row evaluates. It gives a separate check of 39 previously conditional entries with unchanged values. [graph_incidence.py](graph_incidence.py) tests the numerical cases and computes the two contributions separately. The proof below does not extend automatically to two marks, to a defective opposite evaluation or to the other residual types.

Write $d=ak+1$ with $a=1,2$, $s=m_1$, $z=s-2$, $l=m_a-m_{a-1}$ and $U=V_d$. Fix a rigid line $R$. The ground curve is given by
$$
I_C=(H)+f I_R
$$
with $H$ a hyperplane through $R$ and $f$ of degree $a$ modulo $H$. Indeed $D_R(a)$ has canonical quotient $\mathcal O_R(a-3)$ without sections. All its sections are multiples of the unit. The primitive ground chart is smooth also at a singular $H$ section. Undoing the twist, the unique section of $D_R$ lifts by vanishing of its first cohomology, dual to restriction of linear forms to $R$. The ideal recovers the rigid $R$ and the hyperplane through it. With the high support the dimension of the CM chart is
$$
n_0=(z-1)+(l-1)+(U-1).
$$

### Curves outside the hyperplane locus at loss one

For $a=1$ the genus is $k$. If there are nonconstant global functions, the equality split of the genus bound has degrees $k,1$ with both pieces maximal. The degree-$k$ pencil $B$ is a subcurve, since both the quotient and the image of multiplication by the shifted function are cyclic. Otherwise the hyperplane slice spans, so quadrics have at least $s+(s-1)$ independent values on the curve. This exceeds $\chi(\mathcal O_C(2))$. A nonzero section of $\omega_C(-2)$ with CM image on a subcurve of degree $x$ gives a section of that subcurve's dualizing sheaf twisted by $-2$ by finite duality. It requires $g_x-1\ge x$. Only $x=k$ is possible and again gives $B$.

The ideal of $B$ surjects onto $\mathcal O_R$, by subtracting the two Hilbert polynomials. The two linear entries of this quotient are independent, since a dependence puts the curve in a hyperplane. Their Koszul relation says that the restrictions of the pencil forms to $R$ are either proportional as an ordered pair to the two entries or both zero. The first locus consists of pencils disjoint from $R$, a space of linear splittings with Euler number one. The second has fibre $\mathrm{PGL}_2$ of Euler number zero. The whole incidence is smooth of dimension $2z$. At zero restriction the four restriction coordinates vary freely and are constrained to the line spanned by the chosen pair.

This description captures infinitesimal deformations. Linear forms and quadrics restrict onto the curve, since they do so on $B$ and the two entries generate the missing values on $R$. In degrees one and two the cohomology ranks therefore persist, by lifting sections and base change. The generator of $H^0(\omega_C(-2))$ lifts and multiplication by linear forms onto $H^0(\omega_C(-1))$ stays surjective. These groups are the corresponding sections of $\mathcal O_B$ and $\mathcal O_B(1)$, since the residual dual terms have negative degree on $R$. Its two linear annihilators thus lift, recovering the pencil. Dualizing the lifted injection from $\mathcal O_B$ recovers the original quotient with flat residual part. The residual line is rigid. The same restriction argument gives the required evaluations in degree $r$.

For $a=2$ the no-quadric estimate is strict. On a quadric $Q$ the semistable case has the rank-two minimal ideal in degree one after twisting. Concretely $I_{C/Q}(1)$ is $I_{R/Q}$, using the empty no-section projection list for its dual and the slope exclusion for a proper image. The embedding into $\mathcal O_Q(1)$ is multiplication by a linear form $H$, since the additional dual term has negative degree on $R$. In an unstable split the numerical bound leaves only $x=1$ and a maximal degree-$2k$ part $B$ of type $(1,2)$. The quotient $I_B\to\mathcal O_R(-1)$ must be nonzero on the linear entry, since a single linear section cannot generate $\mathcal O_R(1)$. Subtracting a multiple of that entry from the quadratic gives the same description
$$
I_C=H I_R+(Q),\qquad Q\in I_R(2),\qquad H\nmid Q .
$$
Here $Q$ is taken modulo $H I_R(1)$. For infinitesimal deformations, sections of $\mathcal O_C(2)$ lift from ambient quadrics by the exact sequence with $\mathcal O_B(2)$ and $\mathcal O_R(1)$. Thus a suitable $Q$ lifts. The inclusion of $I_{R/Q}$ in the unit lifts uniquely up to scale by duality and surjectivity of quadrics on $R$. The same argument in degree one higher recovers $H$. Forgetting $Q$ modulo $H I_R(1)$ gives a smooth projective bundle with the indicated deleted locus. Its dimension is $s+l-3$ and its Euler number is $s(l-1)-2z$. Evaluation for degree $r$ follows from $I_B/I_C=\mathcal O_R(-1)$.

### The intersection with the marked family

For a quotient of the ground CM sheaf by $k_p$ let $u$ be its value on the ambient unit. If $u\ne0$ the high equations evaluate. With $u=0$ the only missed low direction is the canonical quotient along $R$. At that quotient denote the value on the unit of $D_R(a)$ by $\lambda$, after normalizing the other generator to one. With local normal coordinates $x,y$ to the line and $H=xA+yB$, the dual-ideal relations at the quotient have the form
$$
x+\lambda B+u v_1=0,\qquad y-\lambda A+u v_2=0 .
$$
They eliminate $x,y$ near $u=\lambda=0$. Redundant entries in this presentation can be eliminated at a free point. A lift of the low section is $f$ times a lift of the primitive unit plus a form $U'$ of degree $r-1$ times the ambient unit. This leaves the single equation
$$
q=\lambda f(p)+uU'(p)=0 .
$$
The two evaluations are independent coordinates at their common zero, by varying the low form and the degree-$(r-1)$ entry. Away from the canonical quotient a low variation is available. The singular part has $p\in R$, $u=\lambda=f(p)=U'(p)=0$, and is an irreducible family for the fixed $R$ of dimension
$$
m=1+(z-1)+(l-2)+(U-2)=n_0-1.
$$

For the local weight use the analytic cyclic model described above, now for the ground CM sheaf and $k_p[-1]$. The two off-diagonal arrow spaces have the same dimension by the square presentation. Set the reverse arrows to zero. The derivatives in those arrows are the obstruction to keeping the quotient while deforming the CM sheaf and point. They give precisely the incidence just calculated, scheme-theoretically. Indeed the upper triangular twisted object is a sheaf, a point and a varying morphism, and in a local free presentation the morphism is specified by generator values killing the relations. The potential restricted to zero reverse arrows vanishes up to a constant, since the CM chart and the point chart are smooth. Eliminate all independent relation equations with the paired reverse coordinates. One reverse variable $t$ remains at the singular locus. The potential is then $t(q+O(t))$, up to a change of variables and removal of quadratic pairs. The parameter-dependent holomorphic Morse lemma in the four variables of $q$ puts it in the form
$$
t q+g(t,y),\qquad y\in\mathbb C^m,\qquad g(0,y)=0 .
$$

The term $g$ must be checked. The following degeneration shows why the extra CM locus has the dimension needed to force it to vanish. Work at a general point of the singular family so that $f|_R$ has simple zeros and $H$ is smooth there.

* For $a=1$ perturb $H$ so that the pencil with $f$ misses $R$. The family of disjoint unions limits in the Hilbert scheme to the product ideal $(H,f)I_R$.
* For $a=2$ choose linear forms $T,K$ with $T$ cutting out $p$ on $R$ and $f|_R=-KT|_R$. Set $H_\epsilon=H+\epsilon K$ and $Q_\epsilon=H_\epsilon T+\epsilon f$. The ideals $H_\epsilon I_R+(Q_\epsilon)$ limit to $(H I_R,HT,f I_R)$. For the last generators, subtract $H_\epsilon T I_R$ from $Q_\epsilon I_R$ and divide by $\epsilon$.

In both cases the displayed limit is contained in the limiting ideal and has the correct Hilbert polynomial. It differs from $(H)+f I_R$ by a single embedded point, with quotient $k_p$ generated by $H$. The high forms through this limit are exactly those with $U'(p)=0$. They lift, since the ambient high sections surject onto the ground curve and the extra value is supplied by a multiple of $H$. On the family of high supports take the relative dual of the curve ideal. It is flat over the disc by torsion freeness over the parameter. On the special fibre the ordinary dual is the ground hull, since the embedded point disappears under this duality. The relative dual maps into it with quotient of length one by the Hilbert polynomial, supported at $p$. The unit lifts. At the general point the primitive quotient killing the unit is unique. Hence the marked sheaf lies in the closure of the extra CM family.

The dimension of this family is the nonplanar dimension above plus $U-2$, equal to $m+1$ in both cases. Its general member is CM, so it is outside $t=0$, where the point modification persists. For $t\ne0$ the critical equations of $tq+g$ force the four variables of $q$ to vanish. A component of dimension $m+1$ therefore forces all derivatives of $g$ to vanish identically. The closure contains the entire singular family by density. The same dimension argument applies there since a component of this dimension through the point is generically CM. Thus the potential reduces to $tq$. Its Milnor Euler number at the intersection is zero by the circle acting with opposite weights on the paired variables of $q$.

The marked sign consequently agrees with the regular incidence sign everywhere. The extra low choice contributes $2z$ per line before signs. The CM family contributes one or $s(l-1)-2z$ as above. With the common support factor removed, the two signs are $(-1)^{n_0-(U-1)}$ and $(-1)^{\dim(\mathrm{nonplanar})-1}$. This reproduces the corrections in the first-loss formulas and gives flag J when no additional assumption from the other orientation is needed.

## A divisor of two or three points on the graph, flag J

The same crossing of two local families also occurs at the first loss in degrees $d=ak+1$ with $a=3,4$. Put $i=a-1$, $s=m_1$, $z=s-2$, $B=m_a-m_{a-1}$, $l=B+i-1$, and $U=V_d$. Here the supporting section and high evaluation must still pass independently. These are the cases now covered by `larger_graph`.

| Model | Two marks $(r,d)$ | Three marks $(r,d,j)$ |
|---|---|---|
| X5 | $7\le r\le10,\ d=16$ | $(9,21,49),(10,21,59)$ |
| X6 | $7\le r\le10,\ d=10$ | $(9,13,31),(10,13,37)$ |
| X8 | $8\le r\le10,\ d=7$ | $(10,9,27)$ |

### Locating the only missed evaluation

Apply the primitive extension inequality to any torsion-free kernel in degree $d$ through cost $i$. Here $A=(a-1)k+1$. Even at cost $i$ the semistable bound fails, including the separate equal-slope test when $A$ is even. The only possible positive smaller quotient has degree one, and equality is necessary. The extremal factors are $\mathcal O_S(a-1)$ and $D_R$ for a line $R$. The unit in the extension maps to the canonical section of $D_R$. Dividing by that unit gives
$$
0\longrightarrow\mathcal O_S(a-1)\longrightarrow J(-1)
\longrightarrow\omega_R(-1)\longrightarrow0 .
$$
The extension is represented by multiplication on the line by a nonzero section of $\mathcal O_R(a-1)$. Indeed the maximal extension with the unit twisted by $a-1$ has quotient $\omega_R(a-2)$, and the extension group is the corresponding Hom on $R$ by CM duality. Torsion freeness excludes the zero map. Thus $J$ has hull $D_R(a)$ and is its modification on a divisor $Z$ of length $i$ along the canonical quotient. In particular a CM sheaf at positive cost cannot have this failure. Conversely the canonical quotient $\mathcal O_R(a-3)$ has one relation on such a divisor. This gives exactly the lost dimension. The argument also covers a vertical scheme on X8 without assuming that cubics separate the double fibre.

For the remaining marks, the one-mark proof applies at cost two if $i=3$, with the preceding argument supplying the low evaluation. The cost-one primitive chart has at most two marks. The cost-zero chart has at most three, with the ambient argument for rigid graphs given above. For the octic graph, the defining ideal has degrees one and four in the ordinary and extra coordinates. The complementary degree four separates length three. Only the missed canonical quotient needs the extra local analysis below.

### Nonplanar curves

At degree $ak+1$ the required value of $g-1$ is $P(ak)$. Test a first equation of degree $j\le a$ or the full Hilbert function through $a$. The latter fails. For $j<a$ the rank-$j$ threshold excludes the semistable case. If a factor of degree $b$ has the same slope, the integrality of $bd/j-kb(j-b)/2$ is necessary and the energy is at least $kjb(j-b)/8$. The code checks this as well. At $j=a$ the semistable case is the minimal line ideal after twisting, by the section test at rank $a$ and degree one. In a residual split, a piece of degree one lies in a hyperplane, so it cannot require a factor of degree greater than one in a minimal equation. Apply the hyperplane gap also to the other piece whenever its factor has degree greater than one. Only a split on a quadric with one line and the maximal degree-$ak$ part remains. This maximal part is a complete intersection of type $(1,a)$.

The resulting ideal is $H I_R+(Q_a)$ with $Q_a\in I_R(a)$ and $H\nmid Q_a$. In the split case the quotient onto $\mathcal O_R(-1)$ must use the linear form, since a single positive-degree section cannot generate the line bundle on $R$. In the semistable case use the degree-one embedding of the line ideal on $Q_a$. As for quadrics, the quotient of the ideal of $(H,Q_a)$ by $I_C$ is $\mathcal O_R(-1)$. Multiples of $H$ give all the missing values in degrees $a$ and $r$. Thus $Q_a$ lifts in families, the line ideal on it lifts by the unique dual section, and the parameter space is smooth with dimension $s+B-3$. The equation $Q_a$ is taken modulo $H I_R(a-1)$. The Euler number is $s(B-1)-za$, after deleting multiples of $H$ through the graph.

### The local equation at repeated points

At a missed quotient the entire point module is the cyclic algebra $A_Z=\mathcal O_Z$ of the divisor on $R$. Work on an affine chart containing it and write the divisor by a monic polynomial of degree $i$. The coefficient of degree $i-1$ in the remainder gives a linear functional $\tau$ such that $(v,w)\mapsto\tau(vw)$ is nondegenerate. This is true with arbitrary multiplicities, by multiplying a polynomial of degree $j$ by the monomial of degree $i-1-j$.

The critical chart for the point uses a copy of the shifted simple point for each distinct support, with its multiplicity. The curvilinear module is triangular in a filtration basis. Around a cyclic curvilinear point the commuting equations with a cyclic vector cut out a smooth chart: use the cyclic coordinate in companion form and two arbitrary polynomials in it for the other coordinates. Thus the trace potential in the normal directions consists of quadratic pairs. After fixing the cyclic vector using the canonical quotient, the forward equations are the ordinary quotient equations over $A_Z$. At zero reverse arrows the trace is the only point potential. First eliminate its normal quadratic pairs and then the independent quotient equations with their reverse variables. This is the same triangular chart argument used for a single point. It applies to a double or triple point without passing from distinct points by constancy of the weight.

In this chart $\lambda,u$ are now in $A_Z$. The two primitive equations eliminate the two normal coordinates as polynomials in the cyclic coordinate. Of the low sections $i-1$ lift the polynomials of degrees through $i-2$ on $R$. They eliminate exactly these coefficients of the last relation. At $\lambda=u=0$ the remaining quadratic part transverse to the singular family is
$$
\tau(\lambda f+u U'),\qquad \lambda,f,u,U'\in A_Z .
$$
Here $f,U'$ denote the evaluations of the degree-$a$ and degree-$(r-1)$ entries. Both evaluations are independent and onto. The relation is identically zero when $\lambda=u=0$ after the canonical entries have been eliminated. The derivatives there in $\lambda,u$ give precisely the two displayed pairings, so the singular locus is cut out by $\lambda=u=f|_Z=U'|_Z=0$ with the canonical entries zero. This also proves nondegeneracy in the $4i$ transverse variables.

The singular family is irreducible for each $R$ and has dimension
$$
m=i+(z-1)+(B-i-1)+(U-i-1).
$$
The nonplanar family has dimension $s+B-3+U-i-1=m+1$. At general contact choose $T$ of degree $a-1$ cutting $Z$ on the line and $K$ linear with $f|_R=-KT|_R$. The same perturbation $H_\epsilon=H+\epsilon K$, $Q_\epsilon=H_\epsilon T+\epsilon f$ gives limiting ideal $(H I_R,HT,f I_R)$. Its difference from the ground ideal is $\mathcal O_Z$ up to twist. Ambient high sections supply all these values. The relative dual specializes to the marked sheaf, as can be checked at the $i$ distinct points of a general divisor. This puts the entire singular family, including repeated divisors, in the closure. The dimension argument of the one-point case eliminates the higher term in the remaining reverse variable. The circle acting on the two sides of the nondegenerate pairing gives Milnor Euler number zero.

Finally, the missed choices have Euler number $z(i+1)$ from $\operatorname{Sym}^i R$. These replace the $za$ deleted choices. The two signed terms agree in parity and the net correction to the regular $B_i$ is
$$
(-1)^{s+B-3-i}\,N s(B-1).
$$
For two marks this independently reproduces the previous first-loss correction. Three marks supply the additional fourth terms in the table.

## Two further pair calculations, flag J

These use the same critical chart, with an independently verified smoothing component. Both require a regular high evaluation. The code checks the thresholds and dimensions in `elliptic_pair` and `double_fibre`.

### The elliptic residual on X6

This is $d=8$ at ranks $7,8,9,10$, with grades $18,22,26,30$. The maximal degree-two residual $E$ is the elliptic double cover complementary to a graph in a projected line. Its degree-one sections are exactly the pullbacks from that line. Degree two adds the extra coordinate and gives all four sections. In higher degrees the two summands on the line have twists $j$ and $j-2$. The curve is rigid since its pencil lifts by the degree-one restriction, and the residual graph is rigid. The primitive surface through it has a pencil of choices. On it $D_E(2)=I_{R/S}(3)$ by residual duality, where $R$ is the graph.

For the low test use $A=5$ and total cost two. The semistable bound would be equality at rank two in residue two. Equal slopes are impossible by parity. The minimal rank-two object after twisting has a section on the whole quadratic support by the empty projection list and the slope test. It cannot be an extension on $S$ killed by the single equation of $S$. The only strictly smaller positive quotient degree is two, with equality, giving the extremal elliptic quotient and $\mathcal O_S(1)$ as kernel. The same primitive extension calculation as for the graph gives a length-two modification along $\omega_E(1)=\mathcal O_E(1)$. Exactly its pencil of divisors misses an evaluation.

The bound without a quadric gives $g-1\le9$, below the required 11. On a quadric, the semistable equality uses the minimal ideal $I_E$ after twisting. For an unstable split the only possible residual is again $E$. The quotient of the $(1,2)$ ideal has degree two and characteristic $-2$. On the smooth $E$ the linear generator must be nonzero, since a single degree-two entry cannot generate this quotient. It identifies the quotient with $\mathcal O_E(-1)$. Both cases therefore give $H I_E+(Q)$ with $H\nmid Q$. The lifting argument uses the degree-two restriction to $E$ and the degree-one multiples of $H$. The dimension is seven, and the Euler number per graph is $4\cdot5-2\cdot2=16$ after deleting the multiples of $H$.

At a missed divisor the two canonical evaluations have rank one. Their determinant vanishes simply on the pencil in $\operatorname{Sym}^2 E$: the Abel map is smooth, and the obstruction to extending the kernel section is the isomorphism given by multiplication by the unit in degree zero on $E$. Equivalently the map from the normal line to the pencil into $\operatorname{Hom}(\ker,\operatorname{coker})$ is nonzero. This holds at a double branch point too. Thus the quadratic equation in the two-mark proof gains one more paired term. Its factors are the remaining canonical coefficient and the normal coordinate to the pencil. The transverse rank is ten. The singular family has dimension $U+3$ and the new CM family has dimension $7+U-3=U+4$. The perturbation uses $f|_E=-KT|_E$, where $T$ cuts the pencil divisor. Such a factorization holds since the residual section is again of degree one in the hyperplane grading. The same limit and critical-weight argument applies. The missed and open terms give $-(4+16)N$, reproducing the correction $-20N$.

### Full double fibres on X8

Here $d=2a$ with $a=2$ at ranks 6 through 10 and $a=3$ at ranks 7 through 10. The CM primitive part through cost two is the unit. The low curve at cost zero is the inverse image of a plane curve of degree $a$ in ordinary three-space. Its two equations are $H,f$. There is no intermediate nonplanar case.

To classify an extra CM curve, let $\pi$ be the degree-two projection. Filter $\pi_*\mathcal O_C$ by the unit and the extra generator. The pieces are $\mathcal O_D$ and $\mathcal O_{D'}(-4)$ for $D'\subset D$, since the unit annihilator kills the whole algebra. The first piece is pure. Write $q=\deg D'\le a$ and $p=2a-q$. With $P_0(n)=n(n-3)/2$ the ordinary plane genus bound gives
$$
g-1\le P_0(p)+P_0(q)+4q.
$$
Finite torsion can only decrease the right-hand estimate. For $q<a$ this is strictly below the target 4 or 10 respectively. At equality of the degrees purity gives $D'=D$, and the curve is the full inverse image of $D$. The nonplanar $D$ has degree two and genus $-1$ or degree three and genus zero.

* The degree-two family consists of skew lines and doubled lines with conormal quotient $\mathcal O_L$. In the doubled case use an isomorphism from the two normal linear equations to the two sections of $\mathcal O_L(1)$, modulo scale. This fibre has Euler number zero. These ribbons are local complete intersections. Their restricted normal bundle is $\mathcal O_L\oplus\mathcal O_L(2)$ by the conormal sequence of a ribbon. Its two layers have vanishing first cohomology and the dimension is eight. The Euler number is three from unordered skew pairs.
* In degree three a nonzero canonical section would require a subcurve of arithmetic genus at least one. Only a planar cubic could do this. Thus $H^1(\mathcal O_D)=0$, and linear restriction is an isomorphism. The ideal is 2-regular and its resolution has three quadratic generators and two linear relations. The matrix presentation gives a smooth family of dimension $24-(9+4-1)=12$, since generators and relations lift over small extensions and the common scalar is the only stabilizer. The ordinary diagonal torus fixes monomial nets. The ten distinct cubic products condition gives the two linear relations. With no common factor their minors give the net. The enumeration in `twisted_cubic_fixed` gives 46.
* For both families no additional tangent occurs under the cover: the extra Hom from $I_D$ to $\mathcal O_D(-4)$ vanishes on the quadratic generators. Pullback therefore gives the whole smooth chart. The high restriction uses degrees $r$ and $r-4$, both sufficient. This also applies on the double lines by the two independent normal forms.

A pair of ordinary distinct lifts or a double lift imposes just one condition on every pulled-back low form precisely on the full vertical fibre. The fibre locus in $\mathrm{Hilb}^2 X$ is the base three-space. The three ordinary coordinate differences in the length-two algebra cut it out transversely, including at branch points. For example use the extra coordinate as cyclic coordinate and express each ordinary coordinate by a constant and its linear coefficient. The hypersurface determines the two coefficients of the monic quadratic near a full fibre. Imposing $H$ eliminates one ordinary coordinate and its difference. The remaining low equation has a missed scalar equation. Its quadratic part pairs the two ordinary differences in the plane with the two plane derivatives of $f$. The point quotient of the ambient unit supplies another length-two variable, paired with the high coefficient of $H$ as in the graph calculation. The rank is eight. Thus the singular family requires a plane singularity at the projected point, with this high coefficient zero on the fibre. Its dimension is $m=3+2+(B-4)+(U-3)$ for $B=m_a-m_{a-1}$. The CM family has dimension $4a+U-3=m+1$.

For a general singular plane conic, specialize skew lines to two intersecting lines. In coordinates with $H=0$ the plane and $p$ given by $x=y=H=0$, the product of $(x,H)$ and $(y,H-\epsilon z)$ limits to $(H\mathfrak m_p,xy)$. For a general nodal plane cubic write $f=cy^2+(a'-d')xy-bx^2$ with linear coefficients. Use the minors of
$$
\begin{pmatrix}
H+\epsilon a'&\epsilon b\\
\epsilon c&H+\epsilon d'\\
x&y
\end{pmatrix}.
$$
The two minors involving the last row give $\epsilon f$ by a linear combination. The limit contains $(H\mathfrak m_p,f)$, and equality follows from the Hilbert polynomial. For general nonzero parameter no common factor divides the minors, since it would divide the irreducible $f$. Pullback inserts exactly the length-two fibre as the embedded quotient. High forms through it lift and the relative dual has the required marked limit. The dimension argument again removes any extra term in the reverse variable. The signed calculation retains the actual ranks of both low equations, giving 12 extra incidences compared with independent evaluation, followed by the nonplanar contribution 3 or 46. This proves the indicated J rows. The [low-rank cases with both evaluations](#even-complements-on-the-double-octic-flag-g) require a further local analysis.

## Generated pencil quotients at loss two, flag J

This argument applies on X5 for $d=8$, ranks 5 through 10, and on X6 for $d=5$, ranks 6 through 10. [pencil.py](pencil.py) performs the numerical checks. Where a second boundary is present the combined row retains its separate flag.

### The low primitive calculation

Put $a=d-k$, so $a=3,2$ respectively. At cost two write $J=K_d(-1)$ of degree $a$. Its Euler characteristic and that of $J^\vee(1)$ vanish. We need $H^1(J(1))=0$ to lift the hyperplane through the low curve.

On X6 a section in degree one or two would require a line of negative genus or a degree-two curve of genus $-1$. The latter would be two disjoint graph lines. Their projections are skew on a general sextic and they lie in no common hyperplane. On X5 the required genus in degree three is $-1$. A line and conic span the full four-space by the dimension count on pairs, and the multiple and three-line cases have smaller genus. The dual degree-two case on X5 can involve a minimal ribbon. In that case $J(1)$ is its ideal twisted by two on the supporting hyperplane. The two linear normals in the three-space restrict to a basepoint-free pair of quadratics in the conormal quotient $\mathcal O_L(1)$. Together with the linear factors their products span the four cubics on the line. The ordinary quadrics therefore restrict onto the ribbon, proving the required vanishing in this case.

Otherwise all cohomology of $J$ vanishes. Restriction to a general integral pencil curve gives $h^1(J(1))\le1$, by the low-degree bound on the dual restriction of degree $k-a$. Also $H^1(J(2))=0$. Indeed every integral cut maps $H^1(J(1))$ onto $H^1(J(2))$, since the degree on the cut exceeds $2k$. If both groups were one dimensional, the multiplication would vanish on an entire hyperplane of linear forms. Such a subsystem contains an integral cut. In the ordinary three-space or plane its members through a general or fixed point are not all forced to contain one of the finite set of lines, conics or projected graph lines causing a nonintegral cut. The restriction of a CM module is torsion free on an integral cut even through a nonfree point.

If the first group had dimension one, $J(1)$ would have four independent sections on X5, three on X6. Their linear relations on the supporting hyperplane would have dimensions at least five and two respectively. In the two cases the generic ranks of the relation matrices are three and two. Indeed maximal minors vanish on the supporting surface, hence identically by degree. For rank $p$ there can be at most $\binom{p+1}2$ independent linear relations. At a general point, relations vanishing there take their values in the fixed $p$-space of evaluated relations by differentiating the rank bound. Apply induction to the corresponding $p$ independent sections.

The primitive left-kernel vector has degree at most two. Use the maximal nonzero minors. In the four-section case a common factor must divide the cubics, since otherwise each further column is a constant combination of the first three, by extension across codimension two. The entries are independent since the sections are. A linear vector would give a section of $J$. On X6 three relatively prime ordinary quadratic entries have at most a finite base in the plane, hence extend across it by depth, giving a section of $J(-1)$. On X5 the four quadrics give a map of an ideal to $J(-1)$ of degree $-2$. The curve base has degree at most two. A nonplanar curve of degree at least three has at least four linear values and at least three more quadratic values from its plane cut. For a planar curve of that degree all quadrics contain its plane. Thus the map needs exactly degree two and no curve gain, identifying $J(-1)$ with the CM ideal of a degree-two curve. This would be the ribbon considered above, which has only three independent quadrics in its span. These contradictions prove the vanishing.

### The pencil and its quotient

Let $B$ now denote the pencil subcurve. It is forced at the nonplanar loss under consideration. The only equality split by global functions is the sextic split of degrees three and two. For constant functions on X5 the spanning cut of length eight gives at least six quadratic values. To see this choose a maximal plane cut. For lengths four to six the plane gives at least four and its residual at least two. At length three the residual still spans. At length seven the plane part supplies at least five, since no six are collinear on the general quintic section. On X6 the spanning cut has at least four quadratic values, by linear growth in the ordinary plane or the extra coordinate. This forces a section of $\omega_C(-2)$ as in the one-line calculation. The only possible supporting degree is $k$ at maximum genus.

Write $I_B/I_C=A(-1)$, with $A$ generated by two independent sections, of degree $a$ and characteristic two. A general generating section covers each component that is generically cyclic. For a noncyclic rank-two part on a line use the splitting on the reduced line. The possibilities are the following.

* A smooth rational twisted cubic on X5 or conic graph on X6, with $A=\mathcal O_{\mathbb P^1}(1)$.
* A plane elliptic cubic on X5 or the elliptic double curve on X6, with a degree-two line bundle $A$.
* A disjoint line and conic on X5, or two distinct graph lines on X6. Each carries the unit.
* On X6 one graph line with $A=\mathcal O_R^2$.

Indeed the small-curve classification above applies to the cyclic image. A double structure on a line already has characteristic at least three and a triple structure at least five. On a line with noncyclic top the two generators trivialize the two-dimensional generic fibre of multiplicity two. If the total multiplicity is three on a single line, either there are too many generic generators or the nonzero nilpotent layer is a quotient of the positive conormal bundle tensored with the generated top. This exceeds characteristic two. For distinct components the rigid small curves are disjoint. In the last case above both pencil entries vanish on the same graph line. This pencil is unique and the quotient is unique modulo the two target generators. Its kernel is $I_B I_R$. It is nonplanar since no nonzero pencil entry maps to zero. The ideal has a triple structure generically along $R$, unlike the double structure on the elliptic component in the coincident elliptic pencil. The two cases must be counted separately.

Except for the special sextic bundle below, multiplication of the two generators by linear forms is onto $H^0(A(1))$. Linear and quadratic restriction to $C$ is then onto. The argument with $\omega_C(-2)$ lifts the pencil over infinitesimal extensions and identifies the Hilbert germ with that of the two-generator relation. The two linear entries, modulo the scalar, parametrize the relation once the generators of $A$ have been fixed. The rational term has dimension four on X5, three on X6, and Euler number three or two after deleting dependent entries. The distinct-component terms are products of projective spaces of dimensions two and one, or one and one respectively. Their signed contributions are $-6NC$ and $4\binom N2$. For the repeated graph the quotient is rigid, since $\operatorname{Ext}^1_X(\mathcal O_R,\mathcal O_R)=0$. The two restrictions to $R$ determine its pencil uniquely even infinitesimally. It contributes $+N$. High restriction is onto in all these cases, including the special bundle, since $r\ge3$ and the additional elliptic generator in weight two is then available for multiplication.

### The special sextic pencil

Let $E$ be the elliptic residual and $L=\mathcal O_E(1)$. For $A\ne L$ the pencil sequence gives an isomorphism $H^0(L)\otimes H^0(A)\to H^0(LA)$. Both linear entries must vanish on $E$. For each $A$ the choices are a copy of $\operatorname{PGL}_2$, of Euler number zero. For $A=L$ either the same condition holds, or the restriction is a nonzero multiple of the skew relation. The latter gives an affine four-space, with $B$ disjoint from $E$. Its signed contribution to $B_2$ is one per graph.

Here is a check on the weight of the intervening $\operatorname{PGL}_2$. Near it the generated relation space is locally $\delta\lambda=0$ over three smooth parameters, with $\delta$ the Picard parameter and $\lambda$ the extra relation. Indeed the rank drop is simple, by the obstruction to lifting the constant section of $AL^{-1}$ in the nontrivial Picard direction. We must check the full germ of the curve as the rank jumps.

Use linear coordinates $x,y$ along the projected line and $h,f$ normal to it, chosen so that on $C$ one has $h=xu$, $f=yu$. The kernel of $\mathcal O_C\to\mathcal O_B$ is $\mathcal O_E u$, with $u^2=0$. Let $z$ denote the extra coordinate of weight two. All sections of $\mathcal O_C(2)$ come from the ambient space except for $uz$. For an embedded first-order deformation $\phi$ write

$$
D=\phi(yh-xf),\qquad (a,b,c)=\phi(h^2,hf,f^2).
$$

The identities $ya-xb=xuD$, $yb-xc=yuD$ imply that on $B$ the triple is a global constant times $(x^2,xy,y^2)$. It vanishes on the open graph component away from $E$ because the ideal there contains $h,f$. Hence all three lie in $uH^0(\mathcal O_E(2))$. For their $uz$ coefficients and the $z$ coefficient in $D|_E$ one obtains
$$
y a_z-x b_z=x D_z,\qquad y b_z-x c_z=y D_z .
$$
Thus $D_z=0$. The $z$ coefficient on $B$ is the same as on $E$. Lifting $uz$ locally by $zh/x,zf/y$ gives discrepancy $\pm zD/(xy)$ to first order. Its image on $B$ is pulled from $zH^1(\mathbb P^1,\mathcal O)=0$, and $H^1(E,\mathcal O_E(2))=0$. Consequently the extra section lifts as well. Duality lifts the pencil as before, so the Hilbert tangent space has dimension five.

For the local critical description take $I_B$ and $\mathcal O_E[-1]$. They have no negative maps or off-diagonal degree-zero maps. In particular $\operatorname{Ext}^1(\mathcal O_E,I_B)=\operatorname{Hom}(\mathcal O_E,\mathcal O_B)=0$ on global sections because of the intersection with the graph. The Koszul resolution gives four forward and four reverse arrows. The deformations of the two constituents are smooth, of dimensions four and one. On the zero-reverse locus the equations are precisely the generated relations. As in the preceding incidence arguments, remove the scalar and three independent pairs. This leaves a potential $t(\delta\lambda+O(t))$ in six variables. The tangent dimension just computed forces a nonzero coefficient of $t^2$. Eliminating $t$ leaves a unit times $(\delta\lambda)^2$. The Milnor Euler number is zero and the weight constant along this three-dimensional stratum. Its integral vanishes. Thus the elliptic term is exactly the contribution of the disjoint pencils.
### Marked smoothing

Let $V=m_r-rd+P(d)$. At primitive cost one the rational residual $R$ is the twisted cubic or the conic graph. The hyperplane through it is unique. The low sections of $D_R(1)$ are the unit times linear forms. One mark misses a generator precisely at the canonical quotient over $R$. For the other cost-one quintic type the ideal of two skew lines is generated in degree two. At cost zero the residual is elliptic, and $D_E(1)$ adds one section lifting the constant canonical section. A missed pair must be the canonical quotient over a divisor on $E$. Indeed with primitive unit value $\lambda$, the differences of the low sections on a length-two algebra force $\lambda=0$ when linear forms separate the divisor. In the cyclic presentation at a nonreduced point this follows as well by taking the derivative of the section given by the constant linear value, then the derivatives of the affine coordinates. A semisimple two-dimensional quotient cannot miss a direction since the low generators span the fibre. On X6 one must check the double fibres separately, as below.

Away from the double fibres the argument with the functional $\tau$ gives the nondegenerate form $\tau(\lambda f+uU')$ in four variables per point, with the canonical coefficient eliminated for a pair. The singular locus requires both $f$ and $U'$ to vanish on the divisor. Here $f$ is the low linear entry and $U'$ is the high entry of degree $r-1$. The ambient evaluations give independent coordinates.

The following common degeneration supplies the second component. Use a general divisor $Z$ of length one on $R$ or two on $E$, and write $A=\mathcal O(Z)$ with basis $a,b$ such that $a$ cuts $Z$. Write $f|_{R\ \mathrm{or}\ E}=av$. Perturb the hyperplane $H$ through the residual by $H_\epsilon$ restricting to $\epsilon bv$. This lift is possible by linear restriction. The pencil $(H_\epsilon,f)$ maps to $A(-1)$ by sending its two generators to $\epsilon b,a$. The kernel specializes to
$$
H I_Z + f I_{R\ \mathrm{or}\ E} .
$$
Indeed any multiple of $H$ with coefficient vanishing on $Z$ lifts by adding an $\epsilon$ multiple of $f$, since the restriction of the coefficient is divisible by $a$. The stated ideal has the right Hilbert polynomial. The difference from $(H)+f I_{R\ \mathrm{or}\ E}$ is exactly the divisor module, up to twist. On a general such divisor the high equation lifts just when $U'|_Z=0$. The relative dual construction in the graph argument gives the marked limit.

For the elliptic family the unmarked hull dimension is $n_0=1+(s-1)+(V-1)$, and the singular family has dimension $m=n_0-3$. With $p=5,4$ on X5, X6 respectively, the generated family has dimension $2s-p+V-3=m+1$. For the rational family $n_0=s-2+V-2$, $m=n_0-1$, and the generated dimension is $2s-p-1+V-3=m+1$. Thus in each ordinary case the dimension argument removes the higher powers of the reverse coordinate. This also applies over repeated points by closure.

For clarity, consider the double fibre on X6 in the presentation $I_{R_0/S}(2)$, with $R_0$ the complementary graph in the hyperplane $S$. On the projected plane take $p$ normal to its line, $x$ along that line, and shift the weight-two coordinate $y$ by the equation of the graph. In the chart where the quotient on $y$ is a unit put $\lambda=p/y$. In affine trivializations the low evaluation is
$$
(1,\lambda,\lambda x,\lambda^2 y).
$$
The equations of the primitive module, after eliminating $p$, cut out $E$ at $\lambda=0$. The other chart is separated by the affine coordinates including $y$ when $p\ne0$, and by the conormal relation at $p=0$. Equivalently, using $p$ as unit, the section ratios include $x,p,y/p$ and reconstruct $y$. In the chart above, at a vertical pair $y$ is cyclic even at a branch point. Take the difference in the length-two algebra to mean the coefficient of $y$ in its remainder. The three differences generate the ideal
$$
(\lambda_1,\lambda_2\delta,\lambda_2^2),
$$
where $\lambda=\lambda_2+\lambda_1 y$ and $\delta$ is the difference of $x$. At $\lambda=0$ the divisor $\delta=0$ of the vertical pairs is simple, by the Abel map calculation. In particular the only missed quotients are the asserted canonical ones.

Eliminate the constant equation. Pair $\lambda_1$ with a linear coefficient, and the two ambient unit values with the high evaluations. In the remaining equation the dependence is $\lambda_2(\delta F+\lambda_2 G)$ after these six variables are removed. Here $F$ is the coefficient of the third entry and $G$ is a unit at $\delta=F=0$ by the nonzero low section. This reduction follows by writing the three differences in the displayed generators. Terms in the two ambient unit values are absorbed into the high coordinates. At a crossing, after splitting off the seventh quadratic variable the residual function at zero reverse coordinate is a unit times $\delta^2 F^2$.

The two singular branches are both in the generated closure. For $F=0$ use the general elliptic perturbation above. For $\delta=0$ take $A=L$, so that $v$ is constant and the perturbed pencil is disjoint from $E$. Denote the last reverse coordinate by $t$. After splitting the seven squares the potential is $t(Q_7+g(t,\delta,F,\mathbf y))$, where $\mathbf y$ comprises the common smooth parameters. For $t\ne0$ the two generated families give distinct hypersurfaces in the remaining $m+2$ variables. On each, $g$ and its derivatives vanish, since the critical value is constant and their closures meet $t=0$. Both reduced defining equations therefore divide $g$ with multiplicity at least two. On restricting to $t=0$, one contains the $\delta=0$ branch and the other the $F=0$ branch. The exact order of $g(0,\cdot)$ forces simple transverse defining equations there and a unit residual factor. After changing coordinates the local model is
$$
t(Q_7+\delta^2 F^2).
$$
At a general point of either branch this agrees with the nondegenerate argument. At the crossing use the circle with opposite weights on $\delta,F$, then the circle with weights $1,-2$ on the quadratic variables and $t$. The Milnor Euler number is again zero.

These local models give the regular sign on the marked locus. The elliptic missed-pair contribution integrates to zero since $e(\operatorname{Sym}^2 E)=0$. The rational marks give $2T$ on X5 and $-2C$ on X6. The generated rational contributions are $3T$ and $-2C$, respectively. Together with the disjoint and repeated terms above this gives the corrections used by the code.
### Revision of eight X6 values

Relative to `b8c5d24`, including the repeated graph target changes the degree-five cost-two curve factor by $+N=7{,}884$. For rank three this degree is on the complementary side of the representative $d=4$. With $V=m_r-5r+5$ the change in both the rational and integral coefficient is $(-1)^{V-1}(V-2)N$. The multicover term is unchanged. The revised terms at ranks three to five use flag G for the [complementary pencil](#complementary-pencils-in-rank-three-flag-g), [marked matrix](#marked-matrices-on-x5-and-x6-flag-g) and [first graph matrix](#first-complementary-graph-matrices-flag-g) respectively. The higher ranks use the generated-pencil argument above.

| Rank | $d$ | $j$ | Previous $\overline\Omega$ | Change | Revised $\overline\Omega$ |
|---:|---:|---:|---:|---:|---:|
| 3 | 4 | 5 | 85,690,874,916 | −94,608 | 85,690,780,308 |
| 4 | 5 | 8 | −449,208,954,036 | 228,636 | −449,208,725,400 |
| 5 | 5 | 10 | 895,164,181,272 | −457,272 | 895,163,724,000 |
| 6 | 5 | 12 | 1,574,274,825,432 | −804,168 | 1,574,274,021,264 |
| 7 | 5 | 15 | 2,531,186,974,224 | −1,292,976 | 2,531,185,681,248 |
| 8 | 5 | 17 | −3,812,214,528,252 | 1,947,348 | −3,812,212,580,904 |
| 9 | 5 | 19 | 5,463,659,688,264 | −2,790,936 | 5,463,656,897,328 |
| 10 | 5 | 22 | 7,531,824,655,008 | −3,847,392 | 7,531,820,807,616 |

## Degree seven on the quintic

### The first loss, flag J

This is the charge represented by $d=7$ for ranks three through ten. In the first loss $P(7)-1=5$, strictly above all nonconstant-function splits. A spanning cut must give at least five independent quadratic values. Together with the five linear values this exceeds $\chi(\mathcal O_C(2))=9$. Consequently the nonplanar locus contains a pencil quintic $B$, by the dualizing-sheaf argument above. For the quotient $I_B/I_C=A(-1)$ one has $\deg A=2$ and $\chi(A)=2$.

The generated possibilities with two independent sections are the conic with its intrinsic degree-one bundle, the units on two distinct lines, and the two-dimensional trivial bundle on a single line. Indeed the cyclic rank-two support on one line already has characteristic at least three. For noncyclic rank two the normal ideal annihilates the whole module by purity. The two generators trivialize it. Include also the limit of dependent generators for the skew pair.

In every case multiplication of the two generators by linear forms surjects onto $H^0(A(1))$. This includes the dependent limit because linear forms give all four values on the skew pair. The quadrics therefore lift $H^0(\mathcal O_C(2))$. The unique generator of $H^0(\omega_C(-2))$ lifts, as do all sections of $\omega_C(-1)$ by multiplication, since these are just the sections from $B$. Its two linear annihilators lift and give the pencil. Thus the quotient description gives the full germ, including the dependent limit. The targets are rigid. For the conic this follows from rigidity of the curve and $H^1(\mathcal O_{\mathbb P^1})=0$. For the other targets use the vanishing of the first self-extension of the line and disjointness. The high forms restrict onto $C$ for $r\ge3$ by the same multiplication argument.

* On the conic the generated open locus is a smooth five-dimensional relation space of Euler number $6-2\cdot2=2$ after deleting dependent entries. The sign in $B_1$ is positive.
* On skew lines specifying the two quotient maps is equivalent to choosing two hyperplanes, one through each line, inside a common two-plane of linear forms. Away from equality they determine that two-plane. At equality the two hyperplanes specialize to the unique one through both lines. The incidence of the remaining direction is the blowup at this point. Indeed the difference of the two hyperplane coordinates has invertible differential onto the four directions modulo the common form, since the lines are skew. This gives a smooth fourfold of Euler number $9-1+4=12$.
* For $A=\mathcal O_L^2$, both forms vanish on $L$ and the quotient is unique up to change of basis. Its kernel is $I_B I_L$. The two-plane of linear forms is arbitrary in the three-space through $L$. The resulting $\mathrm{Gr}(2,3)$ is smooth of Euler number three. This contributes $-3N$ to $B_1$.

On the hyperplane side the cost-one primitive alternatives are the twisted cubic ideal in degree two, the skew pair just included, and a single mark of the ground conic module. The twisted cubic imposes seven independent conditions on the ten quadrics of its unique hyperplane. It gives $-3T$. On the conic the canonical quotient in $D_R(1)$ is $\omega_R$, with no global section. Thus the point quotient misses one direction exactly along $R$, giving $2\cdot2=4$ additional choices in Euler number per conic. The four-variable local equation is the single-mark equation of the graph argument. To smooth, use the rational perturbation in the generated pencil calculation. Here $Z$ is a point and $v$ has intrinsic degree one. The hull has dimension $n_0=1+3+V-1$, the singular locus has dimension $n_0-1$, and the generated family with high sections has dimension $5+V-2=n_0$. The same argument eliminates the higher reverse term, checking the sign at the intersection.

Together these give the first-loss check in `quintic_seven` in [pencil.py](pencil.py),
$$
B_1=(3e+12)C-12\binom N2-3N-3T.
$$
At rank three the opposite degree eight has no new family at loss one and the two-orientation section argument above applies.

### The second loss and the repeated line

The ribbon at loss two and the point on the curve with repeated target at loss one have different CM hulls. In the latter case a general point of $L$ has multiplicity three in the hull. Let the quintic pencil be $B$. Near $L$ choose coordinates with $I_L=(h,y)$ and $I_B=(h,yq)$ after a change of the two generators. Such a choice exists since at least one of the two linear equations has nonzero differential on $X$. Then
$$
I_B I_L=(h^2,hy,y^2q).
$$
It has three minimal generators everywhere on $L$, even where $q=0$. Thus the quotient of the canonical module by the maximal ideal has dimension two there. Off $L$ the complete intersection has a single canonical generator.

Integrate the mark first. Through $L$ and each point of $X\setminus L$ there is one plane. At a point of $L$ all planes through the line occur and the canonical quotient contributes a projective line. Their combined Euler number per $L$ is
$$
e-2+3\cdot2\cdot2=e+10 .
$$
The same sign as in the hull factor gives $-(e+10)N$ in $B_2$. In addition the ordinary point factor multiplies the change in $B_1$ by $p_1=e$. The [local calculation](#quintic-degree-seven-at-the-second-loss-flag-j) below gives the weights, including at a singular contact. The [complementary pencil calculation](#complementary-pencils-in-rank-three-flag-g) includes the opposite degree-eight boundary at rank three.

### Revision of sixteen X5 values

Against `d34a7a9` the signed curve factors change by $-3N$ at loss one and $-(e+10)N$ at loss two. For $V=m_r-7r+6$, multiply $(-1)^{V-1}(V-i)N$ by $-3$ at $i=1$ and by $-4e-10=790$ at $i=2$. Both the integral and rational coefficients change by this amount. Both rank-three values appear in the [two orientations table](#evaluation-in-the-two-orientations-on-x5-and-x6). Their flags are J and G respectively.

| Rank | $d$ | $j$ | Previous $\overline\Omega$ | Change | Revised $\overline\Omega$ |
|---:|---:|---:|---:|---:|---:|
| 3 | 7 | 7 | 44,350,457,875 | 163,875 | 44,350,621,750 |
| 3 | 7 | 8 | 27,529,006,181,875 | −40,882,500 | 27,528,965,299,375 |
| 4 | 7 | 10 | 109,709,027,375 | 405,375 | 109,709,432,750 |
| 4 | 7 | 11 | 70,739,582,517,500 | −104,477,500 | 70,739,478,040,000 |
| 5 | 7 | 13 | 221,752,289,375 | 819,375 | 221,753,108,750 |
| 5 | 7 | 14 | 144,554,799,057,500 | −213,497,500 | 144,554,585,560,000 |
| 6 | 7 | 16 | −392,151,417,000 | −1,449,000 | −392,152,866,000 |
| 6 | 7 | 17 | −256,815,440,878,750 | 379,298,750 | −256,815,061,580,000 |
| 7 | 7 | 20 | 632,577,583,375 | 2,337,375 | 632,579,920,750 |
| 7 | 7 | 21 | 415,210,593,037,500 | −613,237,500 | 415,209,979,800,000 |
| 8 | 7 | 23 | 954,701,961,625 | 3,527,625 | 954,705,489,250 |
| 8 | 7 | 24 | 627,429,340,590,000 | −926,670,000 | 627,428,413,920,000 |
| 9 | 7 | 27 | 1,370,195,724,875 | 5,062,875 | 1,370,200,787,750 |
| 9 | 7 | 28 | 901,160,768,592,500 | −1,330,952,500 | 901,159,437,640,000 |
| 10 | 7 | 30 | −1,890,730,046,250 | −6,986,250 | −1,890,737,032,500 |
| 10 | 7 | 31 | −1,244,093,962,101,250 | 1,837,441,250 | −1,244,092,124,660,000 |

## Degree twelve on the quintic, flag J

At $r=5$ through 10 set $V=m_r-12r+18$. We supply the tests for the degree-twelve part of [quadric.py](quadric.py), in particular the three boundary points of the repeated-line parameter. The ranks with a complementary degree twelve still have their own section and weight tests.

### Existence and lifting of the quadric configuration

At loss two $g-1=16$. The largest no-quadric bound is 13. The maximum for nonconstant global functions is 15. If the ideal on the quadric is semistable it has the minimal charge after one twist. The rank-two ground calculation gives $I_{R/Q}$ for a conic $R$. A map to $\mathcal O_Q(1)$ is a linear multiplication since the residual $\omega_R(-1)$ has no sections. Thus $I_C=H I_R+(Q)$ for $Q$ through $R$. For an unstable ideal the section bounds permit only the splits with small degrees one or two, both at equality. The larger subcurve is a maximal degree-eleven flag or a complete intersection of type $(1,2)$. Either contains such a complete intersection $D=(H,Q)$.

Put $A=(I_D/I_C)(1)$. The polynomial gives degree two and characteristic one. Write the two generators $a,b$ in degrees zero and one, the images of $H,Q$, with $Qa=Hb$. Off the hyperplane locus $a\ne0$. If the submodule it generates has degree two, the characteristic bound on double and disjoint curves forces $A=\mathcal O_R$ for a conic. If it has degree one, its characteristic is at least one and the quotient has characteristic at least zero since it is generated in degree one. Finite torsion in the quotient would also raise its characteristic. This leaves
$$
0\longrightarrow\mathcal O_L\longrightarrow A\longrightarrow\mathcal O_{L'}(-1)\longrightarrow0 .
$$
In each case multiplication by ambient forms gives $H^0(A(j))$ from $a,b$ for $j\ge1$. The quadric generator supplies the constant on the negative line after the first twist. Therefore ambient forms restrict onto $C$ in degrees at least two. In particular the unique section of $\omega_C(-3)$ lifts, and its multiples give the sections in twists $-2,-1$ because $H^1(A(j))=0$ for $j\ge0$. Its annihilators recover $H$ and $Q$ modulo $H$. Duality on $D$ then lifts the residual quotient over small extensions. The rank test therefore describes the germ even where a quadric acquires extra components.

For a conic one has eight quadratic choices in vector dimension for each $H$, modulo $H I_R(1)$. Delete the multiples of $H$ for the two hyperplane choices in Euler number through $R$. This is the smooth open locus of dimension eleven and Euler number $5\cdot8-2\cdot3=34$ per conic. For two distinct lines the extension splits, and after normalizing the two images the ideal is $H I_L+Q I_{L'}$, where $H$ vanishes on $L'$ and $Q$ on $L$. The choice has dimension ten and Euler number $3\cdot9-2=25$ per ordering of the lines.

For a repeated line the filtration persists uniquely in deformations. Its relative tangent and obstruction groups $\operatorname{Hom}(\mathcal O_L,\mathcal O_L(-1))$ and $\operatorname{Ext}^1(\mathcal O_L,\mathcal O_L(-1))$ vanish. Both line factors are rigid. A choice of lift of the negative generator can be absorbed into $Q$ by adding a multiple of $H$. With the two generators fixed the extension parameter is $v$ in the two-space of conormal maps $\mathcal O_L(1)^2\otimes\mathcal O_L(-1)\to\mathcal O_L$. The condition is $H|_L=0$ and $Q|_L=\partial_v H$. Projectivize the combined $Q,v$ coordinates after quotienting $Q$ by multiples of $H$. This has vector dimension $10+2-3=9$ over the plane of $H$. The three deleted points with zero quadratic coordinate are determined by the conormal determinant below. The open repeated family is smooth of dimension ten with Euler number $3\cdot9-3=24$.

### The ribbon and the hyperplane boundary

On a supporting hyperplane $S$ write the primitive module as $J(2)$ with $\deg J=2$. At cost two $\chi(J)=0$. A section of $J^\vee(1)$ would give a degree-three curve of genus $-1$ on $S$, excluded by the small-curve classification. In particular the disjoint line and conic span the full four-space. If $J$ also has no section, all its cohomology vanishes. Restrict to integral cuts as for degree eight. The dual restriction for $J(1)$ has degree three, so $h^1(J(1))\le1$. Every integral cut gives a surjection onto $H^1(J(2))$. A nonzero last group would force every cut in a codimension-one subsystem to be nonintegral, which is impossible. Thus the primitive calculation in this case has no exceptional section.

A section of $J$ gives the dual ideal of a degree-two curve of characteristic three, necessarily the minimal ribbon $Y$ on a line $L$. To see the genericity of its hyperplanes, the conormal sequence gives a surjective matrix of quadratics
$$
\mathcal O_L(-1)^3\longrightarrow\mathcal O_L(1)^2 .
$$
Its minors are the three first normal quartics defining the quintic along the line. Conversely a general such matrix gives the sequence by its minors. These quartics can be prescribed in the equation along a fixed line. For a general matrix, contracting by a direction in $\mathbb P^1$ gives a pencil of three-by-three matrices on quadratic coefficients. The determinant has three simple roots, each of rank two. This is an open nonempty condition, as is pointwise surjectivity. The roots correspond to the three pairs of a ribbon and a hyperplane that contains it. The same three pairs are deleted in the nonplanar repeated family.

At each root $Y$ is Cartier on $S$. Locally write $I_Y=(x,y^2)$ in transverse coordinates, so $H=xA+y^2B$. At zeros on $L$ of $A$ the coefficient $B$ is nonzero generically. Indeed the complementary conormal quadratic $A|_L$ is nonzero and the second normal jets in the quintic equation can be prescribed independently of the first. This gives the claim even at those zeros.

The primitive divisor is isolated and reduced. Here is the tangent check on the possibly singular surface. The normal bundle $N_{Y/X}$ has exactly one global section, changing the ribbon direction. Its restriction to $L$ is an extension of the two negative line bundles of degrees $-1,-2$ from the generators $x,y^2$. Tensoring this restriction by the square-zero ideal $\mathcal O_L(1)$ gives just one section. The map to $H^0(\mathcal O_Y(1))$ is injective and its image is complementary to the restrictions of $H^0(\mathcal O_S(1))$ by the simple determinant root. The latter subspace has dimension four in a five-space.

The connecting map from this five-space in the normal sequence lands in $H^1(N_{Y/S})$, dual to $H^0(\mathcal O_Y(1))$ by adjunction. Its kernel is the one-dimensional ribbon direction. Its image annihilates that same direction, by duality of the normal sequence using $\det N_{Y/X}=\omega_Y$. Hence restriction from $H^0(\mathcal O_S(1))$, followed by this map and then dual restriction to $H^2(\mathcal O_S)$, is an isomorphism. This is the obstruction to lifting the divisor line bundle. It is obtained by first lifting its local equations and then the transition functions. Since $H^1(\mathcal O_S)=0$, there is no other tangent.

Here $h^1(J(2))=h^0(\mathcal O_Y(-1))=1$ by duality and the ideal sequence. Thus there are ten low sections instead of nine, all multiples of the unit by quadrics. The corresponding curve ideal is $H+Q I_Y$ in generator notation. In a first-order embedded deformation, the image of $H$ modulo ordinary linear forms belongs to a one-space, the extra value in $H^0(\mathcal O_Y(-1))$ from the quadratic generator. If this image is zero the hyperplane lifts. Its tangent in the incidence has dimension nine, the projective choice of $Q$ on the rigid primitive chart. The full tangent has dimension at most ten.

The tenth parameter is realized in the generated quotient. Keep $A=\mathcal O_Y(-1)$ with $b$ its cyclic generator after twist. Vary the ribbon direction and the hyperplane through $L$, and take $a=\alpha$ times the nilpotent section of $A$. The relation in this chart reads $\partial_v H=\alpha Q|_L$ with $v$ a normalized direction. By the simple root this solves for the two hyperplane parameters and $v$ near $\alpha=0$. For $\alpha\ne0$ this is precisely the repeated open family. Since it is ten dimensional, the tangent bound proves smoothness at the boundary. The sign is positive and one extra choice at each of the three roots restores the three deleted contributions.
### The two marked loci

On the ground $D_R(2)$ of a conic, the canonical sections are the constants. The missed pair is the canonical divisor quotient over any $Z\in\operatorname{Sym}^2 R$. Quadrics separate the two points including double points, so the two-point argument gives the rank-eight transverse form. Let $T$ be a linear form cutting $Z$ on $R$. At general contact factor the low quadratic as $f|_R=-KT|_R$. Set $H_\epsilon=H+\epsilon K$ and $Q_\epsilon=H_\epsilon T+\epsilon f$. The limiting ideal of $H_\epsilon I_R+(Q_\epsilon)$ is $H I_Z+f I_R$ by the argument for divisors on a graph. The high entry vanishes on $Z$ and lifts. The relative dual gives the marked limit. The hull has dimension $1+10+V-1=V+10$. The singular family has dimension $V+7$ and the additional CM family has dimension $11+V-3=V+8$. This removes the higher reverse terms. Thus $2\cdot3$ marked choices restore the deleted conic terms with the same sign.

At cost one $I_T(3)$ for a twisted cubic is generated. On the unique hyperplane of a skew pair, the twisted dual ideal has only unit multiples since the canonical term on each line is $\mathcal O_L(-1)$. It misses one direction at a canonical quotient over either line. At a marked point on $L$ take $T$ linear cutting the point and choose $K$ with $f|_L=-KT|_L$ and $K|_{L'}=0$. The skew condition allows these prescriptions. With the same perturbation the ideal $H_\epsilon I_L+Q_\epsilon I_{L'}$ limits to $H I_p+f I_{L\cup L'}$. Indeed $H I_L+HT I_{L'}$ gives $H I_p$, and subtracting the multiples of $H_\epsilon T$ gives the last generators after division. The high forms and relative dual lift as before. The unmarked dimension is $9+V-2=V+7$, one more than the singular dimension. The extra CM dimension is $10+V-3=V+7$, as required for the one-point equation. This restores four choices per pair.

Finally the total correction at loss two is
$$
-(34+6)C+(2\cdot25+4)\binom N2+(24+3)N=27N^2-40C .
$$
The coefficients agree with the earlier R calculation. The new argument addresses the six low-side applications of this correction.

## Small curve ideals, flag I

[The two-chart calculation](line_ideals.py) adds 48 coefficients. On X5 in degree two it covers losses $3\le i\le r-1$ for $4\le r\le10$. On X5 in degree three it covers $5\le i\le r-2$ for $7\le r\le10$. On X6 in degree two it covers $4\le i\le r-3$ for $7\le r\le10$. The earlier short formulas serve as an overlap check. These are counts in the original fixed-charge problem. No known positive-degree series is an input.

### The surface ideal presentation

Use the conjugate residue, which has the same MSW coefficients in the conventions of the tables. The section test is applied to the CM surface dual. It forces the curve presentation, and dualizing embeds the CM hull in the unit of the surface $P_r$. The finite modification is consequently $I_{W/P_r}$ for a subscheme $W$ of degree $d$ and characteristic $i-P(d)$, possibly with embedded or isolated points. Conversely all such ideals are stable. A proper subsupport of rank $a<r$ in the surface unit has slope at most $-r/2-(r-a)/2$, strictly below $-r/2-d/(kr)$ here. A proper ideal of full rank has smaller reduced polynomial.

The ambient ideal $I_W$ has no first cohomology in twist $r$ by the bounds below. Hence the fibre of supports is $\mathbb P^{V-i-1}$, $V=m_r-rd+P(d)$. The forgetful map from this incidence to the sheaf chart preserves the germ. Indeed the support lifts by the determinant off the finite defect and extends across it. The determinant annihilates the module there as well by purity, applied successively in an Artin filtration. The embedding into its unit is unique up to scalar by $2P(x)<rx$ for $1\le x\le d$. Its obstruction group $\operatorname{Ext}^1_{P_r}(I_{W/P_r},\mathcal O_{P_r})$ is dual to $H^1(I_{W/P_r}(r))=0$. Lifting the embedding recovers a flat quotient by the local flatness criterion. Thus the incidence is a smooth projective-space bundle over the ambient Hilbert chart, with sign $(-1)^{V-i-1}$. We compute its base directly.

### An evaluation bound including nonreduced curves

Let $C_0$ be the CM part, $c=\chi(\mathcal O_{C_0})$ and $n=i-P(d)-c$. A general linear projection to a line is finite flat of degree $d$ on $C_0$. Its direct image splits by the trace as $\mathcal O\oplus J$, where $J$ has rank $d-1$ and degree $c-d$. On X5 ordinary forms of degree $d-1$ generate fibrewise, since each fibre has length $d$. Choose $d$ sections generating $J(d-1)$ on the base. The rank-drop condition has codimension two and the base has dimension one. The kernel of $\mathcal O(1-d)^d\to J$ has degree $-c-d(d-2)$. This proves surjectivity of homogeneous restriction for $j\ge c+d(d-2)-1$ with $j\ge d-1$. Also $H^1(\mathcal O_{C_0}(j))=0$ for $j\ge d-2$. The ordinary ambient ideal is therefore regular in degree
$$
b=\max(d,c+d(d-2)).
$$
Its generators of degrees at most $b$ and forms of degree $n-1$ give surjectivity onto any length-$n$ quotient when $r\ge b+n-1$. The same bound at $n=0$ suffices for the curve. This includes all multiple structures on a line without imposing a reducedness hypothesis.

On X6 use degree two to generate the traceless line. The kernel of $\mathcal O(-2)^2\to J$ has degree $-c-2$, yielding restriction for $j\ge c+1$ when $c\ge2$. The ideal sheaf is generated in degree $b=\max(4,c+2)$. To check this, write the remaining coordinates as two linear and one quadratic coordinate over the two coordinates of projection. Use the bundle of their monomials through weight four, each summand twisted by minus its weight. Its kernel over the direct image is generated in twist $b$, by first cohomology vanishing in twist $b-1$. These relations suffice locally, since a product of weight three or four reduces on each base chart to weight at most two. Higher products then reduce inductively. Vary the projection to cover its base locus. For a finite quotient use the standard-monomial bound for $r-b$. For $c=1$ the conic graph has generators through weight two. For $c=0$ the double elliptic curve has, modulo its linear entries, the graph module of twist $-4$. The two linear entries evaluate first, then degree $r-4$ on the graph suffices for $n$ values. `separates` checks all possible $c,n$.

### Local weights at the isolated curves

The classification in the small-curve section applies to the reduced supports. All multiple components here are on isolated lines. Distinct components of the same configuration are disjoint. An isolated smooth rational curve appearing here has normal bundle $\mathcal O(-1)^2$, since it has no embedded tangent and the normal degree is $-2$. Its formal neighborhood agrees with the zero section of that bundle. Successively lift the transverse coordinates and retraction over the powers of the ideal. The obstruction groups in degree one for the tangent and normal bundles tensored with positive symmetric powers of the conormal vanish.

Subschemes with fixed Hilbert polynomial supported on this curve lie in a finite thickening. Formal changes of coordinates identify the punctual strata and the completed embedded deformation functors, including deformations over arbitrarily long Artin bases. The local Behrend function is preserved by this identification, by [étale comparison for isomorphic completions](https://stacks.math.columbia.edu/tag/0CAT). Use the fibre torus and the torus of the base line to integrate the Euler number on the strata. The local model can be compactified by the projective bundle of the normal bundle plus a trivial summand, with anticanonical divisor three times infinity. The subtorus preserving the volume form gives an equivariant symmetric obstruction theory away from that divisor. We use [Behrend and Fantechi, Propositions 1.27 and 2.4 and Theorem 3.4](https://arxiv.org/abs/math/0512556) for the local sign at a fixed ideal with no invariant tangent. All fixed ideals used here are tested for this condition.

The isolated smooth elliptic components need no toric model. The unmarked germ is reduced by rigidity. The local factors for any finite defects along such a curve depend only on the local types at their supports. Here is a useful argument for the assertion. Over an Artin base an embedded deformation of a smooth curve with point defects determines a deformation of the smooth curve away from the defect points. This deformation extends across them. In a local projection to a parameter disc the finite algebra is flat over the Artin ring and has a finite free resolution over the relative disc. Indeed a free presentation can be chosen by lifting one on the closed fibre, whose first syzygy is free. Take alternating traces of multiplication by the two transverse coordinates on this resolution. On the punctured disc these are their actual values on the rank-one graph. Thus the graph extends with no poles. Every equation of the deformed subscheme vanishes on that graph by restriction to the punctured disc, and its quotient over the graph ideal is a flat point module. Rigidity makes the extended curve constant. Conversely the finite quotient of the fixed ideal recovers the deformation. The local germs consequently split over distinct marked points, and the smooth pair has the same formal coordinates at every point. The Euler number of every nonempty ordered configuration of distinct points on a smooth elliptic curve is zero. Finite permutations of support labels preserve this cancellation. Only the unmarked elliptic term survives after removing the ordinary point factor.
### A finite monomial calculation

A fixed ideal has the same transverse staircase $\lambda$ at the two ends of the rational curve. Use base and normal coordinates $(t,x,y)$, with $(t^{-1},tx,ty)$ at the other end. A box $(b,c)$ of the staircase contributes $\mathcal O(b+c)$ to the CM direct image. Write $m=|\lambda|$ and $q_\lambda=\sum_{\lambda}(b+c+1)$. In addition each chart has a finite downward-closed set outside the infinite columns over $\lambda$, downward closure being taken together with the columns. Starting with those columns, adjoin one minimal generator of the ideal at a time, identifying coincident diagrams.

For every pair of diagrams the code computes $\dim\operatorname{Hom}(I,\mathcal O/I)$ on the two charts. At weight $(u,v,w)$ a minimal generator of exponent $\mathbf a$ has at most one scalar image, on the standard monomial of exponent $\mathbf a+(u,v,w)$. Each least common multiple of two generators equates the scalars if the shifted multiple is standard. Missing images have scalar zero. These relations generate the monomial syzygies. On the overlap compare the scalars on the minimal transverse generators at weights $(u,v,w)$ and $(v+w-u,v,w)$. The kernels of restriction add, and the common image is the intersection of two spaces described by equality and zero constraints.

The enumeration of weights is finite. Images in the finite boxes are listed outright. A nonzero image in an infinite column survives localization and must occur from both charts. The input base exponents at the two ends are bounded by the two finite sizes. The sum of the output base exponents on a minimal transverse generator is the sum of the inputs plus $v+w$, which is at most the total finite size plus $m-1$. The weight bound in `local_tangent` includes this last exponent.

The diagonal weights $(u,u,u)$ are exactly the weights trivial on the volume-preserving torus. None survives, so a generic one-parameter subgroup gives the fixed-point sign. Let $l$ be the total finite size at the ends. In every tested pair the dimension has parity $q_\lambda+l+m$. The check exchanges the normal coordinates for transposed diagrams.

| Staircase | $q_\lambda$ | Maximum $l$ | Pairs checked | Weights in one normalized chart |
|---|---:|---:|---:|---|
| $(1)$ | 1 | 11 | 75,095 | $1$ |
| $(2)$ | 3 | 18 | 17,645,949 | $1,2$ |
| $(3)$ | 6 | 5 | 659 | $1,2,3$ |
| $(2,1)$ | 5 | 6 | 3,334 | $1,1,3$ |

To state the arithmetic check, let $A_\lambda(t)$ count the one-chart finite boxes and divide it by the ordinary one-point series $M(t)=\prod_{j\ge1}(1-t^j)^{-j}$. A rational component removes two units of Euler number from the ordinary point locus. Thus the normalized contribution has the square of $A_\lambda/M$. In the finite windows of the table the quotient agrees with the product of $(1-t^a)^{-1}$ over the weights $a$ in the last column. The generator uses the box enumeration, while `ideal_curve_factor` in [verify.py](verify.py) uses the displayed finite product check and the exported rank-one terms.

The sign from the support bundle supplies $(-1)^i$ after removing the common $(-1)^{V-1}$. Together with the tangent parities this leaves $(-1)^{P(d)+\sum m}$ on a configuration, where the sum is over rational components. Each contributes the monomial $t^{q_\lambda}$ times its normalized square. Take coefficient $t^{i-P(d)}$, summing over configurations. For degree two the possibilities are a conic, two distinct lines, the two orientations of a double line, and the sextic elliptic residual when applicable. For quintic degree three they are the elliptic residual, twisted cubic, line with conic, three distinct lines, a line with a double line, or one of the three staircases of size three. This recovers all shorter formulas in their overlap ranges.

## Three marks on a linear pencil, flag Q

Here $d=k$. These terms start in rank four on X5 and five on X6 and X8. See the [extension to rank five on X8](#three-further-terms-from-the-existing-evaluation-tests). Write $s=m_1$ and $h=h_{1,0}[3]$. The fixed-support bounds through loss three force the ground complete intersection, its marks or one of the isolated primitive residuals in the neutral primitive calculation. The latter has $\chi(K)=s-3$, no sections of $K$, and $s-3$ sections of $K^\vee(1)$. For the skew difference on X5 these are linear forms through one line times the other line's section. For the graph curves on X6 and X8 the section is unique. In fact any extra independent section would yield a moving family of the same isolated curves. The projective fibres consequently have dimensions one or zero. The degree-one restriction is onto for these residual curves. For the quintic this follows also from $H^1(K^\vee(1))=0$ by duality and the two sections. Thus their supporting hyperplane lifts. The primitive tangent test above supplies their signs.

For the complete intersection the canonical marking is a scheme $Z$ on the pencil curve. Write $j(Z)$ for the rank of linear evaluation on a length-three scheme in $X$. The fibre of hyperplanes has Euler number $s-j(Z)$, and the fibre of pencils has Euler number $\binom{s-j(Z)}2$. The relevant signs are $(-1)^{s-1}$ for the primitive unit and $+1$ for the pencil. The rank is two or three except for the full triple fibre of X6, where it is one. Consequently
$$
\binom{s-j(Z)}2=(s-3)(s-j(Z))-\binom{s-2}2+[j(Z)=1].
$$
The exceptional fibre locus has Euler number four. The non-unit primitive contributions enter the pencil with the factor $(-1)^{s-1}(s-3)$ as well. Adding them gives
$$
B_3=(-1)^{s-1}(s-3)h-\binom{s-2}2 p_3+4[k=3].
$$

For the sign on the marked incidence, the two hyperplane equations must be varied together. Work first in the smooth ambient linear subspace cut out by the two ordinary equations. At each length-three configuration the ambient defining section of $X$ surjects onto its algebra. This includes the vertical triple. For a fixed algebra type in the moving subspace, generic smoothness therefore gives transversality of the remaining equation. Equivalently, first impose $X$ and then vary the two equations. The subspace conditions are independent normal translations on the configuration in the smooth ambient chart. The resulting motions on the threefold are realized by volume-preserving jets as in the neutral primitive argument. The point test therefore applies. The two high coefficients are of degree $r-1$ and evaluate by the numerical check in the code.

### Independent pencil integrals

[pencil_marks.py](pencil_marks.py) computes the two marked Euler numbers separately. For a point of the Grassmannian the ambient space for a pencil is a plane on X5, or the total space of the weight-$w$ line bundle over a line on X6 and X8. For a single hyperplane raise the base dimension by one. Compactify the line bundle by the section at infinity. The monic hypersurface equation misses infinity. In the relative Hilbert scheme of $n$ points, the family on $X$ is cut out by the evaluation bundle $E$ of rank $n$. Denote the tangent bundle of the relative Hilbert space including the base by $T$. For the smooth zero locus use
$$
\int c_n(E)\,[c(T)/c(E)]_{\dim T-n}.
$$
Here the plane Hilbert schemes are smooth and for the threefold calculation only length three is needed. Its monomial charts have the three curvilinear generators, or the four generators $u^2,uv,v^2,w$. In the latter case the quadratic images lie in the span of $u,v$ by the linear syzygies. The image of $w$ is free, giving dimension nine, the dimension of the smoothable family. These are also the local forms of every punctual scheme of length three.

At a coordinate plane ideal use function weights $u,v$. The tangent weights per standard box with arm $a$ and leg $l$ are $-(a+1)u+lv,au-(l+1)v$. They follow by grouping the generator images along the two edges of the staircase using the adjacent monomial syzygies. Add the Grassmannian weights, and use the standard monomial weights shifted by the equation weight for $E$. On X6 and X8 choose the extra coordinate of weight zero in the localization torus. At infinity the restriction has a trivial quotient given by the leading term, hence top Chern class zero. This explains why no charts at infinity are needed. The verifier repeats all integrals at a second generic set of weights.

| Model | Unit with three marks | Pencil with three marks | Non-unit primitive index | $B_3$ |
|---|---:|---:|---:|---:|
| X5 | −2,445,625 | −1,189,250 | 8,262,750 | 15,336,250 |
| X6 | −1,535,628 | −224,040 | 144,929,232 | −145,153,272 |
| X8 | −4,291,912 | −187,576 | 128,648,224 | −128,835,800 |

The first two columns are ordinary Euler numbers. Subtract the signed unit contribution from $h$ for the third column. On X5 this recovers the ordered count $N(N-1)$ of skew lines. On X6 it gives the projected elliptic cubics with a quadratic lift. On X8 we can also compute this number directly.

## Degree two on X8 through loss five, flag Q

### Graph conics on the double cover

Shift the coordinate of weight four so the equation reads $z^2=F_8$. Use plane conics $D$, including singular conics, and write $E_j=H^0(D,\mathcal O_D(j))$ for the tautological bundles. They are the degree-$j$ plane forms modulo the multiples of the conic. The general octic restriction never vanishes identically since $E_8$ has rank 17 over a base of dimension eight. On $\mathbb P(E_4)$ let $s$ denote a representative of the tautological line. The square condition gives a section of
$$
\mathcal O(2)\otimes(E_8/\langle F_8\rangle).
$$
The rank and dimension are both 16. When $s^2\ne0$, variations in $F_8$ give transversality. A general equation avoids all lower dimensional types of conics there. Each solution gives two graphs.

When $s^2=0$, the conic is a double line $\ell^2=0$ and $s=\ell b$ for a binary cubic $b$ up to scale. The smooth locus of these solutions, including all nonzero $b$, is a projective three-space bundle over plane-line flags, of dimension eight. Its eight normal variables are a binary quadratic $q$ in the perturbation $\ell^2-q$ and a binary quartic $v$ in the perturbation $\ell b+v$. Their images in $E_8$ are $qb^2$ and $2\ell bv$. These span an eight-space even when $b$ has multiple roots. Requiring $F_8$ in this space costs nine conditions, so the general $F_8$ gives injective normal derivative everywhere. Subtract the excess integral on this locus, using the quotient of the section bundle by the normal bundle. Both integrals are evaluated by the ordinary fixed-coordinate formula in [branch_lines.py](branch_lines.py). For the quotient by $\langle F_8\rangle$ the Chern calculation subtracts a trivial line before twisting.

The total integral is $63{,}418{,}368$ and the excess is $-905{,}744$. Thus the count of conic graphs is $2(63{,}418{,}368+905{,}744)=128{,}648{,}224$. This agrees with the primitive calculation without using it as an input.

### Lines meeting the branch surface

For a line in the base write $\lambda$ for the partition of eight given by its contact orders. A general branch polynomial contains no line. Only partitions with at least four entries occur. For multiplicity counts $m_j$ take the product of $\mathbb P(\operatorname{Sym}^{m_j}U^*)$ over the Grassmannian of lines with tautological bundle $U$. A collection of binary forms $g_j$ specifies $\prod g_j^j$. The octic modulo this line in $\operatorname{Sym}^8 U^*$ is a section of rank eight, transverse by variation of the equation. Use the preceding Chern formula to find the Euler number. To isolate the exact partition, subtract coarser partitions in order of increasing number of entries. The multiplicity is the number of distributions of the factors among the distinct roots with those orders. The functions `incidence`, `splits` and `strata` do these steps. The strata sum to six and the $(2,2,2,2)$ stratum gives $14{,}752=N/2$.

At a root of order $j$ the curve has local equation $y^2=x^j$. Write a colength-$n$ punctual ideal in triangular form with generators $x^a,x^b(y+h)$, where $a+b=n$ and $a\ge b$. Invariance under multiplication by $y$ is equivalent to $h^2=x^j\bmod x^{a-b}$. Modulo that power the Euler number of the choices is one when $a-b\le j$, and otherwise two for even $j$ or zero for odd $j$. This includes $a=b$. Away from the roots use smooth point series with total exponent $4-2\ell(\lambda)$ in the power of $(1-t)^{-1}$. The resulting Euler numbers of marked pencil curves through length five are
$$
(6,-888,43076,-187576,-358618,-501056).
$$
The relative plane Hilbert integral independently reproduces every entry. For lengths four and five smoothness can be seen directly. A line can move the coefficients of all the local deformations modulo $(y,x^{j-1})$ independently. This follows from transversality of the contact strata, whose normal spaces are exactly these coefficients. At a marked subscheme the ambient motions in $y,x$ supply the remaining derivative ideal. They extend to volume-preserving motions on $X$ by compensating the divergence in the unused normal coordinate. That coordinate can be translated independently by any function of $y,x$. Thus both low equations pass the local sign test. For the high coefficients one has $r-1\ge5$ and the order-five point calculation applies.

### Other degree-two supports

A degree-two curve projecting to an ordinary conic is its graph. A double cover of a line is the pencil just counted. Each split fibre over a line is included there, including the pair of conjugate graphs meeting in four points. Distinct projected lines of isolated graphs are skew, by imposing the two square restrictions on intersecting lines. The remaining possibilities through loss five are a disjoint pair of graphs and the minimal ribbon on one graph. The conic graph enters at loss three. The disjoint pairs enter at four with multiplicity $U'=\binom{N}2-N/2$. At loss five the ribbon has a projective line of choices and sign $(-1)^{1-5}=1$.

The high equation evaluates on a conic graph and two marks. Its linear and quadratic generators leave, on the conjugate conic, the twist $r-4$, which separates length two. On two skew graphs the quadrics through the projected pair and the lifted graph equations give the one-mark test. For a minimal ribbon the two projected linear normals give quadratics in the conormal quotient and the remaining generator gives a quintic. They have no common zero. A nonzero quadratic together with a suitable quintic combination is coprime and their products fill degree $r+1$ for $r\ge6$. The ribbon tangent and the smooth graph argument therefore apply.

For $c=3,4,5$, subtract $(c-2)$ times the graph conic count from the marked pencil number, add $\binom{c-1}3U'$ from four onward and $2N$ at five. The last two signed factors are $177{,}558{,}438$ and $1{,}354{,}467{,}296$.
## Three marks on a quadric or cubic flag

[graph_incidence.py](graph_incidence.py) treats three more low degrees. Put $d=ka$, $b=m_a-m_{a-1}$ and $V=m_r-rd+P(d)$. The opposite evaluation test is imposed separately. For the third loss the primitive unit, with its point modifications, and the isolated cost-three primitive modules listed above suffice.

### Quintic degree ten, flag H

The no-quadric bound is at most nine, and the unstable split on a quadric is at most eleven, below the required 12. A semistable ideal on a quadric after a twist by one is a rank-two neutral CM sheaf at cost three. Its list of section-free projections is empty. A proper image of the unit on a single hyperplane has slope $-1/2$, strictly above the required $-1$. A full section between CM modules of the same flux would have zero-dimensional cokernel, excluded by depth unless it is an isomorphism. This contradicts the cost. Thus the hyperplane reduction suffices.

The quadrics separate every length-three algebra. For the primitive cost-three chart of a skew difference the twist by two has vanishing first cohomology. Indeed start with quadrics through one line, and the extra term on the other line has degree $-1$. Thus for ranks five through ten the regular reduction gives $B_3=-7h_{1,0}[3]=-40{,}719{,}875$.

### Sextic degrees six and nine, flag J

The ranks start at six and seven respectively. Here $a=2,3$ and $b=7,13$. The non-unit primitive at cost three becomes the elliptic ideal in degrees $3,4$ on its hyperplane. Its first cohomology vanishes by restriction from the projected plane cubic.

For degree six filter by $1,z,z^2$ in the triple projection, where $z$ has weight two. Write $p,q,h$ for the degrees of the three layers in descending order. They sum to six. The first piece is pure. It is nonplanar for a nonplanar curve. For $p\ge3$ the ordinary genus bound for it improves by $p-2$ from the plane bound $P_0(p)=p(p-3)/2$. In fact with constant functions the general plane slice spans and successive Hilbert values are at least $\min(p,j+2)$ for $j\ge1$. With nonconstant functions the split bound improves by at least $p-1$. For the other layers use the plane bound, since torsion only lowers the estimate. The finite test is
$$
P_0(p)+P_0(q)+P_0(h)+2q+4h-(p-2)<6.
$$
The remaining profile $(2,2,2)$ forces the full inverse image by purity, as in the double-cover case. The image is a skew pair or a doubled line with trivial nilpotent line bundle.

At degree nine the bound without a quadric is 14 and the unstable bound on it is 13, below the required 15. A semistable ideal twisted by two has the minimal rank-two middle charge. For clarity, the empty projection list forces a section of this charge. If it is proper, the image has the same slope $-1/2$ and the remaining rank-one factor is another hyperplane unit by equality of the two primitive bounds. An extension gives a triangular linear square. A full section gives the dual of the ground pencil ideal on the quadratic support, also presented by a linear square by the pencil relation. This is a classification of the CM modules, with no stack index used.

If the square presents $F=I_{C/Q}(2)$, the embedding into $\mathcal O_Q(2)$ is a row of linear forms on the transposed presentation, modulo the two old rows. Indeed $\mathcal Hom_Q(F,\mathcal O_Q(2))$ is the transposed cokernel twisted by one. The ideal of $C$ is then given by the three minors of a three-by-two linear matrix. The minors have no common factor, by codimension. They give the full inverse image of the degree-three curve of genus zero in the earlier cubic calculation. Its smooth family has dimension twelve and Euler number 46. There is no additional tangent to the inverse image. An extra map from the quadratic generators to the degree-minus-two layer would give constants annihilated by the two linear relations. Such a constant vector would make the maximal minors dependent. The last layer has no sections in the required degree.

For both degrees the complete intersection in the hyperplane has ideal $(H,f)$ with $\deg f=a$. The high equation has coefficients of degrees $r-1,r-a$, both at least four. The inverse-image families have high evaluations in ordinary degrees $r,r-2,r-4$, all sufficient even for the doubled line.

### The projected doubled line in degree six

For a skew pair the two normal bundles have no extra sections in the lower layers. For a doubled line work in ordinary coordinates $x,y,u,v$ with $x,y$ along the line. In a neighborhood of its ribbon parameter put
$$
u=x\eta,\qquad v=y\eta,\qquad \eta^2=\tau .
$$
The locus $\tau=0$ is the seven-dimensional family of such ribbons. Moving the line, the normal isomorphism up to scale, and $\tau$ gives eight independent tangents, the dimension of the ordinary smooth chart. The three quadratic generators $u^2-\tau x^2,uv-\tau xy,v^2-\tau y^2$ and $xv-yu$ describe the transverse calculation. For a map to the layer with twist $-2$ denote the values by $a_1,a_2,a_3,D$ in the algebra of $\eta$. The relations give
$$
x a_2-y a_1=x\eta D,\qquad x a_3-y a_2=y\eta D.
$$
Comparing coefficients forces all the $a_i$ and $\eta D$ to vanish. The value $D=\eta$ gives a genuine map at zero. For instance locally the determinant generator and the transverse square form a regular sequence, and the two displayed relations give compatibility on the two line charts. It cannot lift to first order in $\tau$, as $\eta D=0$ would then imply $\tau=0$. This also describes the full transverse tangent by flat pullback and adjunction. The degree-minus-four layer contributes none.

The ordinary smooth component of dimension eight therefore has exactly one additional tangent along its ribbon divisor. In a minimal critical chart with normal $t$ the potential is $t^2$ times a function vanishing on that divisor. The first-order obstruction just computed means the function has a simple derivative in $\tau$. Indeed extending the transverse vector along the base to first order amounts to killing the linear variation of the Hessian. Thus the model is $t^2\tau$ in suitable coordinates. Its Milnor Euler number is zero. The weight is constant on the ribbon parameter, with zero integral since the normal isomorphisms form $\mathrm{PGL}_2$. Consequently the open skew contribution gives the entire ordinary Euler factor three.

### A missed triple and the smoothing

Linear and quadratic monomials in the ordinary coordinates and the single entry $z$ already separate a length-three scheme unless it is a whole vertical fibre. If the ordinary image has length two and $z$ belongs to that same algebra, the entire scheme has length at most two. If the image has length one, the fibre equation gives exactly the triple. The low equation has one missed condition there. Its locus consists of a base point in $\mathbb P^3$ and a hyperplane through it, with Euler number $4\cdot3=12$.

Use $z$ as cyclic coordinate. At the triple fibre each ordinary coordinate is represented by its constant, linear and quadratic coefficients in $z$. The monic relation deforms with them by the implicit function theorem. Impose $H$ to eliminate one ordinary coordinate. Write
$$
x=x_0+x_1z+x_2z^2,\qquad y=y_0+y_1z+y_2z^2,\qquad
f=f_a(x,y)+z f_{a-2}(x,y).
$$
After eliminating the constant and linear equations the quadratic coefficient is the remaining relation. For $a=3$ its quadratic part pairs $(x_2,y_2)$ with the derivatives of the ordinary cubic and $(x_1,y_1)$ with the derivatives of the ordinary linear entry, up to invertible additions from reducing $z^3$. The singular locus has $f_{a-2}=0$ and an ordinary cubic singular at the projected point. The three ambient unit values pair with the three high evaluations as before. The resulting transverse rank is 14.

For $a=2$ eliminate the constant of $f_2$ and the coefficient $f_0$. The two quadratic coefficients $x_2,y_2$ pair with the ordinary derivatives, and the remaining term on $(x_1,y_1)$ is the conic quadratic form. The three high pairs give transverse rank twelve at an ordinary node. At a double line one square is lost, with coefficient a simple local equation $\sigma$ of the discriminant of nonzero binary quadratics. In these coordinates the residual relation at zero reverse variable has form $Q_{11}+\sigma w^2$. To see the exact splitting, every term involving $x_2,y_2$ beyond the derivative pairing can be absorbed into the two derivative coordinates, and terms containing the unit values can be absorbed into the high evaluations.

The singular dimensions at $a=2,3$ are respectively
$$
m=3+2+2+V-4,\qquad m=3+2+6+V-4.
$$
The extra CM families have dimensions $4a+V-4=m+1$. Use the same degenerations of skew lines and cubic minors as in the octic double-fibre argument. Flat pullback now inserts a length-three fibre. The high coefficient of $H$ vanishes there, the support lifts, and the relative dual gives the prescribed mark at a general singular member. The closure contains the entire singular family. The one-reverse-coordinate proof therefore gives the regular sign at the nodes.

At a double line split off eleven squares to obtain the potential $t(Q_{11}+g(t,\sigma,w,\mathbf y))$ with $g(0,\cdot)=\sigma w^2$. For $t\ne0$ the extra CM component is a hypersurface in the remaining $m+2$ variables. Its reduced equation divides $g$ twice by the critical equations and zero critical value. On $t=0$ this forces a simple factor $w$ and a remaining factor transverse to it with restriction $\sigma$. Hence the local form is $t(Q_{11}+\sigma w^2)$. The circle with weights $-2,1$ on $\sigma,w$ followed by the quadratic-variable circle gives Milnor Euler number zero. This checks the sign at the last intersection, including a triple with ramification.

The 12 extra choices have sign $(-1)^{s+b-2}=-1$ from the whole marked ground chart. The nonplanar signs are $(-1)^{4a-3}=-1$. Thus $B_3$ equals $4h_{1,0}[3]-12-3$ in degree six and $10h_{1,0}[3]-12-46$ in degree nine. The verifier separately integrates the unit sector, the primitive graph and the projected limits.

## Rank-two neutral three-point terms, flag J

The following check of the neutral grade-three terms removes the L2 hypothesis from them. The values stay unchanged. The charge is primitive on the shifted lattice since $q_1=2k$ and division by two does not give the shifted rank-one lattice on X6, while the Euler characteristic is odd on X8.

### The two possible hulls

A section of the CM hull or its surface dual cannot have proper image, by slope. A full section at neutral flux forces the surface unit by depth. Otherwise the plane projection test up to cost three has just the following lists, read in decreasing slope. On X6 it is $(2,-1),(2,-5),(2,-9)$ at cost three with no slack. On X8 it is $(2,-1),(2,-9)$ at cost two with at most one further unit of allowance.

Write $w=2,4$ respectively and $E=\Omega^1_{\mathbb P^2}(1)$. In a list without slack the factors are $E(-jw)$ for $0\le j<k$. They are the stable plane bundles of first Chern number $-1$ and second Chern number one up to twist. For the untwisted assertion use a section after one further positive twist, which exists by plane Riemann–Roch. Its zero scheme is a point by stability and Chern numbers, and the unique locally free extension is given by the Euler sequence. The filtered plane bundle splits since the positive-twist extensions vanish by that sequence.

The remaining ordinary coordinate preserves the filtration. The coordinate of weight $w$ induces nonzero maps to each next graded term after the shift, since otherwise a prefix would be invariant and destabilizing. On X8 the first term is a bundle by saturation. Its map to the second twisted term is an isomorphism even with the proposed slack. Indeed these are stable of the same rank and degree, so the nonzero map has full rank, and a finite enlargement of the first bundle in a torsion-free sheaf is impossible. Thus the allowance spent by the two factors is even. Only the cost-two hull and a point quotient remain.

The first term generates the other blocks by multiplication by the covering coordinate. Commutativity with the ordinary action and the monic equation identify the sheaf, after twisting by one, as the pullback of an ordinary module $J$. Conversely a subobject in this pullback has nondecreasing graded ranks under the covering coordinate. Slope equality would require constant graded ranks and equality in each stable block, excluding a nonzero proper subsupport. This proves the required stability.

The construction by lifting the ordinary action on the plane Euler bundle, as in the rank-two octic calculation in *Higher-Rank D4 Counting*, gives
$$
0\longrightarrow A=T_{\mathbb P^3}(-2)\longrightarrow\mathcal O^3\longrightarrow J\longrightarrow0 .
$$
Indeed adjoin the three linear relations for multiplication by the fourth coordinate to the plane Euler relation. The one quadratic syzygy has four independent linear entries, giving $A$ by the ordinary Euler sequence. Conversely projecting away from the determinant recovers the plane presentation. Thus the parameter is a three-space $U$ in the six-space of alternating forms. Nonzero determinant excludes just $U=\bigwedge^2 W$ for hyperplanes $W$ in the four-space. A net with kernels covering the entire projective space must lie on the quadric of decomposable forms. Of its two plane rulings only the indicated ruling has that property.

### Weights of the alternating nets

The ordinary parameter space is smooth of dimension nine. Indeed $A,\mathcal O$ are rigid, the higher extensions of $A$ to $\mathcal O$ vanish, and all extensions from $\mathcal O$ to $A$ vanish. These statements follow from the Euler sequence. Thus the deformation complex of the presentation gives just the variations of the three-space modulo basis change. In particular $\operatorname{Ext}^2(J,J)=0$. For the pullback compute the additional extensions using the ordinary twists by $-jw$. The last twist $-4$ contributes no tangent by duality.

On X8 a point quotient selects a nonzero row combination of the three alternating forms killing the projected point. These forms belong to a three-dimensional vector space, so for a fixed point of $X$ the incidence selects a projective plane of lines and then $\mathrm{Gr}(2,5)$ through the line. Delete a projective line of bad nets. This is a smooth open incidence of dimension eleven, with Euler number $3(10-2)e=24e$. Indeed at a fixed row its defining evaluation equations vary independently in the ambient alternating form before taking the basis quotient. This verifies the point deformation test even at ramification. Its sign is negative.

On X6 the new twist is $-2$. The complex computing $\operatorname{Ext}^1(J,J(-2))$ has only the following terms after taking cohomology. In column $-1$ use $H^2(A(-2))$ for each of the three rows. In column $+1$ use $H^1(A^\vee(-2))$ for the three target entries. Both groups have dimension one before taking the three copies. The middle column is acyclic. Hence a three-by-three differential, quadratic in the presentation, gives the transverse Hessian. Naturality in the four coordinates and in the rows makes it a scalar multiple of the wedge form restricted to $U$. Indeed the only equivariant pairing of two alternating forms with values in the volume line is their wedge.

The scalar is nonzero. A general net has smooth determinant quadric. For example one can take the forms $e_0\wedge e_1,e_2\wedge e_3,e_0\wedge e_2+e_1\wedge e_3$. On a smooth quadric the presentation gives a line bundle of type $(2,0)$ or $(0,2)$ by its polynomial. On the pullback, its divisor class up to hyperplane twist is twice the inverse image of a ruling line. Lifting the latter divisor against the extra weight-two variation of the quadric is obstructed. Its normal map is the restriction from two degree-one entries to a degree-two entry on the lifted line. This reaches just the three ordinary quadratics, missing the covering coordinate. The divisor obstruction survives in $H^2(\mathcal O_{P_2})$ since the dual restriction of degree-two sections is onto. This is the same normal and divisor boundary test as for the primitive curves. Thus the additional surface direction is lost. The ordinary nine directions persist and there are no line bundle deformations since $H^1(\mathcal O_{P_2})=0$. This forces the differential to have rank three on the general net.

At a net of radical dimension $a$ the minimal critical chart has dimension $9+a$. Use the net parameters and $a$ transverse coordinates. Restricted to the net family the potential and first derivatives vanish. Its transverse quadratic coefficients vary onto the space of symmetric forms on the radical. In fact varying the subspace in the nondegenerate wedge space induces the full symmetric variation there. This computes the Hessian variation intrinsically too. A transverse tangent extends along a first-order net motion precisely when the derivative of the displayed differential on it is zero modulo the image, since the same two-column computation works in families. The kernel of the Hessian variation is therefore exactly the kernel of the symmetric variation on the radical.

Write the potential as a sum of products of two transverse coordinates times analytic coefficients. These coefficients can now be used as independent coordinates. The circle scaling the transverse variables with weight one and these coefficients with weight minus two shows that the Milnor Euler number is zero. The weight is $(-1)^{9+a}$. It depends only on the radical dimension. Integrate by the coordinate torus on the ordinary Grassmannian, since the radical and the deletion are invariant even though the chosen sextic need not be. Of the twenty coordinate planes four are deleted. The other sixteen have radical dimension one or three by pairing complementary edges. The signed integral is 16. [low_rank.py](low_rank.py) checks this enumeration and the eight valid nets through one coordinate direction on X8.
### Incidence limits of three points

The surface-unit part is the incidence of quadrics through a length-three scheme $Z$ in $X$. The Hilbert scheme of three points is smooth of dimension nine. The usual fibre Euler number is $m_2-3$, with an extra one exactly over the exceptional locus.

On X8 the exceptional locus is smooth of dimension six. Scheme-theoretically, rank two of ordinary quadratic evaluation is equivalent to having a length-two projected scheme. In fact the linear image has rank at least two since a fibre has length two. Once its span contains the products, it is the rank-two subalgebra generated by the projected coordinates, also over a local Artin base. Over a projected length-two scheme the inverse image is a Gorenstein scheme of length four. Its length-three subschemes correspond to its points by duality of a colength-one deletion. This works in families by the perfect multiplication pairing with the dualizing line. Hence the locus is the universal family over the ordinary length-two Hilbert scheme with one point lifted to $X$. The universal family is the blowup of the product at the diagonal. Locally this follows by retaining the line of separation of two points as they coincide. Flat base change gives the blowup of $\mathbb P^3\times X$ in the graph of the projection. Its Euler number is $4e+2e$.

The smooth rank-drop scheme of codimension three means that, after the independent evaluations, the remaining equation is a sum of three paired products. Indeed the remaining row entries generate the ideal of that locus, so choose three of them as normal coordinates and absorb their multiples by varying the quadric coefficients. The singular family therefore has dimension $6+7-3=10$. At a general member the extra point is off the vertical fibre. The quadric has a singularity at the projected fibre point and passes through the extra point.

On X6 the jump locus is the full triple fibre, with Euler number four. In the cyclic basis $1,z,z^2$ use three affine coordinates $\mathbf x=\mathbf p+\mathbf x_1 z+\mathbf x_2 z^2$. Eliminate the constant and the coefficient of $z$ in the quadric by two independent sections. The remaining equation has three pairs from $\mathbf x_2$ and the three ordinary derivatives and the term $\mathbf x_1^t R\mathbf x_1$, with $R$ the symmetric matrix of the quadric at the projected point. Terms involving $\mathbf x_2$ beyond the pairing are absorbed into the three derivative coordinates. The singular family consists of the projected point and the nonzero projective matrix $R$, of dimension $3+5=8$.

The following smoothing explains the signs on these incidences. Write the vertical fibre ideal as $(u_1,u_2,u_3)$ with independent ordinary linear entries, let $v$ be a fourth linear coordinate nonvanishing on the fibre and write $B(u)$ for the skew matrix of the cross product with $u$. For the quadric $u^t R u$ the ideal on the surface has three Koszul columns and the additional column $Ru$. Use
$$
\big(B(u)+\epsilon vR,\ Ru\big),\qquad
\text{syzygy }(u,-\epsilon v)^t .
$$
The resolution remains exact over a sufficiently small disc by its exact special fibre. The displayed syzygy has four independent linear entries off zero, giving the alternating net. On X8 carry along the extra point quotient at a general member, away from the fibre. The quotient can move with the support because this extra point is smooth on the general quadric. This gives a family of dimension eleven in the closure calculation. The one-reverse argument of the marked section applies to the ordinary paired equation in six variables, yielding the regular sign over the entire X8 incidence.

On X6 the same degeneration works at every nonzero matrix. Its reverse coordinate has nonzero derivative. Indeed the three degree-one sections of the twisted ideal lift by the presentation. If the smoothing stayed an ideal to first order they would be independent linear forms vanishing on its three points. These force the vertical fibre even infinitesimally. The coefficients of the unique linear syzygy between the four presentation columns would then span only three linear entries. Their fourth exterior product has nonzero first derivative in the smoothing. This contradicts an ideal lift. Here minimal generators and relations can be compared over dual numbers because the displayed graded resolutions lift in the family.

In the cyclic chart split the six paired variables and the nondegenerate part of $R$ inside the factor multiplying the reverse coordinate $t$. The potential is $t(Q+g(t,\xi,\mathbf y))$, where $\xi$ has dimension equal to the corank of $R$. At zero reverse parameter the residual function is $\xi^t R'\xi$ with $R'$ the variable symmetric Schur complement on the null space. The smoothing just given supplies a critical section over $(t,\mathbf y)$ by the inverse function theorem. The parameters $\mathbf y$ restrict to the full singular family and the reverse derivative is nonzero. Translate $\xi$ by this section. Both constant and linear coefficients of $g$ vanish. Its quadratic coefficients still vary freely through all symmetric matrices on the null space. Use them as coordinates as before. The Milnor Euler number is zero, first scaling the null coordinates and the matrix with opposite weights $1,-2$, then scaling $Q$'s variables and $t$. This gives the regular signed weight even at rank-one matrices.

Consequently the net and point-jump corrections inside the common sign are $4+16=20$ on X6 and $(4e+2e)+24e=30e$ on X8. The regular contribution there is $(m_2-3)p_3$. These improvements concern a fourth coefficient in two sectors already meeting the three-term target.

## Rank two on the octic with one charged mark, flag J

This concerns $d=1,i=1$, hence $j=3$. Denote a graph and its conjugate by $L,L'$ and their projected line by $\ell$. A proper section is forbidden by slope. A section on the full support gives the dual line ideal $D_L$ with one point removed. For the no-section calculation the only filtered projection is $(2,-1),(2,-8)$ with no slack. In the notation of the previous section the top bundle is $E=\Omega^1(1)$ on the plane and the bottom is $\mathcal O(-4)^2$.

### The presentation by two columns

The ordinary coordinate preserves the top and acts on the quotient. The covering coordinate maps the top to the untwisted bottom $\mathcal O^2$ with full generic rank. Indeed if the rank were zero the top would be invariant. At rank one the top together with its covering image would have plane rank three, impossible for a surface subsheaf of even projected rank. This uses commutativity and the quadratic equation. The full-rank map $E\to\mathcal O^2$ is restriction of two independent constant rows in the plane Euler sequence, giving cokernel $\mathcal O_{\ell_0}(1)$ on a line of the plane.

The ordinary action on the bottom gives a sheaf $B$ on the ordinary three-space presented by two linear columns in $\mathcal O^2$. Its quotient on $\ell_0$ lifts to $\mathcal O_\ell(1)$. If $\pi$ is the double cover, projection to the bottom induces an injection
$$
F\longrightarrow\pi^*B
$$
by finite duality, since $\pi^!B(-4)=\pi^*B$. Indeed on the plane the map uses the bottom projection and its composition with the covering coordinate. Its cokernel is the quotient just computed with a lift to one of the two graphs. Conversely every such kernel has the required filtration. The order of the top and bottom ranks of an invariant submodule is forced by the injective covering map. A proper subsupport then has smaller slope by the strict rank-one bound in the stable top bundle.

The construction persists over small extensions. The obstruction to lifting the top subbundle is in $H^1(E^\vee(-4))^2=0$ by the Euler sequence, and there is no ambiguity since the Hom group also vanishes. Both graded bundles are rigid. The graph is rigid and the quotient line bundle has no infinitesimal variation. Normalize the two images to a basis of $H^0(\mathcal O_L(1))$. The two independent columns then belong to the five-dimensional kernel of evaluation onto $H^0(\mathcal O_L(2))$. A plane of columns with identically zero determinant must have common constant direction, since the columns are independent. For each direction the entries run through the two linear forms vanishing on $\ell$. The resulting smooth open chart has dimension six and Euler number $\binom52-2=8$ per graph.

### A mark on the conjugate graph

The hull $D_L$ varies in the projective six-space of quadrics through $\ell$. The line lifts under deformations since quadrics restrict onto it. For a point quotient integrate the surface Euler number first. Off $L\cup L'$ the fibre has Euler number six. The union has Euler number zero, since the graphs meet simply at four points. Along $L$ the extra canonical generator occurs where the support is singular on $X$. The two derivatives impose independent conditions except at the four contacts, where one remains. Thus the total marked integral per graph before checking the sign is
$$
6e+(2-4)\cdot5+4\cdot6=6e+14 .
$$

The singular locus of the marked chart is over $L'$, with the two projected normal coefficients zero. Away from the contacts this is the ordinary incidence of the quadric and a point off $L$, with four transverse variables in two pairs. At a contact take coordinates $a,b,t$ with $L=(a,b)$ and $L'=(a,b+2\theta(t))$, where $\theta$ has a simple zero. A quadric through the projected line has equation $aU+b(b+2\theta)V=0$ in suitable coordinates. Indeed one ordinary normal can be eliminated by the double cover equation. The chart with unit value one and remaining generator value $\lambda$ has equations, up to signs,
$$
a\lambda+(b+2\theta)V=0,\qquad b\lambda-U=0 .
$$
Eliminate $U$ by varying the quadric. The other equation again has four transverse variables. The chart killing the unit is regular by variation of $a,b$. The singular locus has dimension $1+4=5$.

To smooth a general member take the point on $L$ and the hull $D_{L'}$, interchanging the labels. Set $h,f$ equal to the normals of $\ell$ and $x,y$ equal to a basis of linear forms there, with $x$ vanishing at the point. A general quadric singular at that point is $h d-f c$, where $c,d$ restrict to multiples of $x$. Choose $a,b$ linear with $x a+y c=x b+y d=0$ on $\ell$. Use the presentation
$$
\begin{pmatrix} h+\epsilon a& f+\epsilon b\\ c&d\end{pmatrix}
$$
with quotient row $(x,\epsilon y)$ on $L$. For $\epsilon\ne0$ this gives the two-column kernel above after changing basis. On the whole disc take the kernel of the map to its image. The image is flat over the disc and has special fibre consisting of the image of $x$ and one extra value at its zero, from the generator $\epsilon y$.

At zero the cokernel of the matrix is an extension of the unit on the inverse image of $\ell$ by the surface unit, the latter generated by the second row coordinate. Removing the first image on $L$ leaves $D_{L'}$. Locally this follows also from the two relations $h e_1=-c e_2,\ f e_1=-d e_2$ by multiplying the first generator by the equation of $L$ in the double fibre, giving the dual-ideal presentation on $L'$. The extra value removes one point from the result. This gives the marked limit at a general point of the singular family. The dimension-six CM family removes the higher reverse powers in the four-variable equation by the same closure argument as before. Consequently the regular positive sign extends across the contacts. With the independent planes the coefficient is $N(6e+22)$.

## Octic degree two with six to ten points, flag I

At $r=7,8,9,10$ we can continue through $i=r$. At rank six, degree five does not separate every length-six scheme. For example three full fibres over collinear projected points require three coefficients of the extra coordinate, while only two independent linear values on the line are available. We stop that row before using a uniform evaluation.

### The ideal chart at a pencil curve

Use the conjugate ideal $I_{W/P_r}$ as in the small-degree ideal argument. The degree-two possibilities are exhaustive. An integral degree-two image with a single sheet is a conic graph. A full inverse image of a line gives the pencil. A disjoint pair of lines has distinct projections, and a nonreduced curve on one graph is a ribbon with conormal quotient $\mathcal O_L(l)$ for $l\ge1$. There is no bound of five on this classification. In particular a split pencil is counted only once.

On the pencil the high ideal is generated by two linear forms. The numerical point test at degree $r-1$ gives $H^1(I_W(r))=0$. This gives the projective-space factor with sign exactly as for the isolated ideals. The pencil Hilbert chart is smooth. Its four parameters exhaust the normal sections since $N_{C/X}=\mathcal O_C(1)^2$ and the two linear values on the projected line span all sections of $\mathcal O_C(1)$.

A finite quotient $I_C\to Q$ with kernel $I_W$ has local generators $a,b$ with one relation $fa-hb=0$ when $I_C=(h,f)$. After generator variations the remaining relation takes values in $Q/(h,f)Q$. The differential is onto for every finite module here. On the smooth part of $C$ both normal variations can be realized on any finite subscheme by volume-preserving jets. At each singular point use volume coordinates $h,x,y$ with $f=y^2-x^j$ independent of $h$. One may correct the volume form by integration in the unused normal coordinate. The variations of $h$ are arbitrary modulo $(h,f)$, independently of $f$. Tangential vector fields supply the Jacobian ideal of $f$ there, and their divergence can be canceled by a vector field vanishing on $h=0$. The remaining values modulo $(y,x^{j-1})$ are supplied simultaneously at all contacts by variation of the projected line. This is the transversality of the contact strata used above. These variations suffice on any annihilator quotient of the plane curve ring. Away from $C$ the ideal is free.

Apply the local sign test for a point modification to the simple ideal $I_C$ with its smooth deformations. The Hilbert germ agrees with the ideal-sheaf germ since the rank-one determinant has no deformations on $X$. The single relation per local copy has the same number of entries as its paired reverse coordinates. For length $n$ the $2n$ generator entries minus $n$ relations give sign $(-1)^n$. The remaining point matrices have the trace potential. We need its weight only after integration over the punctual choices.

### A normal scaling for the trace potential

Scale $h$ at a fixed support point, leaving $x,y$ fixed. This preserves the curve ideal and acts on every finite quotient space. The trace factor $1-\chi(\mathrm{MF})$ is invariant since the potential is only rescaled. The Euler integral therefore reduces to the fixed quotients. Such a quotient inherits a grading from the ideal. Combine the scaling of $h$ with the inverse grading action on its vector space. This fixes the given triple of commuting matrices, and the trace potential transforms with weight one. The circle gives a trivialization along the Milnor circle with identity return map, using an invariant metric. The potential is critical at the given triple. By [A'Campo's theorem, as stated in Theorem 0.2 of *Thom condition and monodromy*](https://link.springer.com/article/10.1007/s13398-022-01353-y), the Lefschetz number there is zero. Consequently its Milnor Euler number is zero. If the trace is identically zero the fibre is empty and the conclusion is the same. This argument requires no pointwise assertion about arbitrary ungraded triples. It applies to any finite length in the stated integral.

The length sign cancels the corresponding sign of the support factor. It remains to compute the ordinary Euler numbers at the fixed ideals. The choice of local charts only serves to compute each punctual fibre. One then integrates the resulting constructible function over configurations of distinct support points.

### Direct enumeration of the punctual ideals

Write $A=\mathbb C[[x,y]]$. For the normal scaling, an ideal inside $(h,f)$ with a finite quotient has the form
$$
fJ_0+hJ_1+h^2J_2+\cdots,\qquad fJ_0\subset J_1\subset J_2\subset\cdots\subset A .
$$
The $J_i$ are ideals of $A$ of finite colength and eventually equal $A$. The total colength in $(h,f)$ is the sum of their colengths. Thus the counting problem is finite at each order. At smooth points or nodes use $f=x$ or $xy$ and the full two-dimensional torus on the plane. At the other contacts use $f=y^2-x^j$ for $j=3,4,5$ and weights $2,j$. The planar torus is used here only for the ordinary Euler integral after the trace calculation.

[punctual.py](punctual.py) lists the staircases of the successive ideals, using containment of the standard diagrams after $J_1$. Each reduced Gröbner generator has one leading monomial, in lexicographic order with $y$ first. Add every smaller standard monomial of the same weight with a variable coefficient. The remainders of the pair relations and the generators under the required inclusions must vanish. This cuts out exactly the fixed diagrams with these initial ideals. The calculation eliminates affine variables and counts the roots of the remaining one-variable equations. A linear equation $a(Y)u+b(Y)=0$ contributes one copy of the complement of $a=0$ and a free affine line over $a=b=0$. An unresolved system raises an error. There is no assumption that an arbitrary homogeneous chart has Euler number one.

For each contact order and each $0\le n\le10$ the enumeration also agrees with the ordinary one-point factor $M(t)$ times the triangular-form count in `punctual`. This is a check of finite ideals carried out at the stated orders. Dividing the local series by $M$ and multiplying over the branch strata gives the pencil part. Outside $C$ the ordinary point factor is unchanged. For the other configurations use the isolated-line calculation. Their contribution at $i\ge5$ is
$$
-(i-2)C+\binom{i-1}3 U'+
2N[t^{i-5}]\frac{1}{(1-t)^2(1-t^2)^2}.
$$
Here $C$ is the graph conic count and $U'$ the number of disjoint graph pairs. The last term is computed from the two double staircases. The resulting factors at losses six through ten are
$$
(3837060928,\ 8060685600,\ 14460451552,\ 23471764064,\ 35529674368).
$$

### Evaluation on the other configurations

For a graph conic or disjoint pair the ordinary ideal generators have degrees through two. Modulo them the remaining ideal is supported on the conjugate graph or conjugate pair with twist $-4$. The two projected lines are skew so simultaneous restrictions there are onto in every positive degree. The high-row checks in `octic_high` use this refinement after evaluating the ordinary generators.

For a ribbon $Y$ on a graph, let $l$ denote the degree of its nilpotent quotient. The loss is $l+4$ before points and $n=i-l-4$ further points are allowed. The two projected normal equations have images given by binary forms of degree $l+1$ in the nilpotent line. Let $G$ be their greatest common divisor of degree $s$, $b=l-s$. They cannot both vanish identically since the single remaining image of degree $l+4$ cannot generate by itself. The latter image $D$ is coprime to $G$. The projected ribbon has nilpotent line $\mathcal O(b)$. Its ideal is generated by the transverse squares and the relation of degree $b+2$ between the two reduced coefficients. Restriction in degree $j\ge b+1$, $j\ge0$, is onto by the coprime pair on the line.

On $Y$ the two projected generators thus supply all multiples of $G$ and the weight-four entry supplies the missing $s$ values since $r-4\ge s-1$. If $n>0$ use also $r-4\ge b+1$ to restrict onto the full inverse image of the projected ribbon. The kernel from this inverse image to $Y$, pushed down to the line, is
$$
\mathcal O(b-4)\oplus\mathcal O(-s-4).
$$
Indeed in the basis $1,\gamma,\eta,\gamma\eta$, with $\gamma$ the projected nilpotent generator and $\eta$ the shifted weight-four coordinate, the kernel is generated by $\gamma\eta$ and $G\eta-D\gamma$. Apply the numerical monomial bound to the projected generators first. On the residual quotient, both summands after the high twist have degree at least $n-1$. These bounds are checked for every allowed $l,s$, including coincident contacts. This proves high evaluation for all the additional terms.

## First pair of nonzero curve degrees, flag Y

[The pair calculation](pairs.py) uses the same map test, allowing one more full signature. It applies to 55 coefficients at the following losses. The limit of the table is rank ten.

| Model | $d$ | Ranks | $i$ | Number |
|---|---:|---:|---:|---:|
| X5 | 0 | 4–10 | $r+2$ | 7 |
| X5 | 1 | 4–10 | $r+1$ | 7 |
| X5 | 2 | 4–10 | $r$ | 7 |
| X5 | 3 | 4–10 | $r-1$ | 7 |
| X6 | 0 | 5–10 | $r+2$ | 6 |
| X6 | 1 | 5–10 | $r$ | 6 |
| X6 | 2 | 5–10 | $r-2$ | 6 |
| X8 | 0 | 7–10 | $r+2$ | 4 |
| X8 | 1 | 6–10 | $r-2$ | 5 |

### Separating the two cases

The map test must reduce to the two full signatures $(0,d,0)$ and $(1,d+1,i)$ in the order (first degree, second degree, minimum loss). Both are untwisted. For X5 rank four degree three, X6 rank six degree two and X8 rank seven degree one apply the [low-rank reduction](#low-rank-reduction-for-the-first-pair). For X6 rank five and X8 rank six in this table use its [extension](#further-reductions-at-ranks-four-to-six). Elsewhere `costs` gives the two signatures directly. In particular
$$
 i=r+P(d)+1-P(d+1),\qquad
 V=m_r-rd+P(d),\qquad M=V-i-r .
$$
Test on the CM hull. The second signature attains equality, so that both curves have maximal genus, the hull has no finite defect and the finite colength in the two-ideal bound is zero.

For clarity, let $P_r$ be the determinant surface. The full map identifies the hull $F$ with the surface unit generically. Intersecting with the unit inside their common total quotient module gives a CM ideal by depth. The double dual of their sum has dual a CM ideal. In the second case this gives
$$
 F\cap\mathcal O_{P_r}=I_{L/P_r},\qquad
 F+\mathcal O_{P_r}=D_U,\qquad
 D_U=\mathcal Hom_{P_r}(I_{U/P_r},\mathcal O_{P_r}),
$$
where $L$ is a graph line and $U$ has degree $d+1$. Indeed $D_U/\mathcal O_{P_r}=\omega_U(-r)$, and the colength just excluded measures the defect of the sum. Equivalently $F$ is the kernel of a map $D_U\to\mathcal O_L$ restricting to the unit quotient. There is no global section since $2P(x)<rx$ on all subcurves of $U$ and the unit maps to one. This makes the two cases disjoint. A subsheaf on a proper subsupport of rank $a$ has slope at most
$$
 -r/2-(r-a)/2+(d+1)/(ka)<-r/2+d/(kr).
$$
For the first inequality allow all the poles of $D_U$ on that subsupport. The code checks the second for every $a$. Full-rank proper subsheaves decrease the reduced polynomial.

### The family with two curve ideals

Take $A=I_L$ and $B=R\mathcal Hom_X(I_U,\mathcal O_X)(-r)$. The family consists of the cones of the maps $B\to A$ up to scalar with nonzero determinant. The space of maps is
$$
 H^0(I_L\otimes I_U(r)).
$$
Both ideals have local free resolutions of length one and their higher tensor products vanish by torsion freeness. To check the description locally let $I_U=(h,f)$. The determinant has the form $s=h v-f u$ with $u,v\in I_L$, taken modulo $(u,v)\mapsto(u+h a,v+f a)$ for $a\in I_L$. The presentation of $D_U$ adjoins an element with products by $h,f$ equal to $u,v$ on the surface. Mapping it to zero gives the required quotient, and its kernel is the cone by this presentation. Conversely lift the image of the adjoined element from $L$ and subtract that multiple of the unit. The remaining ambiguity is exactly the displayed relation. This construction is intrinsic under changes of presentation and glues. In particular it includes coincident curves.

The maximal $U$ spaces in these rows are smooth. They consist of rigid graphs, the rigid quintic conics or their plane cubic residuals, the sextic elliptic residuals, the planes through a line for a quintic quartic, or the full pencil of two linear entries on X6 or X8. Here and below the quintic conics and their residual cubics are on X5. Plane sections of degree at least two recover their linear span also over Artin bases by surjectivity of linear restriction. Factoring the hypersurface on that span recovers the residual curve. The pencil case follows by lifting its two generators. These are the same ground families used in `curve_family`.

The higher cohomologies of $I_L\otimes I_U(r)$ vanish for **any** graph $L$, including those on the same projected line. Indeed $I_U$ is generated by the two linear entries of the plane and a single equation there, or by just the pencil entries. For a graph the last generator has weight $w$. For the other plane cases its degree is at most four. The relations come from the Koszul relations in the ambient space and the expression of the hypersurface equation in the ideal. All have weight at most $kw$. After restriction to $L$ the generators and relations in twist $r$ thus have no first cohomology, since $r\ge kw-1$ except for the rank-six X8 pencil, whose only relation has weight two. Right exactness suffices here. Consequently the generators with ambient coefficients surject onto $H^0(I_U\otimes\mathcal O_L(r))$. Restriction to $U$ itself is onto with no higher cohomology by the ambient complete intersection. The long exact sequence gives the claim. The tensor space has dimension
$$
 m_r-(r+1)-\big((d+1)r-P(d+1)\big)=M.
$$

By CY duality $\operatorname{Ext}^{0,1,2}(A,B)=0$. The triangle and rigidity of $A$ give $\operatorname{Hom}(A,F)=\mathbb C$ and $\operatorname{Ext}^1(A,F)=0$. Another graph has zero Hom by the same vanishing and extension to double duals. The arrow from $A$ therefore lifts uniquely up to scale in deformations, and the cone recovers the deformation of $B$. Dualizing and untwisting recovers the ideal deformation of $U$. In detail the dual complex is flat in degree zero by its special fibre. Its rank-one ideal lifts as an ideal since the determinant is fixed and the inclusion in the determinant, defined off codimension two, extends by depth of the target. Injectivity on the special fibre gives a flat quotient. The resulting family is a smooth open part of the indicated projective bundle.

Write $N$ for the number of graphs and $G$ for the Euler number of the maximal $U$ space. Before deleting zero determinants the answer is $(-1)^{M-1}MNG$, since all base dimensions are even. The kernel of multiplication of the two ideals is $\operatorname{Tor}_2(\mathcal O_L,\mathcal O_U)$. It vanishes unless $L\subset U$, by the two-generator resolution on the smooth line. For $U=L$ it is $\det N^*_{L/X}=\mathcal O_L(2)$. For a pencil containing $L$ it is $\mathcal O_L(-2)$, the top Koszul term. In the latter case the pencil is uniquely specified by $L$ in the X6 and X8 rows. These exhaust containments. The deleted Euler number before the common sign is $N(r+3)$ in the first case and $N(r-1)$ in the second.

### Restriction on the ordinary ideal chart

For the first signature use the conjugate residue as in the [small-curve calculation](#small-curve-ideals-flag-i). The usual signed contribution is
$$
 (-1)^{V-1}(V-i)\sum_{a=0}^i B_a p_{i-a}.
$$
For $d=0$ take $B_a=[a=0]$. For $d=1$ use $N(a+1)$. The other rows use `curve_factor`, with the tangent enumeration extended by one step in each of the four profiles. We check where the dimension of the support fibre can jump. Let $C_0$ denote the CM curve before the point modification, $c=\chi(\mathcal O_{C_0})$ and $n=i-P(d)-c$ the point length. Work in an affine chart containing these points.

* **Neutral.** Here $n=i=r+2$. Every standard monomial using the extra coordinate has weight at most $r$ by the divisor test. Any missing monomial must therefore be a pure power of an ordinary coordinate $t$, since a mixed monomial of degree $n-1$ has more than $n$ divisors. The basis is $1,t,\ldots,t^{n-1}$. Every ordinary coordinate must have degree at most one in this basis and the extra coordinate degree at most $w$. Otherwise multiplication by an appropriate power of $t$ supplies the last basis vector. This forces the length-$n$ scheme onto a graph. Since $n>kw$, the graph is on $X$. The jump is exactly one. The graph is unique, including on X8 where conjugate graphs only meet in length four.

* **Quintic graph.** Here $n=r+1$. If evaluation fails, a nonzero functional on the quotient kills all three linear generators times polynomials through degree $n-2$. Any generator whose cyclic submodule has length less than $n$ has its entire submodule killed. Thus some generator generates the quotient, which is a cyclic algebra of length $n$. As above failure forces it onto an ordinary line $T$ and the functional takes the top coefficient in the monomial basis. The other generators must map to constants in this trivialization. By the Koszul relations their restrictions to $T$ are a fixed vector times one linear form. If the form vanishes identically, $T$ is the given line. The hypersurface relation then gives a constant relation on its three normal quartics, impossible by rigidity. Indeed multiplying it by a linear form would deform the line. Otherwise the hypersurface relation on the quotient annihilates a quartic on $T$ at length $n\ge5$. That quartic vanishes identically, so $T$ is another line on $X$ meeting the first one. This is excluded on the generic quintic.

* **Sextic graph.** Use the linear entries first, then the elliptic residual in twist $r-2$. The test is $n=r<2(r-2)$.

* **Quintic degrees two and three.** At the minimum $c$ the plane curve has two linear entries. Modulo those entries its ideal is the residual curve in twist $-d$. After the high twist the residual elliptic cubic separates $n<3(r-2)$ values and the residual conic separates $n\le 2(r-3)+1$ values. At larger $c$ use generator bounds $b=c$ for degree two and $b=c+2$ for degree three, with $r\ge b+n-1$ for $n>0$. The first bound is the one already proved. The improvement in degree three is explained below.

* **Sextic degree two.** At $c=1$ apply the conic bound. For $c\ge2$ the earlier bound $b=c+2$ suffices except possibly for $n=3$ and $r=b+3$. In that case a missed functional forces a cyclic quotient on the triple fibre. Indeed the only possible last monomial is $z^2$ with $z$ the coordinate of weight two. All ordinary coordinates must be constant, by using their products with $z$ as well. Every generator of weight strictly below $b$ maps to zero. The Koszul relations force each of them to vanish on the entire triple fibre. If $c=2$ the curve consists of two disjoint lines with skew projections. Multiply a linear equation of one line nonzero at the projected point by the quadratic equation of the other. This contradicts vanishing. For $c\ge3$ the curve is a double line and the square of its graph equation has weight $4<b$. Its restriction cannot vanish on a triple fibre, even a ramified one.

* **Sextic elliptic residual and octic graph.** This leaves the maximal curve for $d=k-1$ on the two covers. Denote it by $E$. Its two linear equations cut the pencil $U_0=E\cup L$. Modulo the linear entries the remaining generator gives $\mathcal O_L(-4)$. The linear entries supply their whole image by the monomial bound. The only jump is the pure quotient of this last summand at a divisor of length $n=r-2$ on $L$. The deficiency is one, including at contacts between $E$ and $L$.

For the improved degree-three bound project to the line and use the traceless summand $J$ of rank two and degree $c-3$ as before. On each fibre the image of the linear coordinates has rank at least one in $J$. If generically of rank two, choose two linear combinations independent generically and never both zero on any fibre. One additional quadric supplies the second direction at the finitely many deficient fibres. The kernel from $\mathcal O(-1)^2\oplus\mathcal O(-2)$ has degree $-1-c$. This gives restriction in degree $j\ge c$. If the linear image has rank one throughout, write it as $\mathcal O(a)$ with $a\ge-1$. The products give an isomorphism from its square to the quotient of $J$, by length three on the fibre. Thus $c=3+3a$, with $a\ge0$ in the case now at issue. Use two generating linear combinations for the first line bundle and two quadrics for the second. The respective kernels have degrees $-2-a$ and $-4-2a$, giving restriction for $j\ge3+2a$. In both cases this suffices at $j=c+1$. Together with the previously established cohomology vanishing this gives regularity in degree $c+2$.

### The jump and its sign

Only the neutral and the two residual cases have a jump. The jump locus of the point data is $\operatorname{Sym}^n L$ for each $L$. Its Euler number is $n+1$. The ambient Hilbert chart is smooth there of dimension $3n$. For the neutral case use curvilinearity. For the residual cases use the extension of the smooth rigid curve across the finite defect, proved in the local weight calculation. We spell out the coordinates because the points need not avoid the contacts.

Write the pencil as $h=f=0$, the equation of $E$ there as $g=0$ of weight four, and the equation of $L$ as $q=0$. Write the ambient equation as $hA+fB+gq=0$. In the finite quotient use $g$ as generator, sending $h,f$ to $x,y$ in the finite algebra. The equations are
$$
 h=gx,\qquad f=gy,\qquad q+xA+yB=0 .
$$
They are equivalent to the relations on the three generators. With a monic polynomial for the moving divisor on the affine line, these equations solve uniquely near $x=y=0$ for the three transverse coordinates by the implicit function theorem. They leave two free length-$n$ entries $x,y$ and the $n$ divisor coordinates. This works also at $g=0$. In the neutral case use the two normal displacements of the divisor on the rigid graph.

On the support incidence eliminate $n-1$ independent evaluations. The last functional is the coefficient of $t^{n-1}$ modulo the divisor polynomial in the line coordinate $t$. It gives a perfect multiplication pairing on the quotient, also for repeated roots. The remaining equation vanishes when both normal entries are zero. Its two linear coefficients in those entries range independently over the full duals. For the residual cases vary the coefficients of $h,f$ in degree $r-1$. In the neutral case vary through the full conormal on $L$, namely $\mathcal O_L(r+1)^2$. The ambient normal sequence gives this surjectivity since the single hypersurface relation has twist $r-kw\ge-1$. Thus the equation is a sum of $2n$ independent pairs, by absorbing higher terms in the coefficient variables. The singular family for fixed $L$ is a projective bundle over the divisor space of total dimension $m'=V-2n$. A singular support in the neutral case is precisely a section in $I_L^2(r)$.

For the sheaf chart use the cyclic model of the arrow $\mathcal O_X(-r)\to I_W$ with cone the surface ideal. The two diagonal deformation spaces are smooth here. The support incidence is obtained on setting the reverse arrows to zero. Its obstruction equations are the restriction to $W$, since the ideal of the CM curve has no higher cohomology in degree $r$. In particular the cokernel is one-dimensional at the jump. Equivalently the reverse space there is dual to $H^1(I_W(r))$. As in the [single missed evaluation](#a-single-missed-evaluation-on-a-graph-flag-j), the potential after eliminating independent equations has form
$$
 t_0 Q+g_0(t_0,\boldsymbol u),\qquad
 g_0(0,\boldsymbol u)=0,\qquad \dim\boldsymbol u=m',
$$
where $Q$ is the nondegenerate sum of $2n$ pairs just described. This uses the Morse lemma with parameters on the factor multiplying the reverse variable $t_0$. We now check that an extra family of dimension $m'+1$ approaches the singular locus. We may work at its general member for each fixed graph, since the singular family is irreducible and the closure of the extra family is closed.

In the neutral case let the singular support be $P_r$ and take a quotient $\rho:D_L\to\mathcal O_L$ with unit value one. Such a quotient exists by lifting the equation in $H^0(I_L^2(r))$ to the tensor square. The kernel of multiplication has no first cohomology. Let $p$ cut the specified divisor $Z$ on $L$ in degree $r+2$. Map $D_L$ to $\mathcal O_L$ by the sum of $\epsilon\rho$ and multiplication by $p$ through $D_L/\mathcal O_{P_r}=\mathcal O_L(-r-2)$. Its image $(\epsilon,p)$ is flat over the disc. The limiting kernel inside $D_L$ is $I_{Z/P_r}$. In fact it is inside the unit at zero and there the condition is vanishing modulo $p$. Away from zero the kernel belongs to the pair family, of dimension $M-1=m'+1$.

In either residual case take a general divisor $Z$ away from the contacts. Its polynomial $p$ has degree $r-2$. The singular support contains the whole pencil since it contains $E$ and the restriction to the residual graph has more zeros than its remaining degree. Write the support as $hA_0+fB_0$. At $Z$ the normal coefficients vanish, and on $L$ we have
$$
 A_0|_L=a_1p,\qquad B_0|_L=a_2p
$$
with general linear forms $a_1,a_2$. Lift these and $p$ to ambient forms. Set
$$
 h_\epsilon=h+\epsilon a_2,\qquad f_\epsilon=f-\epsilon a_1,\qquad
 s_\epsilon=h_\epsilon(A_0-pa_1)+f_\epsilon(B_0-pa_2)
          +p(h_\epsilon f-f_\epsilon h)/\epsilon .
$$
The equation is regular at zero, with the given limit. It contains $L$ and the moving pencil $U_\epsilon=(h_\epsilon,f_\epsilon)$. For $\epsilon\ne0$ the pencil is disjoint from $L$ and the expression is in the product of their ideals. On the dual $D_L$ of the graph ideal on this surface, take the unit quotient to $\mathcal O_{U_\epsilon}$ multiplied by $\epsilon$. This is the dual orientation of the pair family. Indeed dualizing the kernel for $D_U\to\mathcal O_L$ gives the extension of $I_{U/P_r}$ by the graph dual term, with the unit quotient along $U$ when the curves are disjoint.

This scaled map extends over zero. At the generic point of $E$ it is just multiplication by $\epsilon$. At the generic point of $L$ use the two generators $h,f$. For $s_\epsilon=hA_\epsilon+fB_\epsilon$ the extra generator has products by $h,f$ equal to $B_\epsilon,-A_\epsilon$. On $U_\epsilon$ we have $h=-\epsilon a_2$ and $f=\epsilon a_1$. Thus its scaled image limits to $-p$ in this trivialization. Regularity at the generic points suffices since a possible leading pole would give a section on the reduced CM curve $U_0$ supported in dimension zero. At zero the resulting map sends the graph dual term $\mathcal O_L(-r-2)$ into $I_{E/U_0}=\mathcal O_L(-4)$. It vanishes at $Z$, already the entire zero divisor by degree. Taking the flat image as in the neutral case, the limiting kernel is inside the surface unit and its restriction on $U_0$ must lie in this image. The kernel is therefore $I_{E\cup Z\,/P_r}$. The moving pair family has dimension $M+3=m'+1$.

Each of these extra families generically has no ordinary ideal presentation. Its germ off $t_0=0$ must have the $4n$ variables of $Q$ zero by the critical equations. Its dimension forces $g_0$ to be constant, hence zero. The circle scaling the two sides of each pair oppositely gives Milnor Euler number zero. Consequently the local sign agrees with the regular sign $(-1)^{V-1}$ even at the singular incidence. The excess is $(-1)^{V-1}N(n+1)$, since the support projective space gains one dimension. This cancels exactly the deletion above, with $n=r+2$ or $r-2$ respectively.

Combining the two disjoint cases gives the particularly short check
$$
 \boxed{\displaystyle
 \overline\Omega=(-1)^{V-1}(V-i)\sum_{a=0}^i B_a p_{i-a}
                   +(-1)^{M-1}MNG .}
$$
[The verifier](verify.py) uses $M=\chi-r$, the exported primitive coefficients and finite products for the ordinary curve factors to test all 55 rows. Agreement tests the arithmetic separately from the geometric arguments.

## Two marks on a graph pencil, flag J

Write $d=k+1$, $i=2$, $s=m_1$, $z=s-2$, $V=V_d$. The ranges here are X5 from rank three, X6 from rank five and X8 from rank six, all through ten. In each case the opposite row evaluates. The first loss and the one-mark smoothing were treated [above](#a-single-missed-evaluation-on-a-graph-flag-j). The case of two marks requires a separate analysis of collisions, including quotients which are direct sums.

The claim used by [line_marks.py](line_marks.py) is that in these ranges the additive excess in $B_2$ over the primitive hyperplane formula is
$$
 -N\begin{cases}
 5e+18& X5,\\
 4e+14& X6,\\
 3e+16& X8 .
 \end{cases}
$$
Retain the correction to $B_1$ as well. This gives the same coefficients as in the initial boundary model. The new arguments below are intended for separate mathematical review. The numerical checks use neither a change of stability nor curves counted by an external table.

### CM curves and their deformations

At CM loss two the genus minus one is $k-2$. If functions are nonconstant, the only possible split has degrees one and $k$. The degree-$k$ piece can lose at most one. It must be a pencil since the off-hyperplane gap is four and a neutral primitive CM module at cost one is the unit. This yields a pencil subcurve since both the image and quotient of multiplication by a shifted function are cyclic, and a CM quotient of the appropriate degree is enough. If functions are constant and the curve is outside every hyperplane, the general linear cut spans. Its quadratic values have dimension at least five, four or three respectively. On X5 ordinary multiplication increases the dimension until saturation. On X6 three linear values span and the weight-two coordinate is also available. If neither the ordinary products nor the extra coordinate increased the dimension the affine coordinate algebra would already have dimension three. Thus together with the $s$ linear sections the quadratic values exceed $2d-(k-2)$. A nonzero section of $\omega_C(-2)$ requires a subcurve of degree $x$ with $P(x)\ge x$. Only $x=k$ works and this again gives the pencil.

For a pencil $B=(h,f)$, the quotient $I_B/I_C$ is pure on a rigid graph $R$ and is $\mathcal O_R(1)$ at loss two. In fact the two entries from the pencil are a coprime pair of quadratics on $R$. Their relation with $h,f$ forces both linear restrictions to vanish. All these families are smooth. The coprime pair multiplied by linear forms spans the four cubics, so quadrics restrict onto $C$. The generator of $H^0(\omega_C(-2))$ lifts. Its linear multiples give all of $H^0(\omega_C(-1))$ by the exact sequence with the residual graph. Its two linear annihilators therefore lift, recovering the pencil and the quotient also over small extensions. The same reasoning verifies restriction in higher degrees. The base has dimension $2(z-2)+5$. Its Euler number is zero, by scaling just one of the two coprime entries. This argument requires the weight to be constant on the whole generated locus.

On a hyperplane $S$ put $J=K_d(-1)$ of degree one. At cost two $J$ has no section, since it would give a degree-one curve below the graph genus. On X5 its Euler characteristic is one, so $J^\vee(1)$ has a section. The curve has degree four and genus one. It is nonplanar and is the intersection of two quadrics in its span. For detail, quadrics restrict to at most eight values by the subcurve bound for $\omega(-2)$. Two independent quadrics with a common plane factor would give a residual line and a plane cubic. Indeed multiplication by the plane has image a quotient of the line unit twisted by minus one. Its characteristic is nonnegative, and the residual plane cubic has characteristic at least zero with equality only for a CM cubic. Thus equality forces the smooth residual cubic and the line, which must meet by the total characteristic. The generic quintic contains no such pair. A plane, cubic in it, marked point and transverse line have dimension $6+9+1+3=19$ and impose $15+6-1=20$ conditions. A coplanar line would require a reducible residual conic. Consequently $J(1)$ is the quartic ideal twisted by two, with vanishing first cohomology.

On X6 and X8 the Euler characteristic of $J$ is zero. The dual twist $J^\vee(1)$ has no section either. The degree-two option on X6 would require two graph lines with skew projections in a common hyperplane. Thus all cohomology of $J$ vanishes. Restrict to an integral pencil cut. The low-degree bound applied to the dual restriction gives $h^1(J(1))\le1$, and multiplication by each integral cut surjects from this group onto $H^1(J(2))$. If the latter were nonzero a hyperplane of linear forms would annihilate the first group. That subsystem contains an integral cut, since only the finitely many projected graph lines give reducible cuts. Now a nonzero first group would give two sections of $J(1)$ with a linear syzygy, since $h^0(J(2))=k+2<6$. Its entries must be independent, hence meet only in dimension zero on $S$. The ratio gives a section of $J$ by depth, a contradiction. This proves the vanishing at CM cost two. The only new CM case at cost one is the sextic conic. Its twisted ideal is generated by quadrics and the one mark evaluates. The primitive contribution away from the graph defects therefore has exactly the ordinary weight.

### Counting the defects

On the ground primitive module $D_R(1)$ the low sections are the unit times linear forms. Denote by $Y$ the Euler number of the fixed locus of hyperplanes through $R$, by $J_0$ the Euler number of singular choices along $R$ including the point, and by $M_0$ the integrated one-point count. In model order
$$
 Y=(2,-2,0),\quad J_0=(2,4,4),\quad M_0=(z-1)e+Y+J_0.
$$
Indeed the fixed locus on the covers is the preimage of the projected line. The second component meets $R$ in four simple contacts. At each contact one hyperplane is singular, while on X5 there is one tangent hyperplane per point of the graph. The simple contacts also follow by choosing the coefficient of the first power of the shifted covering coordinate to have simple roots on $R$, with the next coefficient nonzero there. The excluded loci have positive codimension even with the graph marked, by the graph incidence dimension.

In the length-two low quotient classify by the length of the image of the unit.

* **Zero.** We have a divisor in $\operatorname{Sym}^2 R$ with two missed evaluations. Its contribution is $6z$.
* **One.** There is a unique canonical simple quotient at $p\in R$. Remove it first. The next mark with unit value nonzero has integrated count $M_0-2z$ before this removal. In integrating over $p$ subtract the old choices at $p$ itself, of Euler number $J_0$. In the modified module at $p$ the unit is always a minimal generator, giving Euler number one there after normalization. This follows from the two graph relations, replacing the canonical generator by its multiples by the point ideal. The result is $2(M_0-2z)-J_0+2z$.
* **Two.** Only a vertical cyclic quotient can miss a value. On X5 there is none. On X6 off the projected line use a residual point in the triple fibre and the unique hyperplane, giving $e-Y$. Over the projected line away from the four contacts only the pair on the residual double curve is available, giving $(2-4)z$. At a contact the pair consisting of the contact and the other lift gives one choice in Euler number, with the singular hyperplane. The vertical double point at the contact is impossible. In normal coordinates $x,y$ with $y$ vertical and $H=xA+yB$ a singular hyperplane, the unit chart requires $B$ to be a multiple of $x$ on the quotient. Its derivative in the vertical direction is nonzero by simple ramification. The same exclusion applies on X8. Thus X6 adds $(2-4)z+4=0$ over the projected line. On X8 only the double fibres off that line remain, giving $4-2$.

For the nonplanar locus of loss one the disjoint pencil and line contribute $e-Y+2$ at one mark. Indeed for a point outside the fixed locus the pencil is a linear splitting with one incidence imposed on each entry, an affine space. The graph adds two. A pencil containing the line has an isomorphism of its two entries with the two linear generators on the graph up to scale. The isomorphisms have Euler number zero. Even with a prescribed ratio at one point their fibre has Euler number zero. The possible extra generator at a point of the graph imposes at most this ratio, since the two linear entries must combine to a singular hyperplane there. This gives the same vanishing for the marked count on that locus.

The ground base dimension $2z-1$ is odd. The moving nonplanar base has dimension $2z$ with one lost high section. Thus both contributions enter with minus signs in $B_2$. Together they give the displayed excess, provided the local weights used here continue over their intersections. We verify this next.

### The point equations and the single reverse direction

Use the square presentation and the cyclic deformation potential of the one-mark proof. Let $u,\lambda,\mu$ denote the images in the finite module of the ambient unit, primitive unit, and canonical graph generator. The two graph equations and the last relation have the form
$$
 x\mu+B\lambda+u V_1=0,\qquad
 y\mu-A\lambda+u V_2=0,\qquad
 \lambda f+u U=0 .
$$
Here $H=xA+yB$ is the hyperplane through the graph with normal coordinates $x,y$, $f$ is the low linear form modulo $H$, and $U$ is the high coefficient of $H$. Entries are written in local trivializations, up to the corresponding choice of signs. The high multiples of $H$ vary $U$ in degree $r-1$. The other high entries vary by the high multiples of $f I_R$. These supply both normal values whenever needed since $I_R$ is generated through degree $w$ and $r-1\ge w$. Normal displacements and the ordinary primitive incidence test supply the first two equations on the quotient modulo $u$. In particular all required point motions for a cyclic length-two image are available, as are the translations at a split point.

Here are details on the potentially deficient equations.

* If the unit images provide the entire last row, the regular argument applies. A vertical scheme generated by $\lambda$ also needs the difference of the two ordinary evaluations. Away from $R$, the two independent hyperplanes can use the independent projected differences normal to the vertical locus. At a sextic contact with another lift, the latter is unramified and can move independently on $H$. There is no vertical double quotient through the contact in this chart, as checked above.
* At distinct points, a canonical mark with $u=\lambda=0$ reduces to the last equation after solving both normal equations. It is singular only at $f=U=0$. With a second regular mark these last two values are still independent. For the high entry this follows from separation. For the low entry, if the other point requires $f$ to vanish there, linear forms separate the projections unless they coincide. With coincident projection one can move the graph point if $f|_R$ has a simple zero. Otherwise the other lift is a smooth point of the residual pencil away from $R$, and can move on $H$ transversely to $f$. At two canonical marks, restriction of both forms to the graph gives the full two values.
* For a cyclic double point with only the canonical generator nonzero in the top, put $\mu=1$. In a fixed affine coordinate along the length-two scheme use the algebra $\mathbb C[\xi]/(\xi^2-a)$ after centering. The two normal equations eliminate the corresponding entries. If $u,\lambda$ both vanish identically the scheme lies on the graph, and $U,f$ give independent pairs of coefficients there. If one of $u,\lambda$ has nonzero first-order value, normalize it to $b+\xi$ and write the other as $c+d'\xi$. Call the two corresponding coefficients in the last relation $L_0+L_1\xi$ and $K_0+K_1\xi$. Eliminating $L_0$ by the linear coefficient leaves
$$
 (c-bd')(K_0-bK_1)+(a-b^2)(L_1+d'K_1)=0 .
$$
The two pairings are independent at their common zero. If the normalized first value is $u$, the high first jet is available. If only $\lambda$ has first-order value, the low jet is needed. At a simple zero on $R$ use the free tangent coordinate along the line. For $f$ containing $R$, ordinary linear forms supply the jet unless the direction is vertical. In that case the normal wedge of $H,f$ on the graph has a simple zero at the contact. Moving the center along $R$ gives the missing derivative. If the chosen tangent coordinate is transverse to $R$, this argument can equivalently be made before normalizing $\xi$. The two normal equations solve for the two normal displacements as multiples of the first-order values. Fix the scale of the nonzero tangent by the free change of the cyclic basis. This does not remove the derivative of a vanishing equation. The companion parameter $a-b^2$ is independent of these displacements. These checks also follow by linearizing the three displayed relations before fixing the cyclic coordinate.
* On the nonplanar loss-one component the same local presentation works. At a pencil containing $R$, choose one of its two generators having nonzero quotient value near $p$ and subtract a multiple of it from the other. The new equation through the line is $H$, and the first generator takes the role of $f$. Its restriction to the line at $p$ varies by the common scalar of the two restrictions in the pencil chart. The coefficient $U$ varies freely, since a quadric lifts the linear syzygy of the two generators and has a unit coefficient on $H$ at $p$. When $\lambda$ is nonzero at a singular hyperplane the two normal coefficients vary by the ratio of the generators and the graph point, or by the two direction parameters on X5. Thus the only missed row again has the single paired form.

The ordinary CM support dimensions at losses zero, one and two, including the high supports, all equal
$$
 n_0=(z-1)+(s-2)+(V-1)=2z+V-2=2(z-2)+5+(V-3).
$$
In a single missed row the reverse potential reduces to $tQ$ for the four-variable pairing $Q$. Here is the smoothing needed for the dimension argument. A second regular mark can be carried along the single-mark smoothing previously given. It suffices to work with a general second point in the smooth support. The one-missed-row locus near a cyclic collision is in this closure, since the displayed paired equation has smooth singular locus with free center and separation (on it $a=b^2$). Distinct points with one regular mark are dense there. The regular mark can be moved off the graph by turning on its ambient unit value, using the independent evaluations. On the nonplanar component, replace the generating linear pair on $R$ by its product with the linear form cutting the marked point, and perturb to a coprime quadratic pair. The pencil remains fixed. The limit ideal has one embedded value at that point, and the condition for the high section to lift is precisely $U(p)=0$ in the indicated local generator. Thus the extra CM component approaches this singular family as well.

For two canonical missed values at distinct points let $p$ now denote the quadratic cutting their divisor on $R$. At the intersection both $H$ and $f$ contain $R$. Map $(H,f)$ to $\mathcal O_R(1)$ by the pair $(\epsilon A',p)$, with $A'$ a coprime quadratic. The image is flat over the disc. At zero the kernel inside $(H,f)$ limits to the ground ideal $(H)+f I_R$ with the two values on the generator $H$ removed. This follows by reducing the equations first modulo $p$ and then modulo $\epsilon$. The two high conditions are exactly $U|_Z=0$. The same flat-image description applies to the one-point perturbation above. All high sections through the limit lift, by restriction to the original curve and the indicated additional values. As in the one-point argument take the relative dual on the family of high supports. At the general simple points the quotient killing the unit is unique. This places the simultaneous singular locus in the closure of the extra CM family.

At distinct canonical misses we may also see the dimension argument directly. There is one reverse variable $t_j$ at each point. Restriction to $t_2=0$ gives the one-point potential at point one, independent of point two. This follows from the cyclic paths, since a term visiting point two must use its reverse arrow. Independent equations are eliminated with their paired arrows, which also restrict to zero on that side. The same holds with the points exchanged. The two sets of four coordinates for the paired forms are independent by the evaluations above. Thus the potential has form
$$
 t_1 Q_1+t_2 Q_2+t_1t_2 R .
$$
On the open set $t_1t_2\ne0$ the eight derivatives in the paired variables, divided by their corresponding $t_j$, eliminate all eight by the implicit function theorem. The remaining parameter space has dimension $n_0$. The simultaneous smoothing has this dimension and generically retains neither point. Consequently the reduced critical value is identically zero. In particular a generic direction of the two reverse parameters occurs over the simultaneous singular family.

Translating the eliminated variables to the resulting critical section on the open set extends holomorphically, since the divided equations are regular. After translation there is no pure parameter term or linear term in those variables, and the coordinate changes for each block preserve the corresponding one-point form on the opposite axis. The remaining mixed correction, divisible by $t_1t_2$, is at least quadratic in the paired variables. It is removed successively by their linear gradients, using a change divisible by the opposite parameter. This gives the split paired form formally. As below, isomorphic completions of critical schemes suffice for the weight.

### A cyclic double point with two missed values

Only the pure canonical quotient on a graph divisor needs this calculation. At the double singularity $f,U$ vanish on the whole divisor. In the cyclic basis just used, all four entries $(u,U,\lambda,f)$ can be treated as independent elements of the length-two algebra after the normal equations. In particular the low sections give the two independent values on the line. Write the entries as $X+\xi Y$ with $X,Y$ four-vectors, and $q(X)=X_1X_2+X_3X_4$, with polar form $b_q$. After deleting quadratic pairs the potential to first order in the two reverse variables $t,v$ is
$$
 W_0=t(q(X)+a q(Y))+v b_q(X,Y).
$$
The trace formula here is just extraction of the two coefficients in the cyclic algebra. It also describes the analytic quotient equations at nearby $a$. To justify the higher-order reduction, suppose the first additional part $R_j$ has degree $j\ge2$ in $t,v$. Work recursively in this ideal.

There are two restrictions on $R_j$.

1. It vanishes at $X=Y=0$. For $a\ne0$ use the two-point smoothing in a generic reverse direction.
2. It vanishes at $a=c^2,\ v=ct,\ X=-cY,\ q(Y)=0$. For $c\ne0$ and general nonzero $Y$ on that quadric this is a single missed point and a second regular one.

For precision, substitute $(t,v)=\epsilon(t',v')$ with one component of $(t',v')$ normalized to one, and divide the potential by $\epsilon$. In the first test the leading quadratic form in $X,Y$ is nondegenerate. In the second, at the indicated general point, use the idempotents of the two-point algebra. The leading form is the nondegenerate pairing on the singular point and the product of the second reverse ratio with the regular point equation. In each case eliminate the transverse variables by their derivatives. The smoothing of the dimension just proved forces the restricted critical value to vanish. Its coefficient in degree $j-1$ is $R_j$ evaluated on the leading critical set, since the eliminated variables have zero leading derivatives there. These identities hold densely, and hence on the indicated loci including their limits. This reasoning works at every finite step, with the coordinate changes made below.

Here is a direct check that the restrictions suffice. Terms with no $X,Y$ have disappeared. Use the gradients in $X,Y$ to replace $vY$ by $-tX$ and $vX$ by $-atY$. The result is $t^j$ times a series in the forward variables. Modulo the same gradients, with the factor $t$ retained, use the relations
$$
 X_iY_l=X_lY_i,\qquad X_i X_l=aY_iY_l .
$$
Both follow by multiplying and subtracting the two replacement rules. The derivatives in $a$ and $v$ allow $q(Y)=0$ and $b_q(X,Y)=0$ with this factor. Every remaining monomial is therefore pure in $Y$ or has one $X$, with its position interchangeable among the factors. Substitution $X=-cY,\ a=c^2$ separates the even and odd parts in $c$. A pure coefficient vanishing on the quadric is a multiple of $q(Y)$. For the odd part the same conclusion holds after replacing the single $X$ by $Y$. Lifting a factor of $q(Y)$ back uses either $q(Y)$ itself or $b_q(X,Y)$, by interchangeability. This proves membership in the gradient ideal, with forward changes of order $j-1$ and reverse changes of order $j$. The higher errors have order at least $j+1$. No division by the discriminant is involved.

The recursive changes give a formal isomorphism with the critical germ of $W_0$. For the Behrend function we use the same [étale comparison of completed local rings](https://stacks.math.columbia.edu/tag/0CAT) as in the ideal calculation. The comparison is between algebraic critical schemes, using the completed local model of the sheaf moduli. The circle acting with opposite weights on the two sides of each bilinear pair in $X,Y$ has zero potential on its fixed part. The Milnor Euler number is zero.

### The split length-two module

At the split module a nonregular last equation requires $u,\lambda$ to span one line. Normalize the nonzero one to the first basis vector, and $\mu$ to the second. Let $w'$ denote the second entry of the other unit vector. Use three centered two-by-two multiplication matrices. Write $v$ for the three lower entries, $y$ for the diagonal differences and $z'$ for the upper entries, so the trace potential is the determinant $v\cdot(y\times z')$ up to scale. The common point translations and the variations of the high entries, or the two normal coefficients of a singular $H$ if $u=0$, supply the first two relations. At a singular $H$ the normal rank argument is the one above, using the hyperplane parameters on X5 and the ratio and simple contact on X6 or X8. The first component of the last relation is independent as well. All these eliminations use variables other than $v,y,z'$.

Let $t$ be the remaining reverse direction. Up to order one in $t$ the potential is
$$
 W_0=v\cdot(y\times z')+t\big(v\cdot C+w'D\big).
$$
Indeed at $v=0$ the matrices preserve the first line, so only the other unit's second entry times its coefficient $D$ remains in the second relation value. Modulo $v$ this coefficient can be used as a coordinate at a miss. The quotient equations here are computed modulo the commutators, which are precisely the gradients of the trace and so can be absorbed by first-order changes of the matrix variables. At the split point $C$ is the gradient of the coefficient of the normalized generator, including the appropriate multiple from the other generator. If the ambient value is nonzero, all three entries of $C$ vary freely by high first jets. If only the primitive value is nonzero, $C$ is the differential of $f$ at a singular hyperplane. It cannot vanish since that singular hyperplane is the unique linear form, up to scale, with zero first jet at the point. Thus either $C$ is an independent triple or one may normalize it to a nonzero constant by a variable determinant-one basis change preserving the trace. If $D$ is a unit or the row evaluates regularly the regular calculation applies.

For completeness, at order $j\ge2$ reduce the additional coefficient of $t^j$ modulo $v,w',D$. These terms are removed by changing $C,D,w'$ in order $j-1$. In the constant case absorb a perturbation of $C$ by the same determinant-one basis change. The remaining coefficient vanishes on
$$
 y\times z'=0,\qquad y\cdot C=z'\cdot C=0 .
$$
To see this, take a general point there with $y\ne0$. The two matrices of eigenvalues at the two supports are distinct in at least one coordinate. Eliminate two transverse pairs from the determinant using the two independent components of $y\times z'$. The remaining equation to first order in $t$ pairs $w',D$ and the remaining component of $v$ with $y\cdot C$ up to units. More explicitly, for the displayed $W_0$ choose a basis with first vector $y$. The other two components of $y\times z'+tC$ solve for the two transverse entries of $z'$ and the remaining component is exactly $t$ times the longitudinal coefficient of $C$. The single-mark smoothing forces the next coefficient of the restricted critical value to vanish, as for the preceding chart.

The displayed ideal is reduced. Modulo the minors, substitute $y=\alpha h,z'=\beta h$ with $h$ a three-vector. The kernel is generated by the minors by interchanging factors. The further relation is $h\cdot C=0$. In bidegree $(p,l)$ in the pair and $C$ respectively, every multiple with $p>0$ lifts using either $y\cdot C$ or $z'\cdot C$ by extracting one of $\alpha,\beta$. This proves the assertion, including the constant nonzero case by choosing coordinates. The multiples of the minors at order $j$ are removed by changing $v$ in order $j$. The two scalar products are removed by changing $v$ in order $j-1$ parallel to $y$ or $z'$, which preserves the determinant. This gives the same formal reduction. For $W_0$ use weights $1,1,-2,2,-1,-1$ on $y,z',v,t,w',D$ respectively, leaving $C$ fixed. The potential again vanishes on the fixed part.

Both critical charts have the regular parity. For the cyclic double point each missed row restores a forward equation variable and its reverse, changing dimension by two. At the split module the twelve point matrices in place of the cyclic chart change the dimension by an additional four (commuting pairs in the trace normal directions). Thus the constant weight used for the finite-modification cancellation holds also at these two exceptional modules.

As a finite check independent of the coefficient arithmetic, `tangent_cones` forms the exact matrices of homogeneous multiples of the two reduction ideals. In degrees $j=2,\ldots,5$ the double-point quotient has dimension $2(j+1)^2$ at both $a=0$ and $a=1$. For the split quotient the dimension in bidegree $(p,l)$ is
$$
(p+1)\left[\binom{p+2}2\binom{l+2}2-\binom{p+1}2\binom{l+1}2\right] .
$$
The check sums over $p+l=j$ and compares with direct elimination. These bounded tests complement the order-independent arguments above.

## Two marks on a graph quadric, flag J

This extends the preceding argument to $d=2k+1$ on X5 at ranks 5–10 and X6 at ranks 6–10. Put $b=m_2-s$ and $z=s-2$. On X8 the projection allows another rank-two residual, and the low forms fail to separate a vertical pair. The [double-octic argument](#degree-five-on-the-double-octic-flags-j-and-g) below treats that combination.

### Classification at the second loss

We require $g-1=3k-1$. With nonconstant functions the only split is a line and a maximal degree-$2k$ piece, at equality. Otherwise the no-quadric bound $2d-m_2+\mathrm{tail}(k,d,3,d)$ is strictly too small. On the quadric $Q$, if $I_{C/Q}(1)$ is slope semistable its dual has degree one at cost one on a rank-two support. The sectionless plane list is empty. The dual orientation of negative degree cannot have a section by slope, and a section of the positive orientation cannot be proper either. A full section would require a CM degree-one curve below the genus of a line. Thus the split test applies. Only the small degree one occurs, leaving a degree-$2k$ piece with at most one unit of loss. That piece is maximal. The hyperplane gap exceeds one and there is no neutral primitive CM module at cost one. In all cases the curve contains a complete intersection $D=(H,Q)$ of degrees one and two. The numerical tests are in `quadric_joined`.

Off the hyperplane locus the pure quotient $I_D/I_C$ is $\mathcal O_R$ on a graph. The generators $H,Q$ map to a coprime linear and quadratic pair $a,b'$ on the graph. The Koszul equation $Qa=Hb'$ forces the two restrictions to be a common scalar times $(a,b')$. This describes a smooth chart. Indeed the restriction maps onto the two linear and three quadratic values are surjective before quotienting by the two scales and the changes of $Q$ by multiples of $H$. This remains true at scalar zero. The chart has dimension $s+b-2$. Its locus with nonzero scalar is a disjoint graph and intersection. A hyperplane missing the graph as a component has Euler number two in these choices, and the condition that the quadratic misses their intersection leaves an affine space. At scalar zero, fix the projective linear entry of the pair. The quadratic must be nonzero at its root, giving Euler number zero after fixing the relative scale. Thus the total Euler number is two per graph.

The chart gives the full infinitesimal deformation as well. Products of $a$ with linear forms, together with $b'$, span all three quadratic values. Hence restriction onto the curve is surjective in degrees two and above. The unique generator of $H^0(\omega_C(-3))$ lifts, as do all the sections in twists $-2,-1$ by multiplication. They are the corresponding sections from $D$, since the residual graph contributes no such dual sections. The lifted annihilators recover $H,Q$ modulo the indicated changes. This proves persistence of the quotient description, including the disjoint case.

### Weights and independent count

The low ground module is now $D_R(2)$ and its residual quotient is $\mathcal O_R(-1)$. Again all low sections come from the unit. The analyses of primitive modules at costs one and two in the preceding section apply after an additional twist. For vanishing of the first cohomology pass from $J(1)$ to $J(2)$ by an integral pencil cut, on which the latter has degree $2k+1$. The low form $f$ is a quadric and separates all length-two schemes on these two models. At a canonical double divisor its evaluation on the line still has rank two. In the split chart the gradient of $f$ at a singular hyperplane can now vanish. All three of its components then vary independently since the quadrics supply all first jets and $H$ has zero first jet there. Thus exactly the same two reduction ideals and the same weights apply.

For the simultaneous smoothing let $p$ cut the two distinct points on $R$ at a general singular flag $(H)+f I_R$. Here $H$ contains $R$ and $f|_R$ is a nonzero multiple of $p$. Take $H_\epsilon=H+\epsilon A$ with $A|_R$ linear and coprime to $p$, and use $Q=f$ and the residual pair $(H_\epsilon|_R,f|_R)$. The limiting image has ideal $(\epsilon,p)$ at the two points. The resulting limit of kernels removes both canonical values on the generator $H$. The same high-section lifting and relative dual argument as above puts the simultaneous singular family in the closure of the new component.

At loss one the nonplanar ideal is $(Q)+H I_R$ with $Q$ through $R$ taken modulo $H I_R(1)$ and $H\nmid Q$. This has the same local presentation as the earlier ground chart, with $Q$ now the form through the graph and $H$ the multiplier. Variations of $Q$ through the graph supply both normal values, even on X6. High multiples of $Q$ give the other paired evaluation. At a canonical miss $H$ vanishes at the point, and the high coefficient of $Q$ vanishes there. For a general such configuration the linear section $a=H|_R$ cuts precisely that point. Perturb $Q$ by $\epsilon$ times a quadric lifting an entry coprime to $a$ and use the new residual pair. The limiting image is $(a,\epsilon)$, so exactly the value on $Q$ is removed. This gives the required one-variable smoothing. The support dimensions of all three CM families agree,
$$
 n_0=(z-1)+(b-1)+(V-1)=s+b-3+V-2=s+b-2+V-3 .
$$

Finally let $A_0=(z-1)e+Y$ and $J_0$ have the same meanings as above. The ground deficiency gives $2A_0+J_0+4z$, with no vertical term. The integral of points on $D$ gives $(b-2)(s-1)e+2(s-1)-2A_0$. Indeed the base locus of the quadrics is the graph and at $H$ through the graph the deleted multiples have Euler number two. Along the graph the extra generator contributes $2(b-1)+2(s-1)(b-3)-2z-J_0$. Off $H$ there are $b-1$ choices and on $H$ the two normal conditions leave $b-3$. A deleted multiple has zero normal derivative when its second factor vanishes or $H$ is singular there, giving the last two subtractions. Adding the disjoint family gives
$$
 \Delta B_2=(-1)^{s+b}N\big((s-1)(b-2)e+2s(b-1)\big).
$$
The generator sums the incidence contributions and the verifier independently compares the reduced expression with the exported coefficients. These eleven rows have unchanged numerical values.

## Quintic degree seven at the second loss, flag J

[The check in pencil.py](pencil.py) applies to $r=4,\ldots,10$, $d=7$, $i=2$. As before $C$ counts conics, $N$ counts lines and $U=\binom N2$. The grade varies with the support threshold of each rank. We give the additional arguments for the second loss. The [first loss](#degree-seven-on-the-quintic) and the [revision table](#revision-of-sixteen-x5-values) are unchanged.

### A quadratic slice forces a pencil

Let the CM curve $Z$ be nonplanar in the sense that it has no hyperplane equation, with $p_a(Z)-1=4$. A split from a nonconstant function requires equality for degrees one and six, or two and five. Both give a pencil quintic subcurve. The maximal degree-six flag contains its pencil. With constant functions a nonzero section of $\omega_Z(-2)$ also gives a pencil since $P(x)\ge x$ requires $x=5$. Assume there is no such section. Then $h^0(\mathcal O_Z(2))=10$.

The general hyperplane cut is a spanning length-seven scheme in three-space. It has at least five independent quadratic values, since the four affine linear values cannot already be closed under multiplication. Taking the five linear forms times the cutting equation shows that there are exactly five quadratic values on the slice and ten on the curve. The five independent quadrics through $Z$ restrict to all the quadrics through the cut.

Here is a scheme-theoretic check of the equality case. Let $A$ be the affine algebra of the cut and filter it by total degree. After the first four values the degree-two graded piece has dimension one. In degree three there is another value since the filtration has not saturated. The symmetric multiplication form on the three-dimensional space of leading linear values has rank one. Indeed choose $t$ with $t^2$ generating the degree-two piece. Commuting a further factor with $t$ shows that all cubic values are multiples of $t^3$, and a linear form orthogonal to $t$ multiplies every linear form to zero in the graded degree-two piece. Choose the other two coordinates spanning this kernel, and translate them so that for their linear span $W$ we have $tW\subset W+\mathbb C$. Also $W^2\subset W+\mathbb C+\mathbb C t$. Comparing $t(xy)=(tx)y$ for $x,y\in W$ first in degree two and then in the coefficient of $t$ gives $W^2\subset W$. The subspace $W$ has a common zero. Otherwise it contains a unit of the finite algebra, since the nonunits form a finite union of proper linear subspaces. Its powers would then span the identity as well. Evaluating at the common zero gives $tW\subset W$. Thus $W$ is an ideal and $A/W$ has length five.

The five multiplication relations for the two products with $t$ and the three products within $W$ are our slice quadrics. Their common positive-dimensional locus is exactly the line $W=0$. In the affine chart $tW\subset W$ forces $W=0$ at a solution except possibly at the finitely many eigenvalues of the two-by-two coefficient matrix. The equations for $W^2$ themselves give a finite algebra in the two coordinates. At infinity their leading terms again force $W=0$. Hence the base of the original quadrics has a plane component, since its general hyperplane section has just this line in dimension one, generically reduced by the first two relations. The intersection of $Z$ with the plane has degree five by the length calculation. It contains the plane quintic on $X$ by purity of that quintic. This gives the required pencil even in the equality case.

### Charts of the residual degree-two module

Write the pencil as $B=(h,f)$ and $I_B/I_Z=A(-1)$. Now $\chi(A)=3$ and the two generator values generate $A$. For a conic this is $\mathcal O_{\mathbb P^1}(2)$, with two coprime quadratics. On skew lines it has degrees zero and one in one of the two orders. On a single line it cannot be killed by the line ideal, since a generated bundle of rank two with just two generators would have characteristic two. Otherwise a generic section cuts out a cyclic double curve. The characteristic of a ribbon is at least three, with equality only on the minimal ribbon with nilpotent ideal $\mathcal O_L(1)$. There is no remaining finite quotient. Thus $A$ is the unit of that ribbon. These exhaust the supports by the degree-two classification.

On the conic the forms restrict to a common scalar times the coprime pair. The resulting smooth family has dimension six. At nonzero scalar the pencil projects to a basepoint-free pair of linear forms on the plane of the conic with affine lift parameters. Its Euler number is $3-2=1$. At zero scalar the two entries give a projective isomorphism with the space of linear forms vanishing on the conic, of Euler number zero. For skew lines, the two entries on the degree-one line are a basis and those on the other line specify one direction. Choose the linear equation killing the latter direction through the other line, excluding the hyperplane spanned by both lines. Its Euler number is two. Complete it to a pencil by requiring the restrictions on the degree-one line to be independent. The choices form an affine three-space. This gives a smooth fivefold for each order.

In both descriptions the sections of $A$ multiplied by linear forms span $H^0(A(1))$. Use the coprime quadratics on the conic, or the independent linear restrictions to the skew lines. Thus quadrics restrict onto $Z$ and the generator of $H^0(\omega_Z(-2))$ lifts, as do its linear multiples. These account for $H^0(\omega_Z(-1))$, since the residual dual term in that twist has no sections. The two linear annihilators lift and recover the pencil. This verifies the infinitesimal charts. The same argument applies to the independent ribbon generators below.

### Independent and dependent ribbon generators

Use the conormal pencil from the [degree-twelve calculation](#degree-twelve-on-the-quintic-flag-j). For a ribbon direction $v$ write $\partial_v H$ for the image of a linear form through $L$ in the quadratic sections of the conormal quotient. There are three simple direction roots where its rank drops from three to two. At a root the surviving quadratic pair has no common zero. Each root gives one hyperplane containing the ribbon. The primitive module there is isolated and reduced by the normal-sequence calculation above.

Normalize the generator images to $1,t$ with $t$ nilpotent, a linear section on $L$. If the images of $F,H$ are $1,t$, the pencil condition is precisely
$$
 H|_L=0,\qquad \partial_v H=t F|_L .
$$
For $t\ne0$, its zero specifies a point on $L$. Choose $H$ in the pencil through $L$ with $\partial_v H$ vanishing at that point. The product condition fixes $F|_L$ after normalization, leaving affine lifts modulo $H$. This is smooth of dimension five. The one evaluation of $\partial_v H$ is surjective also at the roots. When $\partial_v H=0$ the lift must be nonzero modulo $H$, leaving Euler number zero there. The result is $2\cdot2\cdot2-3\cdot2=2$. The ambient linear forms on the ribbon give all five values in twist one except at a root. There the additional multiples of $t$ complete the basepoint-free conormal pair to all three quadratics, so the preceding lifting argument applies.

At $t=0$ there is a projective three-space of choices at each root. The two hyperplane parameters and $v$ solve the three displayed constraints locally by simplicity of the root. This leaves a smooth five-dimensional chart. To check for extra tangent directions, a deformation keeping a hyperplane has at most three parameters from the linear section of the fixed primitive module. The failure to lift the hyperplane lies in the cokernel of ambient linear restriction to $Z$. Here
$$
 h^0(\mathcal O_Z(1))=3+h^0(\mathcal O_Y)=6
$$
for the ribbon $Y$, by the sequence with the pencil and surjectivity of linear forms on the pencil. Four values come from the ambient space, so the total tangent dimension is at most five. The independent family reaches these points in dimension five. Indeed $t$ is free and the other three equations are solved as above. This proves smoothness also in the dependent limit. The high restriction uses the same generator test with products of degree $r-1$, which span even at a root. For example, multiplying a basepoint-free pair of quadratics by two independent linear forms gives all cubics.

For the other primitive modules at CM cost two write $K=J(1)$, $\deg J=2$, $\chi(J)=0$. A section of $J$ gives just the ribbon. A section of $J^\vee(1)$ would require a degree-three curve of genus $-1$ on the hyperplane, excluded as above. In the remaining case $J$ has zero cohomology. The integral cut argument for degree twelve gives $h^1(J(1))\le1$ and $H^1(J(2))=0$. If equality held in the first bound, three sections of $J(1)$ would have at least three linear relations since $h^0(J(2))=9$. They have generic rank two as a matrix of relations, by the rank bound in the generated-pencil calculation. Their primitive left kernel must have degree at most one. Otherwise two columns with coprime maximal minors would force all further columns to be constant combinations. Its three independent linear entries vanish together in at most a point on the hyperplane, so the ratio yields a section of $J$ by depth. This contradiction proves the required vanishing. The twisted cubic at cost one has a generated quadratic ideal and needs no correction.

### Marks on the conic and the two distinct lines

For the ground conic use the [graph-pencil proof](#two-marks-on-a-graph-pencil-flag-j) with the rigid conic in place of the graph. The changes needed there are as follows. The projected line is replaced by the conic's plane. Its fixed locus consists of the conic and its residual cubic with six simple contacts. The two normal restrictions of its plane forms span at all other points. At each contact one singular hyperplane occurs, with transverse motions given by the hyperplane parameter and the graph point. These statements follow also by writing the quintic on the plane as the product of the conic and the residual cubic. There is no vertical deficiency. Linear forms restrict onto the full intrinsic quadratic system on the conic, so they supply the two values on every divisor. At a split quotient a nonzero low linear form modulo the singular hyperplane has nonzero first jet. The curvilinear and split local potentials are therefore the ones already reduced. For the simultaneous smoothing restrict the two linear forms to a pair of quadratics, initially $(0,p)$ where $p$ cuts the length-two divisor, and perturb to a coprime pair. As before the two values removed are on the first generator. The CM family with supports has dimension $6+V-3=V+3$, exactly the dimension of the ground conic family with supports. The single-mark smoothing uses the earlier degree-one pair on the abstract conic.

In the cost-one conic family choose a basis $a,b'$ of intrinsic linear sections. The two ambient linear forms have restrictions $aT,b'T$ for a common intrinsic linear section $T$. Near a point of the conic use one generator with unit value and subtract a local multiple of it from the other. The resulting ideal is again of the form $(H)+fI_R$ near the conic, now with the coefficient in the combination defining $H$ a function of the line parameter. The value of $f$ varies with $T$ at the point. The two normal values of $H$ vary by the plane forms except at the six contacts, where the first derivative of $T$ supplies the missing normal. Indeed after setting $T(p)=0$, the combination of the two plane restrictions before passing to the conic is a multiple of the conic equation. Its coefficient is, up to scale, the remaining linear coefficient of $T$. Thus at a contact a singular combination requires $T=0$. The high coefficients evaluate independently since the two syzygies obtained by multiplying the intrinsic pair by linear sections on the abstract conic lift to ambient quadrics and one has unit coefficient at the point. The one-reverse calculation applies. The smoothing replaces the pair of restrictions with their coprime quadratic perturbation at the simple root of $T$.

The corresponding integral can be performed before choosing the high support. For a point outside the plane the two pencil incidences cut the projective five-space to a three-space with a dependent projective line removed. On the residual cubic off the conic only an invertible plane pair occurs, with Euler number zero. At a point of the conic one linear condition $T(p)=0$ leaves Euler number $5-4=1$. The points on the pencil thus give $2(e+4)+2$. On the conic off the pencil take $T(p)\ne0$, giving two in Euler number. For the extra canonical generator require the singular combination. Away from the contacts it fixes two lift parameters after normalizing the nonzero section $T$ vanishing at $p$. At a contact the remaining invertible plane pair with prescribed ratio has Euler number zero. This adds $2-6$. With the ground deficiency $2(e+2)+8-6$ and the disjoint locus of Euler number one, the total excess is $(4e+15)C$.

For a pair of skew lines take the blowup from the first-loss calculation. Near the first line the local ideal again has form $(H)+f I_L$, with $H$ through $L$ and the other hyperplane through the second line. At the exceptional divisor take the independent lift modulo the common span for $f$. It varies freely in that projective three-space. At a singular hyperplane through a point of $L$, its two normal entries vary freely, since the common span is smooth and this point is off the exceptional divisor. Thus the same one-mark equation applies. The general smoothing varies $H$ to make its restriction independent of $f$ on the first line, keeping $f$ through the second. Use the resulting two restrictions as the degree-one pencil on the first line. At zero the value on $H$ is removed at the root of $f$, as required. High multiples of the other line ideal supply the coefficient of $H$ freely at that root.

The pencil incidence has Euler numbers $4,6,8$ at points off the common span, in that span off the lines, and on the lines, respectively. These are obtained by taking the two planes of hyperplanes through their respective lines. Where the common span is allowed, replace its pair by the two-dimensional projective space of lifts through the chosen point. The smooth hyperplane surface has Euler number $55$. The two lines provide another $2\cdot2(4+2)$ from points off the pencil and the singular choices. Undo the ordinary primitive term by adding $2\cdot55$ with the opposite sign, and include the two orders of the degree-one pencil. The correction is $(-4e-36)U$.

### A marked repeated line and its smoothing

For $I_B I_L=(h^2,hy,y^2 q)$ as above take generator values $\alpha,\beta$ on the canonical module and ambient unit value $u$. The two syzygies give the three relations
$$
 y\alpha+uV_1=0,\qquad -h\alpha+yq\beta+uV_2=0,\qquad -h\beta+uV_3=0 .
$$
The three $V_i$ vary freely by the products of the two linear ideals. Off $L$ use the regular pencil calculation. Along $L$, if $\alpha\ne0$ eliminate $h,y$ at the quotient by their unit coefficients, leaving $u$ times one independently variable high value. If $\beta=1$ eliminate $h$. Up to a change in the high values, two equations remain,
$$
 y\alpha+uA=0,\qquad yq+uB'=0.
$$
Where the two-by-two matrix has rank one the remaining equation after elimination is the product of a variable and the determinant, with nonzero differential of the determinant. At $q=0$ the parameter $q$ is available independently. At a fixed point of the graph the two-plane defining the pencil varies in the Grassmannian of planes in the three-space of linear forms through $L$. Having dependent normal values is precisely the smooth divisor of planes containing the kernel direction. Thus the rank-zero point has four independent matrix entries.

We give the smoothing on the dense locus with independent pencil normals. Choose a general ribbon direction $v$ and a point $p$ on $L$, with $t$ a linear section vanishing there. In the fixed pencil choose $H$ such that $\partial_v H(p)=0$, and complete it with $F$. Lift $\partial_v H/t$ to an ambient linear form $K$. Replace $F$ by $F+\epsilon K$ and map the generators $H,F+\epsilon K$ on the ribbon to $t,\epsilon$. The Koszul equation holds identically. The limit of kernels inside $I_B I_L$ removes exactly one value at $p$. Indeed for $aH+bF$ with $a,b$ through $L$ the lifting condition on the ribbon is divisibility of $\partial_v b$ by $t$. At $p$ this functional is proportional to the second directional value of the quadratic normal part of $aH+bF$ along $v$, since the first directional value of $H$ vanishes and that of $F$ does not. Consequently the high supports lift precisely with that one value removed. The relative dual gives a point modification of the original hull.

These limits fill the singular family. For fixed pencil and point, a general normal quadratic has finitely many root directions, with the two roots distinct. The image of the family of limits therefore has dimension $2+1+1+(V-3)=V+1$. It is in the singular locus since a regular deformation would preserve the point. The rank-one equation above gives the same dimension and is irreducible on the general stratum, a hyperplane of high values over each projective choice of the quotient. The determinant description gives its closure also where the normal rank drops. The ribbon family with high supports has dimension $5+V-3=V+2$. The single reverse variable at rank one thus gives potential $t_0 xy$ by the same dimension argument as before.

At rank zero, to first order in the reverse variables $a,b'$ the potential is
$$
 W_0=a(y\alpha+uA)+b'(yq+uB').
$$
The reduction used for two graph marks has a particularly simple form here. At each higher order the first perturbation vanishes for
$$
 y=u=0,\qquad a\alpha+b'q=aA+b'B'=0,\qquad \alpha B'-qA=0 .
$$
Indeed, a general point of this cone is rank one, with reverse direction the unique relation between the two equations. The smoothing just proved applies. Dividing by the common reverse scale and eliminating the two transverse pairs gives the stated vanishing on a dense set, hence on the cone. The three matrix equations are the minors of the two-by-three matrix with columns $(b',-a),(\alpha,q),(A,B')$. They generate a prime ideal by the interchange-of-factors argument. Terms containing $y,u$ with positive reverse degree are multiples of the forward gradients of $W_0$. The two linear conditions are gradients as well. Finally either reverse variable times the determinant is a combination of the two linear conditions. Thus successive gradient changes remove every higher term as in the graph calculation. The graded dimension of the minor quotient is $(j+1)\binom{j+2}{2}$ in degree $j$, checked separately through degree five. Scaling $y,u$ oppositely to the two reverse variables gives Milnor Euler number zero. The regular sign holds throughout the marked repeated component.

The marked repeated line therefore gives $-(e+10)N$ as computed in the revision section. The ribbon contributes $-(12+2)N$ from its dependent and independent generators, with $6N$ restored from the regular primitive factor. Combining the three support types gives
$$
 \Delta B_2=(4e+15)C+(-4e-36)U-(e+18)N.
$$
This reproduces the revised values for all seven ranks with an independently regular complementary evaluation. The formula by itself says nothing about the additional degree-eight contribution at rank three.

## First complementary graph matrices, flag G

The [extension to three and four points](LONGER_GRAPHS.md) uses the same presentation. [graph_matrices.py](graph_matrices.py) tests the additional hypotheses of this argument, and [complement.py](complement.py) performs the two-column count given earlier. The ranks are $r=a+b$ and the two curve degrees are $d=kb-1$ and $D=ka+1$, at loss $i=a-1$. The numerical section test in at least one orientation is a separate requirement. The following are the rows which pass.

| Models | $(a,b)$ | $(r,i)$ |
|---|---|---|
| X5, X6, X8 | $(2,1),(3,1)$ | $(3,1),(4,2)$ |
| X5, X6, X8 | $(2,2),(3,2)$ | $(4,1),(5,2)$ |
| X5, X6, X8 | $(3,3)$ | $(6,2)$ |
| X8 | $(2,3),(3,4)$ | $(5,1),(7,2)$ |

On X8 at $(r,d,i)=(6,5,2)$ use the [degree-five low calculation](#degree-five-on-the-double-octic-flags-j-and-g) established below.

### Sheaves without an ordinary section

Denote the CM hull by $F$ and its surface dual twisted by one by $G$. The full determinant surface is $P$. The complementary nonplanar threshold is exactly $i$, and the primitive evaluation in degree $D$ through this loss fails only for the canonical length-$i$ quotient on a graph. For $a=2$ use the cost-one vanishing test, generation on the other CM cases and $D_R(2)/\mathcal O_S(2)=\mathcal O_R(-1)$. For $a=3$ use the [primitive extension test](#locating-the-only-missed-evaluation) and the classification there. In particular there is no CM failure of first cohomology. These are statements about fixed primitive modules and curves, independent of the high support rank.

Suppose $F$ has no section. If $G$ has a full section, $F=I_{C'/P}(1)$, where $C'$ has no hyperplane equation. Thus all the loss is used by the nonplanar curve and there is no extra finite modification. Its ideal is $H I_R+(Q)$ for $H$ linear, $Q\in I_R(a)$, $H\nmid Q$. Writing the support as $Hg-QF_b$ gives exactly the matrix
$$
 E=\mathcal O(-a)\oplus\mathcal O(1-r)
 \longrightarrow A= I_R\oplus\mathcal O(1-a),\qquad
 \begin{pmatrix}Q&g\\ H&F_b\end{pmatrix}.
$$
Here $g\in I_R(r-1)$ and $F_b$ has degree $b$. The cokernel description follows by taking the row $(H,-Q)$ into the ideal and using the second column for the support equation.

By slope the only proper support of a section of $G$ has degree $r-1$. Call it $T$, and let $S$ denote the hyperplane remainder. Set $\delta=D/r-k/2$. For a saturation gain $x$ use $0\le x\le(r-1)\delta$. The difference of required and maximal characteristics is
$$
 V_D-i-m_{r-1}+(r-1)x-P(x)-C(D-k(r-1)-x).
$$
It is $-i$ at zero. The only other nonpositive case is $x=1$ for $b<a$, with equality. At equality the saturation is $D_{R/T}$ and its quotient is the primitive unit twisted by $1-b$. Dualizing gives
$$
 0\longrightarrow\mathcal O_S(1-a)\longrightarrow F\longrightarrow I_{R/T}\longrightarrow0.
$$
Pull back along $I_R\to I_{R/T}$. The extension splits there because $\operatorname{Ext}^1(I_R,\mathcal O_S(1-a))=0$. Resolve the hyperplane, then use CY duality and the ambient line restriction in positive degrees. This gives the matrix with $Q=0$ after a row operation.

At zero gain write the quotient of $G$ by $\mathcal O_T$ as $J\subset J_0$ with primitive CM hull $J_0$ and point quotient $U$. If $U=0$, the unit of $T$ lifts on dualizing, since the obstruction group is dual to $H^1(J_0(r-1))=0$. For $U\ne0$, CM depth excludes a pullback of an extension of $J_0$. Thus the class must have nonzero boundary in $\operatorname{Ext}^2_X(U,\mathcal O_T)$. The dual test is evaluation from $H^0(J_0(r-1))$ on the restriction of $U$ to $T$, by the two-term resolution of $T$. More explicitly the map from this section space to $\operatorname{Ext}^1_X(\mathcal O_T,J_0)$ followed by restriction onto $\operatorname{Ext}^1_X(\mathcal O_T,U)$ already supplies those values. Hence all the loss must occur in $U$, on the canonical graph divisor $Z$ of length $i$ inside $T$, and $J_0(r-1)=D_R(a)$ on $S$. The point quotient is cyclic up to a line twist. The relative dual sequence gives
$$
 0\longrightarrow I_{R/S}(1-a)\longrightarrow F\longrightarrow I_{Z/T}\longrightarrow0 .
$$
Indeed the finite dual term has full length by CM depth and is the dual of the cyclic divisor module.

Pulling this extension back to $I_Z$ gives the unique nonzero class up to scale. Its dimension is one by the same evaluation defect, using $H^1(I_{R/S}(1-a))=0$. A zero class would give a map from $I_Z$ lifting the unit on $T$, which would extend by depth to a section of $F$. Lift a polynomial $p$ of degree $a-1$ cutting $Z$ on $R$. The extension over $I_Z$ has explicit middle term
$$
 \frac{I_R\oplus\mathcal O(1-a)}{(Hp,H)\mathcal O(-a)}
 \longrightarrow I_Z,\qquad (u,v)\mapsto u-pv .
$$
The kernel is as required and the class cannot split, since the middle term has depth at least two at the points and $I_Z$ has depth one. Lifting the equation of $T$ gives the second column. This proves exhaustiveness at both proper limits. All sheaves in this case are CM.

### Stability and the matrix germ

Here slopes are in degree units, with $\mu=-kr/2+d/r$. Use the pivot conditions of the [parameter count](#complementary-graph-matrices-flag-g). The linear entry $H$ cannot vanish in a stable matrix, since the degree-$a$ graph ideal then has slope $-ka/2-1/a>\mu$. If $F_b$ vanishes modulo $H$, the rank-$(r-1)$ graph ideal has slope $\mu+\delta-1/(r-1)$. If $Q$ vanishes modulo $H I_R(a-1)$, the primitive submodule has slope $k(1/2-a)$. These comparisons force the indicated pivots. For $b=1$ allow all column changes.

Conversely, in the full case $I_{C'/P}(1)$ only a rank-$(r-1)$ subsupport needs a curve loss to prevent destabilization. Outside the hyperplane $H$ at least $k(a-1)$ curve degrees remain after cutting away any other hyperplane. This follows by using the complete intersection $(H,Q)$, on which that linear cut removes at most $k$ degrees, also for a multiple component. This exceeds $(r-1)\delta$. For $H$ itself to be a component would require $H\mid F_b$. The residual degree there is one, sufficient exactly when this pivot may vanish.

For a proper presentation let $K$ denote the primitive submodule in the displayed extension. Its slope is smaller than $\mu$, except possibly for $K=I_{R/S}(1-a)$ in the X8 middle sectors. There the code checks $r\chi(K)<V_d-i$. A proper image of rank at most $r-2$ inside the quotient on $T$ has slope at most $-kr/2$. For a rank-$(r-1)$ subsheaf disjoint from $K$, if $F_b$ is nonzero modulo $H$, it must lose at least $k(a-1)$ curve degrees. Indeed away from points of the residual graph on the intersection the obstruction to splitting the two hypersurface pieces is the restriction of $F_b$ to $S\cap T$. Equivalently push the extension along the primitive inclusion into the line bundle and use the hypersurface resolution. A subideal on $T$ on which the extension splits is annihilated there by this entry modulo $T$. On $S$ the quotient by $T$ and $F_b$ has degree at most $kb$ out of $k(r-1)$. In the graph-ideal quotient case $T$ contains $R$, and a previous loss on $R$ is included in this bound by measuring the image inside the unit of $T$. If $H$ divides $T$, a nonzero entry on $S$ already obstructs generic splitting. When the bottom pivot may vanish $(r-1)\delta<1$. A loss of one suffices, and splitting on a finite-colength subideal of $I_{Z/T}$ is impossible by the nonzero class over $I_Z$ and depth. This verifies stability for the counted matrices.

The germ is particularly simple in this presentation. One has $\operatorname{Ext}^1(A,A)=\operatorname{Ext}^1(E,E)=0$ by graph rigidity and restriction of sections. Also $\operatorname{Ext}^{0,1,2}(A,E)=0$ by duality and the positive twists of the entries. Hence $\operatorname{Ext}^1(A,F)=0$ and every map from $A$ to $F$ comes uniquely from an endomorphism of $A$. The quotient map lifts and the kernel stays isomorphic to $E$ in a small extension. A different graph has no map from its ideal to $F$ by the same vanishing and the double duals of line ideals. This gives a smooth germ of dimension $\dim\operatorname{Hom}(E,A)-\dim\operatorname{Aut}(E)-\dim\operatorname{Aut}(A)+1$ after removing the scalar automorphism. The pivot counts thus carry their actual dimension sign, including at a proper section.

### The ordinary incidence and its one missed evaluation

For $2d<kr$ we can use the conjugate ideal chart as in the small-curve calculation. The hull with a section becomes $I_{C/P}$ after dualizing, and a finite modification is $I_{W/P}$. The proper subsupport slope test for these ideals is strict. First count the support incidence as though $I_W(r)$ had no first cohomology. Its signed answer is the usual fixed low factor multiplied by $(-1)^{V_d-1}(V_d-i)$, with the point convolution. One way to recover this fixed factor is to do the same incidence in rank ten at the same $d,i$. The available ordinary rank-ten calculation has independent high evaluation. Its projective bundle over the very same Hilbert scheme on $X$ has fibre dimension $V_d(10)-i-1$, so dividing out the signed fibre gives the intrinsic Hilbert weight. This argument uses the rank-ten result of the present calculation only, and the generator independently uses the low factors.

Let $C$ be the CM curve in $W$. On a hyperplane, modulo its equation, $I_C(r)$ is the primitive module of complementary degree $D$. For curve loss $c$ the finite quotient has length $i-c$. The multiples of the hyperplane equation supply all their values, and the primitive test leaves a single possibility. It requires the ground primitive module, so $C$ is residual to $R$ in $(H,F_b)$, and the point quotient must be the canonical length-$i$ divisor on $R$. For $b=1$ the linear equations form a pencil. The low curves outside the hyperplane at these losses have the independent high restrictions already checked for the generated families. In particular at loss two only unmarked restriction is needed there. For an X8 degree-three nonplanar curve at loss one, the pencil times the graph ideal and the quadratic lift of the linear syzygy generate in weight at most five, sufficient at the single remaining point.

There is one apparent exception to the monomial test, X8 at $r=4,d=1,i=2$. On a vertical cyclic pair the two linear generators $h,f$ of the projected line can be multiplied only by ordinary cubics, but the last generator $g$ of the graph has weight four. A missed value on a cyclic pair would require the images of $h,f,g$ in the quotient to be proportional to one generator by constants. The Koszul relations would then force their actual restrictions to be proportional by the same constants. Since $g$ is nonconstant in the vertical algebra, both linear equations must vanish and map to zero. The hypersurface relation would now force the conjugate graph equation to vanish on the entire double fibre, impossible. The split quotient is separated by the generators themselves. This leaves only the canonical divisor on the conjugate graph, as before.

At such a divisor use normal coordinates $x,y$ for $R$ and write $H=xA+yB$, $F_b=xC+yD'$. The residual ideal is generated by $H,F_b,g$, with $g=AD'-BC$. The two relations express $xg,yg$ in terms of $H,F_b$. The canonical quotient maps $g$ to one and the other generators to zero. Near it the two relations eliminate the two normal coordinates of the point scheme, leaving the two generator values $\alpha,\beta$ and the divisor parameters. This gives a smooth ambient ideal chart. To check the lifting test one can apply the finite-quotient argument to $I_C$ itself. Its depth at points is at least two, its CM curve deforms on the smooth ground family, and the two normal motions supply all the relations on a cyclic divisor. The unit generator $g$ is local. On overlaps its values transform by units.

Represent a support locally by $HU+F_b T+gL$. The canonical coefficients $L$ on the graph are the sections of $\mathcal O_R(a-3)$, of dimension $i-1$. Eliminate these $i-1$ values. The last equation has the perfect pairing $\tau(\alpha U+\beta T)$ on the divisor algebra, as in the repeated-point calculation. Both $U,T$ vary freely there in degrees $r-1,a$. At a singular point $L$ restricts identically to zero on the line, so the support is $HU+F_b T$ with $U,T$ vanishing on the divisor. If $l$ is the ground curve dimension, the singular family has dimension $l+V_d-2i$, including the choice of divisor. Its incidence is a projective bundle, hence irreducible for the fixed graph. The matrix germ above has dimension exactly one more. We describe the required smoothing below.

### The two X8 middle sectors

Here use the original positive orientation throughout, since a subsheaf on a proper support can have the same slope. The ordinary hull has its unique unit by the curve bound and is stable by the proper-support estimate with at most $d$ degrees of pole. The no-unit classification above used only a section of the twisted dual and the stability test on $F$ itself. It remains valid.

For a quotient of the ordinary hull $D_C$ let $z'$ be the length generated by its ambient unit. If $z'<i$ the high multiples evaluate on that image, by the primitive test with strictly smaller length. The remaining relations are the low ones. The ground low primitive module for $b=a+1$ can also be written $D_{R'}(a)$ for the conjugate graph $R'$, by the residual pencil. Its only missed low evaluation is the entire canonical divisor on $R'$ with zero ambient value. The two normal equations are then solved in the low graph chart. The paired high coefficient uses only the multiples of $H$ of degree $r-1$, which evaluate independently. Thus the low smoothing works here as in the earlier one- and two-mark arguments. In particular the ambient value distinguishes this case from the following case also at branch contacts.

If $z'=i$ normalize the ambient value to one. The support-and-lift equations are the transposed residual presentation. The three entries of the high form in the preceding chart, plus a linear combination of the two relations with arbitrary coefficients $\alpha,\beta$ in the divisor algebra, must vanish there. The sole possible miss in evaluation on $I_C\otimes\mathcal O_Z(r)$ again requires the ground residual curve and a divisor on $R$. Indeed a nonzero annihilating functional gives a cyclic quotient of length at most $i$ by the perfect pairing on the length-one or length-two cyclic algebra. A shorter quotient evaluates, and equality requires the canonical quotient. The first two equations use $U,T$, and one eliminates $i-1$ values of $L$ as before. The last equation now has the pairing $\tau(x\alpha+y\beta)$ with the normal displacements to $R$. Its singular family has the same dimension and same generic member as before. Consequently the finite-modification integral has exactly one extra support choice per such divisor. At zero ambient image the other, low correction is already included in the low curve factor.

### A limit of nonzero determinants

Take a general divisor of the indicated length, disjoint from the residual curve, cut on the line by $p$ of degree $a-1$. Lift $p$ to the ambient space. Take a singular support $HU+F_b T$ from the preceding description. Lift $T|_R/p$ and $U|_R/p$ to forms $K,L$ of degrees one and $b$, respectively. Set
$$
 H_\epsilon=H+\epsilon K,\qquad F_\epsilon=F_b-\epsilon L,\qquad
 Q_\epsilon=pH_\epsilon-\epsilon T,\qquad
 g_\epsilon=pF_\epsilon+\epsilon U.
$$
The upper row vanishes on the graph. The determinant up to sign is $\epsilon(H_\epsilon U+F_\epsilon T)$, so after removing the common parameter this is a family of the required surfaces. For general choices on the open disc the pivots are in the stable locus.

To see the sheaf limit replace the target of the columns by
$$
 \mathcal A=\ker\left[\mathcal O\oplus\mathcal O(1-a)
      \xrightarrow{(\epsilon,p)}\mathcal O_R\right].
$$
Off zero the change of row variables $(u,v)\mapsto((u-pv)/\epsilon,v)$ identifies the old target with this one. The columns become $(-T,H_\epsilon)$ and $(U,F_\epsilon)$. The image ideal $(\epsilon,p)$ on the line is flat over the parameter. At zero $\mathcal A$ specializes to $I_Z\oplus I_R(1-a)$, since the second value must vanish on the graph and the first must vanish modulo $p$ there. Injectivity of the columns on the special fibre gives a flat family of cokernels. With $I_Z$ replaced by the unit the special cokernel is $D_C$. Indeed the quotient by that unit is $I_R/(H,F_b)$ twisted by $1-a$, which is $\omega_C(-r)$ by linkage, with the extension given by the support equation. Equivalently dualize the two relations of the residual ideal. Thus we get precisely the positive marked limit at the general divisor.

For the conjugate ideal chart take the relative surface dual. It is flat over the parameter and injects on the special fibre into $I_{C/P}$ by the Hom sequence. It is an isomorphism away from $Z$ by CM duality and base change there. Its image has colength $i$ by the Hilbert polynomial. At each of the $i$ distinct points a loss is necessary. Otherwise a local unit dual map would lift, giving a nearby injection into the surface unit with flat point quotient. This contradicts depth of the CM general member. Hence this limit is exactly $I_{W/P}$ at the general missed divisor.

The closure and dimension test now give the one-reverse potential with the regular sign throughout the singular family. The extra support contribution is the signed count of the ground curves times $i+1$. As $i+1=a$, it restores precisely the removed zero determinants in the parameter count. [audit_matrices in verify.py](verify.py) reconstructs the sum from the rank-ten rows and the smoothing dimension minus the dimension of the matrix base, without using the generator's separate counts of the matrix entries.

## Elliptic matrices on X6, flag G

Use the [degree-eight classification](#the-elliptic-residual-on-x6) and replace the graph in the [matrix argument](#first-complementary-graph-matrices-flag-g) by its residual elliptic double cover $E$. The degree is $D=8$, $a=2$, $r=b+2$, $d=3b-2$, $i=2$. There are $N=7884$ such covers. The separate section tests are the two-orientation projection at rank three and the [rank-four](#evaluation-in-the-two-orientations-on-x5-and-x6) and [rank-five](#two-successive-twists-on-x6-at-rank-five) evaluation arguments. Here are the three results, checked by `elliptic_matrix` in [graph_matrices.py](graph_matrices.py).

| $r$ | $d$ | $j$ | Ordinary contribution | Additional contribution | $\overline\Omega$ |
|---:|---:|---:|---:|---:|---:|
| 3 | 1 | 4 | −2,823,055,416 | −567,648 | −2,823,623,064 |
| 4 | 4 | 7 | 207,206,846,172 | −3,942,000 | 207,202,904,172 |
| 5 | 7 | 11 | 2,236,080,903,372 | −8,041,680 | 2,236,072,861,692 |

### The three pivot conditions

The image of a full complementary section, in the absence of an ordinary one, requires the nonplanar ideal $H I_E+(Q)$ at exactly cost two. For a proper section set $\delta=8/r-3/2$. The positive saturation allowance $(r-1)\delta$ is $7/3,3/2,2/5$ respectively. The differences of required and maximum characteristics, starting at gain zero, are $(-2,1,0),(-2,1),(-2)$. At gain two and rank three equality forces the elliptic double cover and the primitive unit. At gain zero use the primitive extension test in degree eight. As in the case of the graph, equality at cost two gives a non-CM modification. More explicitly the quotient of the extension by the unit has kernel $\mathcal O_S(1)$ and quotient $\omega_E(-1)$ before twisting back. Its inclusion into $D_E(1)$ is induced by a nonzero section of $\mathcal O_E(1)$. Its cokernel has length two. This rules out a CM failure and forces the canonical pair in the finite obstruction. Thus the same pullback as for the graph gives the two columns
$$
 \begin{pmatrix}Q&g\\ H&F_b\end{pmatrix}:
 \mathcal O(-2)\oplus\mathcal O(1-r)\to I_E\oplus\mathcal O(-1).
$$
Indeed $H^1(I_{E/S}(-1))=0$, the defect is exactly one and the extension over the ideal of the pair is represented by $(Hp,H)$, where $p|_E$ cuts the pair. All the ambient lifts in the two proper cases exist since for $t>0$ the two summands of the double cover are $\mathcal O(t),\mathcal O(t-2)$ on the projected line, with no first cohomology and surjective restriction. The same vanishings and the rigidity of $E$ give the smooth matrix germ by the Ext calculation above. The minimal linear pencil of the projection of $E$ lifts by restriction, and taking its residual graph proves rigidity over small extensions.

The linear entry must be nonzero since the quadratic elliptic ideal has slope $-4$, above each required slope. For $b=1$ the linear row must have rank two since a loss of two on the quadratic part would be insufficient. For $b>1$ require $Q\ne0\bmod H I_E(1)$ since the primitive unit twisted by $-1$ would destabilize. The primitive ideal $I_{E/S}(-1)$ has slope $-13/2$ and is allowed in all three cases.

Conversely, only a part of degree $r-1$ can destabilize. In the full case removal of a hyperplane other than $H$ leaves at least three degrees on the complete intersection. Removing $H$ itself, when allowed, leaves two. In the proper case a subsheaf disjoint from the primitive kernel must again lose at least three degrees when $F_b$ is nonzero modulo $H$, by the restriction of $F_b$ to the intersection as in the graph argument. There is one extra check at $b>1$. If $F_b$ is a multiple of $H$, eliminate it by the first column. Now $T=(g)$ contains $E$ and there is a second exact sequence with kernel $I_{E/T}$ and quotient $\mathcal O_S(-1)$. An ideal in $\mathcal O_T$ losing less than two curve degrees has no map to that quotient. If $S$ is a component of $T$, restriction modulo torsion is an ideal on $S$ of loss at most one, whereas a nonzero map to the twist would require loss at least three. Otherwise the supports already exclude a map. Thus the subsheaf would lie in $I_{E/T}$, an impossibility. This checks stability also at the vanishing lower pivot.

### The two evaluations and the sign

The ordinary contribution uses exactly the low Hilbert factor at rank ten. The curve at rank three is the graph. The off-hyperplane low curves at ranks four and five were classified in the sections on the [graph pencil](#two-marks-on-a-graph-pencil-flag-j) and the [graph quadric](#two-marks-on-a-graph-quadric-flag-j). For these it suffices to check unmarked restriction at loss two and one value at loss one. The pencil times a graph ideal and the extra syzygy, or the quadric together with the linear multiple of the graph ideal, generate in the required twist. All ambient multiples of a hyperplane separate pairs since $r-1\ge2$.

The only missed value is therefore on the ground residual curve of $E$ in $(H,F_b)$, at a divisor of $\mathcal O_E(1)$. For $b=1$ the same conclusion follows from the graph ideal generated by the two linear forms and the graph equation of weight two. Modulo the linear forms that equation generates a module on $E$. A deficient functional on two points must kill the linear generators, whose multiples already separate the pair. It must thus be the one relation on the canonical pair. This includes the ramified double point.

Use the local residual presentation with two normal coordinates of $E$ and the generator given by the determinant of their coefficients in $H,F_b$. The remaining canonical evaluations are the two sections of $\omega_E(1)$. One eliminates a value and the other pairs with the normal to the pencil in $\operatorname{Sym}^2 E$, by the Abel calculation above. The two values of each of the other generators pair with two high coefficients, since degrees $r-1$ and two separate the pair. Thus the transverse rank is ten. Write $l=0,3,7$ for the ground curve dimensions. The singular family has dimension $l+1+V_d-2-4-1$. Indeed the high coefficient on $E$ vanishes identically, and four ordinary values vanish. It is an irreducible bundle of projective spaces for each $E$. The matrix dimensions from the two fixed objects are $15,31,57$, exactly one greater in each case.

For a general pencil divisor disjoint from the residual curve take the perturbation and change of target of [the determinant limit](#a-limit-of-nonzero-determinants). The quotients $T|_E/p$ and $U|_E/p$ now have twists one and $b$, so they still lift. The ideal $(\epsilon,p)$ on the smooth elliptic curve gives the very same specialization, including the two lost values in the conjugate ideal chart. Hence the closure and transverse rank test applies on the entire singular family with the sign $(-1)^{l+V_d-1}$. This calculation concerns the common weight, which is not determined by the Euler identities alone.

For each cover the matrix base and the remaining vector rank are $(6,12),(20,25),(20,51)$ in Euler number and rank. The deleted zero determinants require both lower entries to vanish on $E$, and the upper entries to be their products with $p$. Their Euler numbers $2,12,28$ equal twice the respective numbers $1,6,14$ of ground choices. Each is restored by the extra value along the pencil. This gives the three additional contributions above with negative sign. The verifier obtains the ordinary summand from rank ten and the projective rank from the smoothing dimension independently of these vector counts.

## Even complements on the double octic, flag G

Consider $r=a+b$, $D=2a$, $d=2b$, $i=2$ on X8. Both orientations have to be considered. We retain the [fixed-polynomial count](#vertical-marks-and-proper-sections-on-x8-flag-v) and give a separate argument for its weights. In particular we need the germ at a proper section, including the directions which smooth it. [cover_matrices.py](cover_matrices.py) checks the bounds, resolution polynomials, dimensions and signed counts in this argument.

| $(a,b)$ | $(r,d,j)$ | $V_d$ | $W=V_D-2$ | Correction | $\overline\Omega$ |
|---|---|---:|---:|---:|---:|
| $(2,1)$ | $(3,2,3)$ | 16 | 12 | −180 | −7,900,828 |
| $(3,1)$ | $(4,2,4)$ | 30 | 22 | −1,276 | −15,802,572 |
| $(3,2)$ | $(5,4,6)$ | 46 | 40 | −2,320 | −118,469,988 |
| $(3,3)$ | $(6,6,9)$ | 70 | 68 | −3,944 | −324,875,984 |

### The rank-one sheaf of the complementary section

Write $F$ for the positive CM hull and $G$ for its surface dual twisted by one. Suppose $F$ has no section. Either-orientation section existence is tested separately. For a full section of $G$ the curve has no hyperplane equation and uses both units of loss by the [double-cover classification](#full-double-fibres-on-x8). Write $\pi:X\to\mathbb P^3$ for the projection. Thus $F=I_{C'/P}(1)$ with $C'=\pi^{-1}C_0$ and $C_0$ one of the nonplanar curves classified there.

For a proper section of $G$ the support $T$ has degree $r-1$. The upper limits on its saturation gain are $2/3,3/2,4/5,0$. In the second case gain one would require three more characteristic units than available. At gain zero the primitive CM quotient hull is $\mathcal O_S(1-b)$ on a hyperplane $S$. There is no CM loss through cost two. The [proper-section extension test](#sheaves-without-an-ordinary-section) requires a missed evaluation of forms of degree $a$. This only occurs on the full double fibre $Z$ over some $p\in\Pi$, where $S=\pi^{-1}\Pi$. The two points, possibly coincident, use up the loss and must lie in $T$. The single functional annihilating constants pairs the fibre algebra perfectly, including at a double branch point. Dualizing gives
$$
 0\longrightarrow\mathcal O_S(1-a)\longrightarrow F
 \longrightarrow I_{Z/T}\longrightarrow0 .
$$

In both cases the section of $G$ specifies an extension
$$
 0\longrightarrow\mathcal O(1-r)\longrightarrow K\longrightarrow F\longrightarrow0.
$$
For the full section $K=\pi^* I_{C_0}(1)$. For the proper one pull the preceding sequence back from $I_{Z/T}$ to $I_Z$. Its class cannot vanish, since a lift from $I_Z$ to $F$ would extend to a section by depth. The single nonzero class up to scale is pulled back from
$$
 0\longrightarrow\mathcal O_\Pi(1-a)\longrightarrow K_0
 \longrightarrow I_p\longrightarrow0
 \qquad\text{on }\mathbb P^3 .
$$
Indeed the ordinary Ext group is one-dimensional by the point sequence and vanishing of the first and second cohomology on the plane in these twists. Pullback is injective by the unit summand of the cover. The group on $X$ has dimension one by the evaluation defect above. This also shows that $K$ has no section. The image of $\mathcal O(1-r)$ in $I_Z$ is the equation of $T$, and every lift of a nonzero such equation is allowed, subject to stability as checked below.

### Resolutions at the proper boundary

Both forms of $K_0$ have the following resolutions on ordinary projective space.
$$
\begin{array}{ll}
 a=2:&0\to\mathcal O(-3)\to\mathcal O(-2)^4\to\mathcal O(-1)^4\to K_0\to0,\\
 a=3:&0\to\mathcal O(-2)^2\to\mathcal O(-1)^3\to K_0\to0.
\end{array}
$$
In the proper case take variables $h,x,y,t$ with $\Pi=(h)$ and $p=(h,x,y)$. Lift the three ideal generators to $H,X',Y'$ and denote the plane generator by $v$. The relations are
$$
 hX'-xH,\quad hY'-yH,\quad yX'-xY'-t^{3-a}v,\quad hv .
$$
They give the nonsplit extension since the coefficient in the third relation is a unit at the point. For $a=3$ eliminate $v$ and its last relation. For $a=2$ the unique relation between the four has entries $-y,x,h,t$ up to signs, spanning all four variables. The presentations are exact by the ordinary Koszul relations and the single plane relation. They have depth at least two at closed points, also after finite flat pullback.

For a skew pair use the product of the two linear ideals. On a ribbon write the ideal as $(x^2,xy,y^2,xB-yA)$ with $x,y,A,B$ independent. There are the two relations of the square and the two obtained by multiplying the last generator by $x,y$. The last relation between them again has all four independent entries. Exactness follows also by first taking the square ideal and adjoining the last generator, whose annihilator modulo the square is $(x,y)$. For a cubic use its three minors as above.

In each case the sheaf on ordinary space is simple. At the proper limit the plane torsion is intrinsic, the two factors are simple with no cross Hom, and the extension equates the scalars. The groups $H^{>0}(K_0(j))$ vanish for $j=1,2,3$ by the resolutions. For $a=2$ the map $H^0(K_0(2))^4\to H^0(K_0(3))$ is onto because the relation entries span all variables and the generators have degree one. Consequently $\operatorname{Ext}^2(K_0,K_0)=0$ in both cases. The tangent dimensions from $1-\chi(K_0,K_0)$ are eight and twelve. There are no extra first-order directions on $X$. By projection the extra group is $\operatorname{Ext}^1(K_0,K_0(-4))$, dual to the vanishing second Ext. Thus pullback of the smooth ordinary germ is the full smooth germ, by the tangent-space isomorphism and formal smoothness of the source.

The same resolutions on $X$ give $h^0(K(r-1))=W$ with no higher cohomology. For $a=2,r=3$ the two top cohomology groups cancel by the four independent variables. By CY duality and the sequence with quotient $F$, the extension class is unique up to scale and $\operatorname{Ext}^2(F,\mathcal O(1-r))=0$. Hence it lifts with $F$, and the quotient chart really is smooth of dimension $4a+W-1$ even on the proper locus. In particular the germ has the full dimension at every proper section. The allowed maps to $K$ in this locus have projective Euler number $W-B$, where $B=m_b-m_{b-1}$ counts the maps into the plane torsion. This is $m_{r-1}-\tau$, with $\tau=1$ for $r<5$ and two otherwise.

### The stability checks

For a full nonplanar section, removal of any hyperplane from $C'$ leaves at least two curve degrees. Indeed its equation is pulled back from ordinary space, where the residual is nonempty in dimension one by purity. This exceeds each saturation limit. For a proper presentation the kernel has slope $1-2a$ in degree units, below $\mu=-r+d/r$ except at $r=d=6$. There its characteristic ten is less than $68/6$. As in the graph test, an image on $T$ of degree at most $r-2$ has slope at most $-r$. A subsheaf disjoint from the kernel with image of degree $r-1$ must lose at least one curve degree by depth. Indeed an ideal missing only points would give an ordinary section.

At $(r,d)=(4,2)$ even a loss of one must be excluded. Such a subsheaf would split the extension over the preimage ideal $I_Y\subset I_Z$ on $X$, where $Y$ has a degree-one curve part and possibly finite torsion. The degree-one part is a graph, meeting a vertical fibre in length at most one. Thus $H^0(\mathcal O_Y(3))\to H^0(\mathcal O_Z(3))$ is onto. The finite torsion supplies the kernel of restriction to the intersection with the graph, and ambient ordinary forms supply the remaining value. Applying the hypersurface resolution of $S$ gives a surjection on $\operatorname{Ext}^1(\mathcal O_S(-2),-)$ from $\mathcal O_Y$ to $\mathcal O_Z$. Its dual injects the obstruction class into $\operatorname{Ext}^2(\mathcal O_Y,\mathcal O_S(-2))$. Hence the class over $I_Y$ could not split.

For the ordinary section at middle slope $r=d=6$, a proper degree-five section would have characteristic at least $60-2$ on that part, too large for stability. For a full section, on a subsupport of degree $t$ the slope is at most $t-2r+d/t$. Equality with the target requires $t=1$ and the whole low curve in that hyperplane. Its maximum subsheaf is then $\mathcal O_S(1-r+b)$, by restriction of the ideal to the hyperplane and duality. Its characteristic is ten, again strictly below the required constant term. This is why the positive chart is used at this middle slope.

### The high and low singular families

The low ground curve is $(H,f)$ of degrees $1,b$ and the support is
$$
 P=HU+fT_a .
$$
Here $T_a$ denotes a form of degree $a$. The only other low CM cases occur for $b=2,3$ at loss two. Their restrictions in degrees $r,r-4$ are onto, using $r-4\ge1$ and the resolutions of the projected curves. There are no marks left in these cases. Write $l$ for the ground dimension and $n=l+V_d-1$. Use the actual low factor from rank ten. We now determine the changes to its usual support multiplier.

For $b=1$ use the conjugate ideal presentation, valid at strict slope. At a quotient of the pencil ideal on a cyclic pair both linear generators have multiples of degree $a$. Off the full vertical locus they separate the pair. On a vertical pair a missed value requires the two images to have constant projective ratio, by generation of the two-dimensional fibre algebra. Choose the distinguished $H$ killing the quotient and normalize the image of $f$ to one. In a neighbourhood write the image of $H$ as $\alpha$. The equations in the pair algebra are
$$
 H=\alpha f,\qquad T_a+\alpha U=0 .
$$
The first eliminates the plane value and one normal difference. The constant part of $\alpha$ can equivalently be absorbed by changing the distinguished generator. The second equation eliminates a scalar value of $T_a$. Its remaining component pairs the two differences in the plane with the two plane derivatives of $T_a$, and the nonconstant coefficient of $\alpha$ with the value of $U$. In writing that value use the representative of $T_a$ whose normal derivative is zero at the projected point, adjusting $U$ correspondingly. This gives transverse rank six. The independent coordinates can be taken from actual variations of the ordinary forms, including the two first derivatives in the plane. At a split quotient the two images are independent and the two linear forms and the two high coefficients vary independently at the point. Thus there is no split defect. In Euler number the extra value occurs $6(2+2\cdot2)=36$ times, from a pencil and a point off or on its line.

For $b=2,3$ use the positive chart. A cyclic quotient with images $\alpha,\beta$ of the ambient unit and the second generator of $D_C$ must satisfy
$$
 T_a\alpha+H\beta=0,\qquad U\alpha-f\beta=0 .
$$
Off a vertical pair all four entries separate the pair. At a split quotient they give four independent point conditions. At a vertical pair first take $\alpha$ invertible and normalize it to one. The second equation evaluates freely since $r-1\ge4$. For the first equation the only loss in support values is at $H(p)=0$. This gives one extra value per choice of projected point, plane through it and low form modulo the plane, or $12B$ in Euler number. This statement remains true at $f(p)=0$. In the support and lift count the kernel in the $\beta$ variables is then retained, and the rank of the support equation before projecting away $\beta$ still drops by exactly one.

At a singular point $\beta$ is constant, since varying $H(p)$ supplies the nonconstant component otherwise. Lift the plane form $T_a$ with normal derivative zero at $p$ and adjust $U$ and $\beta$. In this convention the constant part of $\beta$ vanishes at singularity. After eliminating the scalar value, the remaining equation pairs the three projected differences with the three derivatives of $T_a+H\beta$ and pairs $H(p)$ with the nonconstant part of $\beta$. The third derivative is supplied by the constant part of $\beta$. Thus the rank is eight. In both calculations the singular conditions on the support are a singular plane form and $U|_Z=0$ in the indicated lift. These calculations are valid on the branch by the cyclic coordinates of the [full-fibre argument](#full-double-fibres-on-x8).

If $\alpha$ is a nonzero nonunit, normalize $\beta$ to one. Constants and $\alpha$ span the fibre algebra, so the two pairs of entries already give all values. At $\alpha=0$ only the low defect remains. The [low calculation](#full-double-fibres-on-x8) applies with $f$ as plane form. In particular $U$ supplies both paired values and the high defect is disjoint from this singular family. The support lifts in the low smoothing because the two missing values on the embedded fibre are supplied by the multiples of $H$. This also explains the use of the low calculation without correction at $b=1$, where two independent linear equations have independent derivatives.

Finally the high singular family is irreducible, with dimension
$$
 m=3+2+(B-1)+(V_d-1-3-\tau)
   =n+5-2(2+\tau)=4a+W-2 .
$$
Over a general member the fibre $Z$ is disjoint from the low curve. Use the ordinary deformations of a singular plane conic or cubic given above, now applied to $(H\mathfrak m_p,T_a)$. After pullback the embedded quotient is supported on $Z$. The support belongs to the limiting ideal since $U|_Z=0$. All such supports lift. When $b>1$ the two values are independent. When $b=1$ the whole support is ordinary and the ordinary embedded point imposes just one additional condition. In the latter case one can lift entirely in ordinary space.

Taking the quotient of the twisted ideal by the lifted support specializes to the marked ordinary sheaf. Indeed replacing the embedded ideal by $(H,T_a)$ gives the ordinary $D_C$ by the two-generator presentation, and the smaller ideal loses its generator $H$ over $Z$. At $b=1$ take the relative dual as in the [matrix limit](#a-limit-of-nonzero-determinants). This puts the high singular family in the closure of a CM component of dimension $m+1$. The one-reverse calculation therefore gives the regular sign throughout. Both off-plane families have the same sign as the corresponding marked calculation. The high excess $12B$ together with the proper $12(W-B)$ restores $12W$. Adding the remaining $3W$ or $46W$ and applying the sign gives the corrections in the table. [verify.py](verify.py) recovers them by transport from rank ten and by the dimension of this singular family.

## Degree five on the double octic, flags J and G

This gives the low factor at ranks 6–10. Rank six also uses the [complementary graph matrix](#first-complementary-graph-matrices-flag-g). For this calculation it is helpful to use the conjugate ideal $I_{W/P}$, including for the collisions of the two marks. Let $R$ be a graph over the ordinary line $\ell$ and $R'$ its conjugate. Write $V=V_5$ and $n=6+V-1$. [octic_five.py](octic_five.py) checks the dimensional equalities and two local polynomial calculations below. The geometric arguments are separate from these finite checks.

### Classification by the ordinary projection

In the double-cover filtration let the degrees be $5-q,q$. The ordinary plane bounds give $5,5,7$ for $g-1$ when $q=0,1,2$ respectively. The required values are $7,6,5$. For $q<2$ equality at loss two forces the first piece to be planar and so gives an ordinary hyperplane on the whole curve. For $q=2$ let $Z$ be the pure part of the second ordinary scheme, of degree two. Then $Y=\pi^{-1} Z$ is contained in the curve. Indeed for any relation $u+zv$ in a local double-cover frame the coefficient $v$ vanishes on $Z$. Multiplying by the covering coordinate shows that $u$ vanishes there too. The residual quotient of $I_Y$ is pure of degree one, hence a line bundle on $R$. For $p_0=p_a(Z)-1$ its twist is $2p_0+8-(g-1)-1$.

If $Z$ is a plane conic the twists are $-2,-1,0$. This recovers the ground ideal $(H)+fI_R$ with $H$ a plane through $\ell$, the first-loss nonplanar ideal $(Q)+H I_R$ with $Q$ a quadric through $\ell$, and the coprime linear and quadratic pair of the [graph quadric calculation](#classification-at-the-second-loss). These have curve dimensions six, seven and eight. The restriction and lifting proofs there work with ordinary forms on the graph. In particular at the second loss the products of the linear value with the ambient linear forms, together with the quadratic value, span all quadratic values. Planar CM terms and their primitive cohomology use the [graph pencil argument](#cm-curves-and-their-deformations) with one additional twist, as for the other two graph quadrics.

The remaining $Z$ is a skew pair or a ribbon. A ribbon on a line with conormal quotient $\mathcal O(t)$ has $t\ge0$ in the nonplanar case, $p_0=-t-2$, and generators of degrees at most $t+2$. Indeed take the square of the line ideal and the relation between the two generating forms of degree $t+1$. The required residual twist is at most $-2t-2$. Thus only $t=0$ at loss two works, or a skew pair at the same loss. The quotient is $\mathcal O_R(-2)$.

### The two-line residual and its deformations

Here is a chart including the ribbon and the case where its underlying line is exactly $\ell$. Write $A,B,x,y$ for an ordinary linear frame. The two-line ideal has generators
$$
 P=x^2-\delta A^2,\quad Q=xy-\delta AB,\quad U=y^2-\delta B^2,\quad L=xB-yA .
$$
It is the family $x=tA,\ y=tB,\ t^2=\delta$ over the line with coordinates $A,B$. This notation uses the image in ordinary space, with $t$ a scalar in a length-two algebra. Varying the frame and $\delta$ covers the smooth eight-dimensional family of such embedded curves. At the ribbon the line and projective isomorphism give seven orbit directions, and variation of $\delta$ is independent since the variation of $x^2$ is nonzero on the reduced line. At a skew pair ordinary changes of frame are already transitive.

A quotient to $\mathcal O_R(-2)$ is given by four constants, up to scale, on these generators. Arrange for the last one to be nonzero. For example $B\mapsto B+x,\ y\mapsto y+\delta A$ changes $L$ to $L+P$. The same operations after changing the basis $A,B$ give the squares in every direction. If all such changes preserved zero value the quotient would be zero. Normalize the constants to $(a,b,c,1)$. The relations on $\ell$ give
$$
 x=Ba-Ab,\qquad y=Bb-Ac,\qquad \delta=b^2-ac .
$$
Indeed the first two identities force $A,B$ to be a basis on $\ell$, and the further relations $ya-xb=\delta A$, $yb-xc=\delta B$ give the last identity. These four linear syzygies generate the relations by the two-line resolution above. Conversely the substitutions give $(P,Q,U)=L(a,b,c)$ there. Thus the quotient chart has dimension $8+3-5=6$ and is smooth, even when $a=b=c=0$.

For clarity, the description also captures infinitesimal deformations of the whole CM curve $C$. Its sequence has kernel $\mathcal O_R(-2)$ and quotient $\mathcal O_Y$ on structure sheaves. Restriction in degrees one and two is onto, using the four independent linear values on $Z$ and the nonzero map on quadrics. By duality the two generators of $H^0(\omega_C(-2))$ and their four independent linear multiples in $H^0(\omega_C(-1))$ lift. On the fibre these spaces come from $\omega_Y(-2)=\mathcal O_Y$, since the residual dual adds no such sections. Choose $A,B$ independent on every line in question. Projection by this pencil is finite flat on the curves. The two generators and their two multiples by the covering coordinate give a rank-four subbundle after projection, since on the fibre the quotient is the line bundle from $R$. The lifted four linear relations express $x,y$ on the first two generators by matrices of linear forms in $A,B$. These matrices commute by independence after projection.

Subtract half the traces. For the two traceless matrices $A P_1+B Q_1$, $A R_1+B S_1$ the reductions of $P_1,S_1$ are the same nonscalar matrix of multiplication by $t$, and $Q_1,R_1$ reduce to zero. A commuting traceless matrix is a scalar multiple of a given cyclic traceless matrix, also over a local Artin ring, by using a cyclic vector. Comparing square coefficients gives $R_1=rP_1$ and $Q_1=qS_1$. The mixed coefficient gives $(1-qr)[P_1,S_1]=0$. Thus after linear coordinate changes these are multiplication by the same $t$ times two independent forms, with $t^2=\delta$ by the characteristic polynomial. The rank-four subbundle is preserved by the covering coordinate as well, since its square is an ordinary polynomial. This recovers $Y$ over the deformation base. The annihilator of the submodule contains the ideal of the deformed $C$, so $Y\subset C$. The residual is flat with fibre $\mathcal O_R(-2)$, hence remains such a line bundle by graph rigidity and $H^1(\mathcal O_R)=0$. This proves the claimed smooth germ. Higher ordinary restrictions are onto using the same generators, and for the covering-coordinate summand the required degree is $r-4\ge2$.

For skew lines the quotient relations say precisely that $\ell$ meets both lines. The two contact points on $\ell$ must be distinct and so must the two planes spanned with $\ell$. Conversely these choices and the two affine choices of line in each plane give the ordered configurations, with a unique projective quotient. The Euler number after forgetting order is $2\cdot2/2=2$. For a doubled line the same equations at $\delta=0$ require either the line itself or intersection in one point with matching conormal direction. In the first case all projective isomorphisms occur. In the second one point of the projective isomorphism is prescribed. Both fibres have Euler number zero. The chart therefore adds two per graph with even dimension.

### The conjugate ideal chart

At ranks 7–10 the support equations evaluate independently on the low marked ideals. At rank 6 we separate the missed pair. At the ground curve the generators are $H$ and $f$ times the two ordinary line equations and the weight-four graph equation. Off a vertical pair even the degree-three ordinary generators have separating multiples, and the graph generator has weight six. If the weight-six generator alone could cause a miss at $r=6$, the other three would have to vanish in the cyclic quotient. The graph generator would be a unit there, forcing both linear equations and the conjugate graph equation to vanish on the pair. The last three equations cut out $R'$, which does have such pairs of distinct projections or tangents. **At rank six this is exactly the complementary canonical pair**, treated by the graph matrix calculation. For the ordinary factor use the independent values as in rank ten. At $r\ge7$ a nonvertical pair is separated. A vertical missed quotient would have all the generator images proportional over constants to one unit, since the low-degree multiples include constants. Multiplication by the nonconstant graph equation in the relations forces both ordinary line generators to map to zero. The conjugate graph equation would then vanish on the whole fibre, an impossibility. A split quotient evaluates by the generators themselves. At the first loss $H I_R+(Q)$ is generated through degree five and there is only one mark.

We use the square presentation of the conjugate surface ideal. After allowing the high equation to move, its remaining relations are those of a quotient of the ambient curve ideal $I_C$. The local Euler count agrees with the finite-modification formula through length two for an elementary reason. If a minimal presentation of $I_C$ has $h+1$ generators and $h$ relations then the canonical module has the transpose presentation. At length one the difference of the fibre Euler numbers is one. At length two the split difference is $\binom{h+1}2-\binom h2=h$. At a fixed tangent the cyclic difference is one by the difference of the two kernel dimensions of the transposed linear matrices, since higher entries of a lift give affine fibres. Integrating over the tangent plane adds three. This is precisely convolution by the point series with local coefficients $1,1,3$. Distinct points multiply. The sign still needs the following check on the actual sheaf germs.

### One mark on the moved curve

Use a frame $y,z$ for the graph ideal, $Q=P y+B z$. The ideal $(Q)+H I_R$ with images $\alpha,\beta,\gamma$ on the three generators imposes
$$
 y\gamma=z\beta,\qquad H\alpha=P\beta+B\gamma .
$$
With $\alpha=1$ the second equation uses the variation of $H$. A singularity occurs at $y=z=\beta=\gamma=0$, leaving the ordinary four-variable pairing. Its smoothing is the coprime linear and quadratic pair of the other graph quadric calculation. For the other charts the extra base locus matters. Away from the projected line the quadrics vary their value. At unramified points of $R$ they vary both normal coefficients. Near a simple contact choose ordinary normal coordinates $x,y$ to $\ell$, with
$$
 z z'=a x+b y,\qquad z=\eta-\rho,\quad z'=\eta+\rho ,
$$
where $\eta$ is the covering coordinate, $\rho$ its value along the graph and $a$ is a unit. The quadric is $Q=xP_1+yP_2$. With $\gamma=1$, eliminate $y=z\beta$. The remaining equation is
$$
 H\alpha=\beta(P_2-bP_1/a)+z'P_1/a .
$$
In the other chart the coefficient of $P_2$ is a unit. Thus a further miss requires the conjugate graph, $\alpha=\beta=H=P_1=P_2=0$. The same form holds off the contacts on the conjugate graph, using two ordinary normal coordinates there. The entries $P_1,P_2$ vary independently at such a point, including modulo $HI_R(1)$, and $z'$ gives a coordinate after the elimination by simple contact. Hence the rank is six.

At a general member of this singular family the plane $H$ cuts $\ell$ transversely at the projected mark and $Q|_H$ consists of two distinct lines through it. Move the two lines to skew lines meeting $\ell$ at nearby distinct points, keeping their limiting directions. Their limiting product ideal is $(H\mathfrak m_p,Q)$, since the four products give the quadratic plane curve and $H$ times the point ideal. For example in coordinates for which the two ideals are $(x,H)$ and $(y,H)$, take $(x,H)$ and $(y,H-\epsilon t)$ with $t(p)\ne0$, choosing $x,y$ vanishing on $\ell$. Intersect the pullback with $I_R$. This leaves just the one embedded value at the conjugate lift. Indeed $Q$ already vanishes on $R$ and $H$ restricts to a nonzero equation on it. The resulting ideal gives the flat limit by the Hilbert polynomial. This is the smoothing by the six-dimensional family above.

With high supports the first-loss dimension is $7+V-2=n$. With one mark a missed equation has singular dimension $n+3-h$ at transverse rank $h$. The two smoothings have dimensions $n,n-2$ respectively at $h=4,6$, exactly one greater. The [single reverse direction](#the-intersection-with-the-marked-family) gives the regular sign in both cases.

### Two marks on the ground curve away from a full fibre

Now use the same three-generator equations with the roles of the forms exchanged. Thus $H=P y+B z$ goes through the graph and $f$ is the moving quadric. The equations are
$$
 y\gamma=z\beta,\qquad f\alpha=P\beta+B\gamma .
$$
When $\alpha$ generates the marked algebra and the scheme is nonvertical, varying $f$ supplies both values of the last equation. One may use the redundant lift of $f$ modulo $H$, changing the quotient coordinates accordingly. The remaining pairing $y\gamma-z\beta$ has exactly the cyclic charts of the [two marks on a graph pencil](#the-point-equations-and-the-single-reverse-direction). A single missed value has the four-variable pairing, also at a collision with one nonzero first-order entry by the same centered algebra calculation. When all four entries vanish on the pair, it lies on $R$. At a double point its free coordinate along $R$ gives the cyclic frame and the eight coefficients of the four entries are independent. Thus the [two-reverse reduction](#a-cyclic-double-point-with-two-missed-values) applies. For separated canonical marks the two crossed terms are removed by the corresponding two-point argument there.

For the required smoothings of the negative ideal chart use $H_\epsilon=H+\epsilon A$ in the complete intersection $(H_\epsilon,f)$, with $A|_R$ coprime to $f|_R$. The kernel of restriction to $R$ specializes to the ground ideal with the two values on $H$ missing over $(f|_R=0)$. For one missed value the first-loss ideals give the same one-mark degeneration as in the graph calculation. More explicitly, on the general flag with $f|_R=l_1l_2$ choose $L_i$ lifting these linear factors. For a varying plane $H_\epsilon$ with $H_\epsilon|_R=\epsilon l_1$ use the quadric $H_\epsilon L_2-\epsilon f$ through $R$ and the ideal $H_\epsilon I_R$ with this quadric. Its limit is $(H I_R,H L_2,f I_R)$, losing the value on $H$ at $l_2=0$. A second general regular mark can be carried along. In all these limits the high equations lift by the preceding evaluation test.

When $\beta,\gamma$ generate, their ratio lifts the scheme to the blowup of $X$ along $R$ with isomorphic projection onto the marked scheme. The second equation there is the strict plane equation with right side $f\alpha$ in a local frame. If $\alpha$ vanishes we need the incidence of the strict planes through the projected line. The two defining sections cut the smooth proper transform of $R'$ transversely, by the simple contacts. Over a contact there is at most one singular plane on the original threefold, and its general local quadratic equation on the surface is an ordinary node. In fact for the singular choice take $x=H$ and $b(0)=0$ in the displayed covering equation. The terms of $b$ linear along and transverse to the projected line vary freely, and the zero of $\rho$ is simple. Thus the quadratic part is nondegenerate for a general marked octic. Blowing up the graph resolves this surface node, as is also seen by substituting $y=z\beta$ or $z=y\gamma$. Away from the fixed locus there is at most one singular point of a member, again a node, and the plane parameter gives its smoothing. To see the genericity statements, keep the branch polynomial fixed on $\ell$. Off the line its remaining coefficients give arbitrary second jets at one point and arbitrary first jets at two points. A singular plane branch curve at a specified point imposes three conditions, while the point and plane together have dimension three. A further Hessian condition or a second singularity is excluded. On the line the four simple contacts admit independent normal jets of the orders just used.

At an ordinary surface node the plane parameter supplies the value and the Hessian applied to any nonzero tangent supplies the missing derivative. This proves transversality for one or two points on this strict-plane chart. A nonzero nilpotent $\alpha$ supplies the first-order value by varying $f$ when needed. For distinct points with just one canonical mark the other chart uses its own plane motion or point displacement and the independent quadratic evaluations. These arguments use actual motions of the lifted marks and generator ratios, with the cyclic projection condition open.

At a split pair, if $\beta,\gamma$ are independent, the two normal translations suffice for the first relation. The second uses either $f\ne0$ or the two coefficients of a singular plane. In the latter case the plane parameter and motion along $R$ vary them independently. Otherwise $\alpha$ and one normal generator are independent. Normalize the latter to the first vector and $\alpha$ to the second. The first component of the first relation, and both components of the second, use one normal motion, the value of $f$, and the normal ratio or a variation of the plane coefficient. At a singular plane the ratio of the two normals on $R$ and the simple contact supply the last direction. The remaining relation has the [split form](#the-split-length-two-module) with a **nonzero** gradient vector, the differential of a normal coordinate minus a multiple of the other. The unused normal motion gives its paired value $D$. Thus the constant-vector split argument applies. The conjugate presentation avoids any first-jet condition on a quadratic in the covering direction.

### The full fibre at the graph

This is where separation by quadrics alone is insufficient. Off the projected line the ideal is simply $(H,f)$. With the image of $H$ a unit use the vertical calculation for a plane conic. The missed equation pairs the two plane differences with two plane derivatives and the two entries of the ratio with the two values of $H$. Its rank is eight. In the other chart the linear form supplies the differences. Over the line at two distinct lifts, if the image of $H$ at one lift fails to be a unit, the point equations just checked give all required derivatives except an ordinary single canonical miss. Indeed on the conjugate lift a nonzero normal generator uses the motion transverse to the plane. On $R$ the plane has nonzero normal derivative at an unramified point. At most one value of the moving quadric is then required.

At a branch double point, continue to use ordinary normals $x=H,y$, and $z,z'$ as above. Write $1,\beta,\gamma$ for the values of $H,fy,fz$ when the first is a unit. If instead its value $\alpha$ is a nonunit then $\gamma$ must be a unit, by the relation $y\gamma=z\beta$ on the vertical algebra. Normalize $\gamma=1$. If $a$ is a unit eliminate $y=z\beta$ and use $a f\alpha+b\beta=z'$. Either $a f$ or $b$ must have nonzero value, since otherwise the first-order coefficient of $z'$ cannot be matched. This gives both entries. If $b$ is a unit use $x=zf\alpha$ and solve for $\beta$ by the same relation. The normal derivative in the first equation is a unit. This treats that chart.

For the unit case use the algebra with basis $1,z$ and $z^2=u+vz$, also near the two distinct lifts. Use coordinates $X=x+jz$, $Y=y+lz$ for the two ordinary normals in the algebra, and write the ordinary coordinate along $\ell$ as $t+t_1z$. Here $x,y$ denote constant entries. These six ordinary entries are local coordinates on the Hilbert scheme of pairs, by solving the covering equation for $u,v$ near the fibre. Write $Z'=z'$ and $A,B$ for the two coefficients in $zZ'=AX+BY$. Scale $Z',A,B$ by a common scalar unit to normalize the linear coefficient of $Z'$ minus $jA_1+lB_1$ to one. This scalar is a unit at the fibre. Set
$$
 A=a+h z,\quad B=b+k z,\quad
 u=ax+by,\quad Z'=aj+bl+hx+ky-v+(1+hj+kl)z .
$$
Let $G=\gamma_1$, $c=\beta_1-l G$, $D=f_1-jG$. The four necessary relations are
$$
 Y\gamma=z\beta,\qquad X\gamma=zf,\qquad X\beta=Yf,\qquad Af+B\beta=Z'\gamma .
$$
They suffice because locally the graph ideal is generated by two of the three entries with the displayed relation. This also covers the unramified pair, using the ideal generated by $X,Y,z$ with its ordinary Koszul relations and the covering equation. In the latter case the pair splits analytically into its two lifts, and the same four relations present the quotient on each. Their linear coefficients first give
$$
 r_0=aD+bc,\qquad
 \gamma=r_0+Gz,\quad\beta=YG+l r_0+(z-v)c,\quad
 f=XG+j r_0+(z-v)D .
$$
Use the scalar equation for $f$ to eliminate its constant term. After substitution the four differences of left and right sides are respectively
$$
 -a q,\quad b q,\quad (z-v+aj+bl)q,\quad (ak-hb)q,\qquad q=xc-yD .
$$
These are polynomial identities in twelve variables, verified coefficient by coefficient by `vertical_chart`. In particular no division by a ramification parameter, a normal derivative of the plane, or the discriminant of the pair is used.

Take $f$ in the plane variables $t,y$. Its linear entry has form $t_1 A'+lB'$ where $A',B'$ vary independently by the ordinary linear terms of the quadric. Hence the remaining equation is
$$
 q=xc-yR_0,\qquad R_0=t_1 A'+lB'-jG .
$$
Use redundant coefficients before passing to projective coordinates. At a singular point with all six entries of $R_0$ zero the indicated derivatives are still independent on a projective chart since the nonzero form has zero first jet there. At a regular point of $R_0=0$ it suffices to use $R_0$ as one coordinate. The same computation is valid if the varying normal frame depends on the plane parameter.

The singular ideal of $q$ is the intersection of two reduced ideals,
$$
 (x,c,y,R_0)\ \cap\ (x,c,\partial R_0)
       =(x,c,R_0,y\,\partial R_0).
$$
The first component generically has one canonical and one free mark. It has the one-mark smoothing above. The second generically has a singular plane conic with its singularity off $\ell$, marked over the entire fibre. Its smoothing is by the two-line residual. Move the two lines of that conic to skew lines while keeping their distinct intersections with $\ell$. The limit adds precisely the value of the plane equation at the two lifts of the node. Intersection with $I_R$ near the two other, distinct, intersections preserves the ordinary union there. Thus the general member has a CM smoothing of dimension $n-2$. This works also for the rank-eight pairing off the projected line described at the start of this section.

At the intersection use the same formal reduction as for the cyclic double point. There is one reverse variable $\lambda$. At a general point of each component the pairing has rank four or eight, respectively. The dimensions after smoothing are $n+2$ and $n-2$, one more than the respective singular dimensions $n+5-4$ and $n+5-8$. Thus at order $j\ge2$ in $\lambda$ the remaining coefficient in the potential vanishes generically on both components by transverse elimination. On the first component the smoothed sheaf still has its other mark, with the original canonical one removed. The local separation of the two marks identifies this direction with the single reverse variable. On the second component both marks disappear. The displayed ideal equality now gives membership in the gradient ideal everywhere. Changing the forward coordinates at order $j-1$ removes this term. The limiting formal potential is $\lambda q$. Opposite circle weights in each bilinear pair of $R_0$ and in $x,c$ leave zero potential on the fixed locus, giving the regular sign as above.

### Degree-five total

The ground signed excess in the low factor is $2e+14$ per graph. The three terms before summation are $12$, $2(e+4-4)-4+4$ and $4-2$, from the primitive unit image of lengths zero, one and two. The last is the full fibre off the projected line. The first loss contributes $10e+32$ as in the [residual graph integral](#a-residual-graph), including the four drops of normal rank. The two CM families at loss two add two each. Thus the excess in $B_2$ is
$$
 (12e+50)N=-103\,323\,008.
$$
The five numerical values are unchanged. The grades at ranks $6,7,8,9,10$ are respectively $11,13,15,18,20$. The matrix correction at rank six is separate. This argument alone does not give the degree-five middle coefficient at rank five.

## Complementary pencils in rank three, flag G

Use $(k,d,D)=(5,7,8),(3,4,5)$ with $D=3k-d=k+a$. These cases have $a=3,2$ respectively. The section tests are the [quintic evaluation](#evaluation-in-the-two-orientations-on-x5-and-x6) and the sextic plane projection. Denote $m_1$ by $s$, $m_1+P(d)-d$ by $L$, and $V_D-2$ by $W$. The function `complementary_pencil` in [pencil.py](pencil.py) compares independent counts of the additional contribution.

| Model | $(r,d,j)$ | $(L,V_d,W)$ | Ordinary part | Additional part | $\overline\Omega$ |
|---|---|---|---:|---:|---:|
| X5 | $(3,7,8)$ | $(4,20,17)$ | 27,680,665,320,000 | −151,700,020,625 | 27,528,965,299,375 |
| X6 | $(3,4,5)$ | $(3,15,12)$ | 86,893,193,556 | −1,202,413,248 | 85,690,780,308 |

### Two generated sections and a linear relation

Again suppose the ordinary CM hull $F$ has no section. Its surface dual twisted by one has either a full section or a section on a quadric. The saturation allowance on the latter is $1/3$. For a full section use the [generated pencil classification](#the-pencil-and-its-quotient) in degree $D$. This uses the entire loss and gives a generated pure sheaf $A$ of curve degree $a$, characteristic two and two independent sections. Let
$$
 M_A=\ker[H^0(A)\otimes\mathcal O_X\to A].
$$
The linear relation on the two generators specifies a map $\mathcal O(-1)\to M_A$, with quotient $K$. For independent linear entries this is just the twisted ideal of the curve classified there. Its presentation is the pullback of the Koszul sequence of the pencil. The surface equation is a map $\mathcal O(-2)\to K$ with quotient $F$.

At a proper section, the primitive CM tests of the same classification leave only a single canonical value on a rational residual $R$ at cost one or a canonical pair on the elliptic residual $E$ at cost zero. At cost two the first cohomology vanishes. The two-line primitive in the quintic cost-one case is generated in degree two. Write $B=R,E$ in the two defective cases, and $Z\subset B$ for the missed divisor, of length one or two. The [pullback calculation](#sheaves-without-an-ordinary-section) gives
$$
 0\to I_{B/S}\to F\to I_{Z/T}\to0 ,
$$
for $S$ a hyperplane through $B$ and $T$ a quadric through $Z$. Here $H^1(I_{B/S})=0$ by connectedness and the unit sequence, and the extension over $I_Z$ is unique and nonzero up to scale. Take $A=\mathcal O_B(Z)$ with generating sections $u,v$ and $u$ cutting $Z$. If $H$ defines $S$, the relation $(H,0)$ in $M_A$ gives exactly this extension. Project to the second entry to see the image $I_Z$ and kernel $I_{B/S}$. The middle term has depth at least two by the local presentation, so it cannot split. Lifting the equation of $T$ now gives the second map as above.

In the full case every removal of a hyperplane leaves at least one degree on the nonplanar curve, enough for stability. In the proper case $I_{B/S}$ has slope $-k/2-a$ strictly below $-3k/2+d/3$, and smaller images on the quadric have slope at most $-3k/2$. A splitting over a subideal missing only points would lift an ordinary section by depth. Thus all the indicated proper cases are stable. For the distinct or repeated targets in the full classification the two linear entries are independent. In the distinct case the two supports span the whole ordinary space. In the repeated case the two entries give the pencil through the graph. No extra proper degeneration for those targets passes the primitive test.

### The two deformation steps

The sheaf $M_A$ determines its two generators by the double dual. Over small extensions the map into the trivial bundle lifts uniquely up to changes of basis since $H^2(M_A)=0$ and $\operatorname{Hom}(M_A,\mathcal O)$ consists of the two projections. This follows by the evaluation sequence and $H^1(A)=0$. Thus the deformation of $M_A$ is that of $A$ with its full space of generators. The rational and distinct or repeated targets are rigid, and the elliptic target has its smooth Picard parameter. In every case except the special sextic line bundle, $H^1(M_A(1))=H^2(M_A(1))=0$ by multiplication of the generators by linear forms. By CY duality, the extension of $K$ by $\mathcal O(-1)$ then lifts uniquely up to scale. Thus the calculation with the linear relation gives the full germ of $K$, modulo the displayed generator changes. For the split or repeated targets this agrees with the independent pencil and target calculation of the corresponding Hilbert germ.

For the second map the same argument applies even at the special bundle. In fact $H^1(K(2))=H^2(K(2))=0$, since quadratic multiplication is onto, and
$$
 h^0(K(2))=2m_2-(2a+2)-s=W .
$$
Hence $F$ determines its extension by $\mathcal O(-2)$ up to scale and the extension lifts. The resulting chart is an open subset in a projective bundle over the germ of $K$. For a proper linear relation it retains $m_2-\ell Z$ choices in Euler number, since the nonzero image in $I_Z(2)$ is required. The complement is accounted for below.

For the special sextic bundle $A=\mathcal O_E(1)$ there are five forward arrows from $\mathcal O(-1)[1]$ to $M_A$ and one reverse. This follows from the same evaluation sequence, now with a one-dimensional cokernel on linear sections. The two objects are simple with no cross maps in degree zero and no negative Ext. The ordinary four-dimensional arrow space consists of two linear entries vanishing on $E$. Use its two-by-two matrix $B_0$ in a basis of the two hyperplanes through $E$. Write $\lambda$ for the extra relation, $\delta$ for the Picard parameter and $t$ for the reverse parameter. As in the [special pencil calculation](#the-special-sextic-pencil), the forward equation is $\delta\lambda$ after changes of frame. The first possible correction to the potential $t\delta\lambda$ is $t^2$ times a quadratic in the forward arrows at $\delta=0$, since the two opposite arrows occur equally often in a cycle.

On $\lambda=\delta=0$ this quadratic is a nonzero constant times $\det B_0$. To see this, for every invertible $B_0$ the sheaf $K$ is the twisted curve ideal of the coincident pencil. Its tangent dimension is five by the explicit calculation above. There are six ambient variables after removing the scale. Since the only possible Hessian term here is $t^2$, its coefficient is nonzero for every invertible matrix. A homogeneous quadratic with this property is proportional to the irreducible determinant. At a proper relation $B_0$ has rank one, so this coefficient is itself a local coordinate, even after including its higher corrections. The potential there reduces to $t\delta\lambda+t^2 w$. Its Milnor Euler number is zero by opposite weights on the first pair and weights one and minus two on $t,w$. The sign is therefore positive, as for the ordinary four-dimensional smooth relation family. At invertible $B_0$ the weight is constant on the projective isomorphisms, whose Euler number is zero. This last distinction matters only on X6.

### The high mark and the generated limit

For the ordinary calculation take the conjugate ideal chart and the low factor at rank ten. The nonplanar low families at loss one evaluate at a single point in degree three. Indeed for a pencil subcurve the ideal contains its products with the ideal of the residual support. The remaining relation on that support is generated by the kernel of the two generating sections with quadratic coefficients. On a rational conic that kernel before twisting is $\mathcal O_{\mathbb P^1}(-1)$, on the separate line components it is the unit, and on the repeated target there is just the product ideal. Quadratic restriction supplies all these entries, including the graph equation on X6. The sextic pencil with a simple graph has the ordinary quadratic lift of the linear syzygy. At loss two the required cubic restriction follows from the same multiplication test, including the basepoint-free conormal pair at the quintic ribbon. For a curve on a plane the complementary primitive vanishing test applies, and the multiples of the plane by quadrics separate every pair.

The remaining cases are residual curves to $B$ in a hyperplane and a quadric $(H,Q)$. Locally take $H,Q$ and the determinant of their coefficients in the two normal coordinates of $B$ as generators of the residual ideal. At a canonical miss the third image is a unit. The two relations solve for the normal displacements. The support at a singularity is $HU+QT$ with $U,T$ of degrees two and one. The canonical evaluations eliminate $\ell Z-1$ values. With images $\alpha,\beta$ of the first two generators, the remaining pairing is $\tau(\alpha U+\beta T)$ on the divisor algebra. Except for the special sextic pair the two high entries evaluate independently. For $c=2-\ell Z$ the singular dimension is
$$
 (\ell Z-1)+(L-c-1)+\ell Z+
 \big(V_d-c-(\ell Z-1)-2\ell Z-1\big).
$$
The corresponding generated family including supports has dimension $2s-(a+2)-c+W-1$, exactly one greater.

For a general member with $Z$ disjoint from the residual curve take sections $u,v$ as above. Write
$$
 M_\epsilon=\ker[\mathcal O^2\xrightarrow{(\epsilon v,u)} A] .
$$
Perturb $H,Q$ so that the columns $(T,H_\epsilon),(-U,Q_\epsilon)$ map to zero. This uses the lifts of $-vT/u$ and $vU/u$ on $B$, possible because both entries vanish on $Z$. The target image on $B$ is locally $(\epsilon,u)$, and the special kernel is $I_Z\oplus I_B$. Before imposing $I_Z$ the special quotient by the columns is the ordinary $D_C$ by linkage. Thus its modification removes exactly the two or one ambient values. The relative dual gives the required conjugate limit at distinct points as in the graph matrix argument. The dimension test gives the ordinary sign on the whole nonspecial singular family.

### The sextic crossing when the last coefficient vanishes

At a vertical pair on the elliptic double cover the degree-one entry $T$ no longer supplies both values. In the [sextic pair calculation](#marked-smoothing) use the ratio $\beta$ of the two primitive generators in the chart of the graph equation. Setting the ambient image $\alpha$ to zero gives the same primitive chart, since the low ideal modulo $H$ is $I_{R_0/S}(2)$ for the complementary graph $R_0$. With the weight-two coordinate as cyclic coordinate, its three evaluation differences generate $(\beta_1,b\delta,b^2)$ where $b$ is the constant part of $\beta$ and $\delta$ is normal to the vertical pencil. The two values of $\alpha$ pair freely with $U$, and $\beta_1$ with a linear coefficient. Consequently the remaining single equation has the form
$$
 q=Q_6+b\delta f+b^2g .
$$
Here $Q_6$ is a nondegenerate form on six variables. Indeed the remaining two linear coefficients in $T$ multiply the last two differences. Terms involving the already paired entries of $\alpha$ or $\beta_1$ are absorbed in their dual variables. Unlike the low calculation, $T$ may vanish modulo $H$, so at $g=0$ we must allow $g$ itself as a free coordinate. At either smooth singular branch the perturbation above applies. On $\delta=0$ use the special bundle with a nonzero skew relation, and on $f=0$ the ordinary elliptic family.

Here is a formal check at the common locus $b=\delta=f=g=0$. After splitting the six variables in the coefficient of the reverse variable $t$, suppose the next term is $t^j P$ in that coefficient, $j\ge1$. The two general smoothings force $P$ to vanish on $b=\delta f=0$. Modulo the gradients $(\delta f+2bg,b\delta,bf,b^2)$ this leaves only $b$ times a series in $g$ and the unused parameters. To test that series work first where $g\ne0$. Eliminate $b$ by its derivative. Up to order $t^j$ the result is
$$
 -(\delta f)^2/(4g)+t^j P(-\delta f/(2g),\delta,f,g,\ldots).
$$
As in the low crossing, the two distinct generated components force this expression to be a unit times the square of a product of two deformed transverse factors. Its coefficient in order $j$ belongs to $(\delta f)(\delta,f)$. Indeed absorb a square root of the unit and normalize the factors to start with $\delta,f$. Since the product has no changes at orders below $j$, the factors can be kept unchanged through those orders by opposite unit changes, using relative primality. The next product coefficient is in $(\delta,f)$. Thus the remaining multiple of $b$ vanishes for general $g$, and hence identically. This proves gradient membership also at $g=0$ and removes the term successively by forward changes. In the final form $t q$, give $b,\delta,f,g$ weights $1,1,-2,-2$, respectively, and use opposite weights for the quadratic pairs. The potential is zero on the fixed locus, yielding the regular sign. This addresses the whole crossing, including supports divisible by $H$.

### Counts for the two pencils

For a rational residual let $n=2s-a-2$. The full linear relations have Euler number $n-2$. The proper and missed contributions are $2(m_2-1)$ and $2(L-1)$, restoring $2W$ with the common sign. The elliptic pair contributes zero in the high test since $\operatorname{Sym}^2 E$ has Euler number zero. On X5 the relation and proper counts are constant over the elliptic Picard variety, so their integrals vanish as well. On X6 the ordinary proper contribution $-4(m_2-2)$ is canceled by $4(m_2-2)$ at the special bundle. The nonzero skew relation adds $W$ per elliptic curve. The split and repeated terms are those of the generated classification. Thus the additional signed terms are $17(5T-6NC)$ on X5 and $-12(-4C+2N^2)$ on X6. The two line counts in the sextic expression include separate contributions from the repeated graph and the elliptic pencil.

## Degree twelve as the complement on X5, flag G

Use $d=5r-12$, $r=3,4$ and loss two. The [degree-twelve calculation](#degree-twelve-on-the-quintic-flag-j) supplies the curve classification and the rank-one tests, including the special ribbons. The section tests are the opposite-orientation projection at rank three and the Chern inequalities at rank four. Write $b=r-2$. In degree units the target slopes are $-13/2,-8$. The saturation limits on the complementary side are $3,3/2$. Starting with gain zero the differences of required and maximal characteristics are $(-2,0,0,2)$ and $(-2,0)$. These checks and the count by remaining entries are in `degree_twelve` in [graph_matrices.py](graph_matrices.py).

### The two possible targets

As before take the ordinary CM hull $F$ to have no section. A full complementary section uses both units of loss, with twisted ideal $I_{C'/P}(1)$. For the conic the matrix target is $I_R\oplus\mathcal O(-1)$. For an ordered pair it is
$$
 0\longrightarrow I_L\longrightarrow A_v
   \longrightarrow I_{L'}(-1)\longrightarrow0 .
$$
For distinct lines this splits. For coincident lines take $v\in H^0(N_{L/X}(1))$. In coordinates $(u,w)$ require $w\in I_L(-1)$ and $u|_L=\partial_v w$. In the two cases let $A$ denote the target. The two columns have form
$$
 E=\mathcal O(-2)\oplus\mathcal O(1-r)
 \longrightarrow A,\qquad
 \begin{pmatrix} Q&U\\ H&F_b\end{pmatrix}.
$$
For the full section the first quotient maps to the twisted ideal by the row $(H,-Q)$. Indeed the degree-twelve ideal recovers those images, and the relation between the two ambient entries is generated by the first column. The second column gives the support.

At positive gain the bound is equality. For gain two the kernel on the original side is $\mathcal O_S(-1)$ and the quotient $I_{R/T}$ for a conic on a quadric. For gain one the kernel is $I_{L'/S}(-1)$ and the quotient $I_{L/T}$. Here $S$ denotes the hyperplane remainder and $T$ the degree-$(r-1)$ support. In these cases use $Q=0$ and, for the pair, $v=0$. Pullback to the ambient ideal splits by the [extension calculation](#a-proper-section-with-positive-saturation-in-rank-four), which uses only the primitive kernel and not the degree of $T$. For the conic use the same positive-twist vanishing as on the sextic.

At zero gain the primitive tests in degree twelve leave exactly three possibilities. The pullback from the quotient on $T$ has a one-dimensional nonsplit class, by the evaluation defect or the exceptional primitive first cohomology. The following descriptions exhaust them.

* For a conic take the missed pair and $H$ through $R$. Write $Q=Hp$ with $p|_R$ cutting the pair. Projection $(u,w)\mapsto u-pw$ has image the ideal of that pair, and kernel after the first column $I_{R/S}(-1)$.
* For two distinct lines take their spanning hyperplane, with a missed point on $L$. Use $Q=Hp$ with $p|_L$ cutting the point. Now $I_L+p I_{L'}$ is its ideal. The kernel is $I_{L\cup L'/S}(-1)$.
* For the minimal ribbon $Y$ take one of its three direction and hyperplane pairs. Use $A_v$ in that nonzero direction, $Q=0$ and $\partial_v H=0$. The projection onto the first entry surjects onto the unit with kernel $I_{Y/S}(-1)$ after imposing the column.

In the first two cases CM depth excludes splitting, and in the last case the middle term has no section. This constructs the required class also for a proper complementary section without a point quotient. The second column then lifts the equation of $T$. All contributions in the no-section case are CM.

### Smooth matrix germs and stability

The target deformation for the conic is trivial. On a pair the displayed filtration lifts uniquely since Hom and first Ext from $I_L$ to $I_{L'}(-1)$ vanish, by line restriction and the negative normal bundle. Both factors are rigid. In the other direction the extension space is zero or the two-dimensional normal space just used, by applying the ideal sequence of $L$. The space of shears from $I_{L'}(-1)$ to $I_L$ has dimensions three and five, respectively. Using two independent scalars and all these shears together with $v$ gives the quotient also at $v=0$.

For either target $\operatorname{Ext}^{0,1,2}(A,E)=0$ and $\operatorname{Ext}^1(E,A)=0$ by duality and ordinary restriction to the small curves. Thus $\operatorname{Ext}^1(F,E)=\operatorname{End}(E)$ via the given sequence and $\operatorname{Ext}^2(F,E)=0$. An extension by $E$ lifts and is unique up to basis, and the columns lift with the target. The target type is intrinsic by taking double duals and the line or conic quotients. In the ordered case its first line ideal is the unique such subobject of that slope, since there is no map to the second factor. Hence these are the actual smooth sheaf germs with the indicated dimension signs, after removing the common scalar.

If $H=0$ the ideal on a quadric has too large a slope. In rank three the two linear entries must be independent. A missing lower entry after column reduction gives the ideal on a quadric with loss one or two, both insufficient. In rank four for the conic require $Q$ nonzero modulo $H I_R(1)$ as the primitive unit twisted by $-1$ would destabilize. For a line pair impose instead
$$
 F_2\ne0 \pmod{H}.
$$
If this fails, removing a multiple of the first column puts $I_{L/T}$ inside $F$. Its slope is $-15/2-1/3>-8$. This also applies at **zero** saturation and for the nonzero normal extension. The first ideal $I_L$ is intrinsic there.

Conversely, in the full case removal of a hyperplane other than $H$ leaves five degrees or more on the complete intersection. Removal of $H$ itself, when allowed for a conic at rank four, leaves two degrees. For proper presentations the primitive kernel is below slope whenever allowed. For example $I_{L'/S}(-1)$ has slope $-17/2$. A subsheaf disjoint from the kernel with image of degree $r-1$ must lose at least five degrees when $F_b$ is nonzero modulo $H$, by the intersection calculation in the [graph stability test](#stability-and-the-matrix-germ). For the possible vanishing conic pivot in rank four use the [second exact sequence](#the-three-pivot-conditions) with the conic in place of the elliptic double cover. The same proof gives a minimum loss of two, since the width in the hyperplane is five. This proves sufficiency of the pivot conditions.

### Restoring the evaluations

The ordinary term again uses the low factor at rank ten. In rank three the low degree-three curve at the ground is the residual plane cubic of a conic, with ideal generated by two linear forms and the cubic. The single mark on a twisted cubic is separated by the quadrics, and the disjoint line and conic have surjective cubic restriction. In rank four use the [degree-eight pencil calculation](#generated-pencil-quotients-at-loss-two-flag-j), which also checks restriction in the nonplanar cases. On the hyperplane the degree-twelve tests leave the conic pair, the mark on one of two skew lines and the exceptional ribbon. In rank three the latter two cannot occur on the ordinary side, since no second linear form vanishes on the two lines or the exceptional ribbon modulo the supporting hyperplane.

At the conic pair the canonical coefficient is constant. The same normal equations and the two free evaluations in each remaining column give the rank-eight pairing. The high singular family has dimension $l+V_d-4$, for ground dimension $l=0,5$. In the [graph matrix degeneration](#a-limit-of-nonzero-determinants) use the linear form cutting the pair on the conic. The quotients needed there lift since restriction to the conic is onto. This gives smoothing dimensions $23,48$ respectively, one larger than the singular dimensions. The projective matrix base and remaining vector rank, in Euler number and dimension respectively, are $(10,18)$ and $(40,38)$. The deleted zero determinants require the lower row to vanish on $R$ with upper row its product by a linear form modulo $I_R$. They have Euler numbers three and thirty per conic, restored by the corresponding pairs.

For distinct lines the first loss on the low side has $I_{L\cup L'/S}(2)$ with four sections. The singular incidence with a canonical point on $L$ has dimension $3+1+46-4=46$, with the ordinary four-variable pairing. Use the same degeneration, lifting the quotients on $L$ by forms through $L'$, possible by skewness. The limiting second ideal is $I_{L\cup L'}(-1)$ and the first $I_p$, since $I_L+p_1 I_{L'}$ is the point ideal when $p_1$ cuts that point on $L$. This gives the required matrix smoothing of dimension 47. The eight extra values, four for each point choice in Euler number, restore the eight deleted determinants. Indeed for a zero determinant the lower entries must also vanish on $L$, giving one spanning hyperplane, four quadrics modulo it and two values of the linear multiplier.

The ribbon case in rank four needs a separate tangent test because the support dimension jumps on the whole primitive stratum. At a root from the [ribbon calculation](#the-ribbon-and-the-hyperplane-boundary) the low module $I_{Y/S}(2)$ has three sections and the high module $D_Y(2)$ has one extra section. All high sections there are ordinary quadrics on $S$. Thus the ordinary sheaf has the displayed two columns with target
$$
 A_0=\mathcal O\oplus I_Y(-1),
$$
where $H,F_2$ vanish on $Y$. This follows by the same linkage sequence as in the marked limit, here without any finite loss. Its germ has dimension 47. The following verifies that claim without inferring the weight from the jump stratum.

The target has two tangent directions, the ribbon direction and the extension of the unit by $I_Y(-1)$ from $H^0(\mathcal O_Y(-1))$. The other cross Ext vanishes because $H^1(\mathcal O_Y(-1))=0$. Both directions occur in the smooth two-parameter family of extensions over the ribbon family. The off-diagonal class can be written $\partial_v w=\epsilon u$ in the target notation, giving the line-pair target off zero. Now $\operatorname{Ext}^1(E,A_0)$ has dimension one from $H^1(I_Y(1))$. The derivative from $\operatorname{Ext}^1(A_0,A_0)$ onto this group is surjective, by simplicity of the determinant root for lifting $H$. Thus the column obstruction is cut out transversely. In concrete terms the extension family requires $\partial_v H=\epsilon Q|_L$ and $\partial_v F_2=\epsilon U|_L$. The first equation is solved by the two hyperplane parameters and the direction, the second by the four independent restrictions to the twisted conormal on $L$.

The dimensions of the column space and the two endomorphism spaces on the special fibre are $15+1+35+8=59$, seven and seven. The family has dimension $59+2-1-7-7+1=47$. To check the full tangent, $\operatorname{Hom}(A_0,E)$ and $\operatorname{Ext}^1(A_0,E)$ vanish. Duality of the surjective derivative gives injectivity of $\operatorname{Ext}^2(A_0,E)\to\operatorname{Ext}^2(A_0,A_0)$. Hence $\operatorname{Ext}^1(A_0,F)=\operatorname{Ext}^1(A_0,A_0)$, mapping onto $\operatorname{Ext}^1(E,F)=\operatorname{Ext}^1(E,A_0)$. Applying Hom into $F$ to the presentation gives exactly the tangent dimension just counted. The family maps with the calculated tangent image by uniqueness of the extension by $E$. This proves smoothness. The sign is the same as the ordinary dimension 45 before the jump. The three exceptional directions and three low choices give nine extra values, restoring the three choices per root of a quadratic through the ribbon modulo $H$.

### Revision of X5 rank four degree eight

For the ordered pair in rank three the lower row gives $\operatorname{Gr}(2,3)$. The upper rank after shears is $2\cdot12-3=21$ for distinct lines and $2\cdot12+2-5=21$ for repeated ones. No determinant is deleted, by the linear independence and normal calculation above. The sign is positive, while the conic sign is negative. The combined additional term is $63N^2-180C=411\,069\,375$. This also corrects the former printed intermediate sum by 5,000. The CSV for $(3,3,6)$ already had the indicated final value.

For the ordered pair at rank four choose $H$ through $L'$ in a projective plane, then $F_2$ through $L'$ modulo multiples of $H$ in a projective six-space. The remaining vector rank is
$$
 12+31-3=12+31+2-5=40 .
$$
Thus the complete matrix contribution after the restorations is $-3\cdot7\cdot40=-840$ per ordered pair. This agrees with a separate count by sections. Write $M=31$, $W=38$. The full contributions before signs are $25(W-M)$ and $24(W-M)$, and the gain-one contribution is $21M$ in both cases. In a zero-gain direction the rank of the cubic on the degree-three part must **also** be reduced by $M$. Indeed for fixed cubic through the selected point, or unrestricted at a ribbon, the possible lifts of $F_2$ form an affine space. When the cubic vanishes on $L$, the lifts include exactly one zero class modulo $H$ after their prescribed restriction or derivative is fixed. Removing that class leaves Euler number zero. When the cubic does not vanish there, zero is impossible. The ranks are therefore $35-1-M$ and $35-M$. Adding the four or three low choices gives $W-M$ in either case. This proves the independent count $25\cdot7+21\cdot31+2\cdot7=24\cdot7+21\cdot31+3\cdot7=840$.

The previous model removed the unstable pivot only in the full contribution. The resulting excess magnitude was $M(2N^2+N)=512\,557\,875$. With the corrected sign and the conic contribution the additional term is $40\cdot38C-840N^2=-6\,017\,065\,000$.

| $(r,d,j)$ | Previous prediction | Revised $\Omega=\overline\Omega$ | Difference |
|---|---:|---:|---:|
| $(4,8,11)$ | −104,719,263,160,375 | −104,718,750,602,500 | +512,557,875 |

The charge has $q_1=32$, $\chi=44$, $q$ exponent $-151/15$ and zero multicover term. The only possible multiple through rank ten has rank eight, degree 16 and grade 103, beyond the exported interval.

## Marked matrices on X5 and X6, flag G

These are the four rows $(r,d,i)=(3,k-1,2),(4,2k-1,2)$ on X5 and X6. The section tests are the two-orientation tests of the original calculation. Put $b=r-2$, $D=2k+1$, $s=m_1$, $z=s-2$, $q=m_2-3$, $B=m_2-s$ and $h=q-z=B-1$. The numerical checks are in `marked_matrix` in [graph_matrices.py](graph_matrices.py). In particular $n$ denotes the ground dimension including support, namely $26,52$ for X5 and $17,34$ for X6.

### The two CM families

An ordinary section gives the usual low curve and its marks. If it is absent on the CM hull, a complementary section is forced. At cost one we have exactly the first [graph matrix](#first-complementary-graph-matrices-flag-g) with target $I_L\oplus\mathcal O(-1)$ and there is one further mark. Consider now a CM hull at cost two. For a full complementary section use the [coprime linear and quadratic quotient on a graph](#classification-at-the-second-loss). It replaces the graph target by
$$
 A'=\ker\left[\mathcal O\oplus\mathcal O(-1)
     \xrightarrow{(a,c)}\mathcal O_L(1)\right].
$$
Here $a,c$ are coprime of degrees one and two. The two columns $(Q,H),(U,F_b)$ still have source $\mathcal O(-2)\oplus\mathcal O(1-r)$. Indeed the first quotient maps to the twisted ideal by the row $(H,-Q)$ as before, and the second entry in each column is the multiplier of the corresponding generator in the complete-intersection ideal.

On a proper section the required minus maximum characteristics at gains starting with zero are $(-2,-1,2)$ on X5 in rank three, $(-2,-1)$ on X6 in rank three and $(-2)$ in rank four. At gain one and cost two one could only have the saturated line dual on the quadratic surface, and a point off the primitive unit. The line itself cannot have a genus loss. The primitive CM neutral part cannot have cost one either. A point quotient would have to miss evaluation on the quadratic line ideal. More explicitly, for an extension of $I_{p/S}$ by $D_{L/T}$ the boundary must be nonzero in $\operatorname{Ext}^2(k_p,D_{L/T})$, otherwise CM depth fails. In the dual test the maps from $D_{L/T}$ to $\mathcal O_T(2)$ are the quadratic sections of $I_{L/T}$. They supply all the required values by generation on both models. This can be seen by resolving the unit of $S$ and restricting to $T$, or by using the normal Ext summand from the equation of $T$. To give the twists explicitly, $\operatorname{Ext}^1(D_{L/T},\mathcal O_S)$ contains the images of $\operatorname{Ext}^1(D_{L/T},\mathcal O_X)=H^0(I_{L/T}(2))$. Their evaluation surjects onto $\operatorname{Ext}^1(D_{L/T},k_p)$ by the local two-term presentation. Thus the positive gain case does not give a new CM hull at this cost.

At zero gain the primitive degree-$D$ calculation has no CM failure and the cost-one part evaluates at a point. A CM extension over a length-two quotient requires a functional generating its finite dual by the depth sequence. The quotient is therefore cyclic and the functional pairs its algebra perfectly. All multiples of the primitive unit on that quotient are evaluated since quadrics separate the pair. They must consequently have zero image. Thus the quotient is the whole canonical pair $Z$ on $L$, and $S$ contains $L$. In the pullback from $I_{Z/T}$ to $I_Z$ the primitive kernel is $I_{L/S}(-1)$. Write $c$ for the quadratic cutting $Z$. With $a$ varying over the linear values on $L$, the classes are induced by restricting $I_Z$ to $L$, dividing by $c$ there and multiplying by $a$ to map into $\mathcal O_L(-1)$. Pull back the ideal sequence on $S$. No lift to $\mathcal O_S(-1)$ exists for a nonzero such map, by depth. This gives both dimensions of the obstruction space. CM depth requires $a$ nonzero on the divisor, precisely coprimality. With $H$ defining $S$ the quotient of $A'$ by $(0,H)$ gives this extension, up to sign. This proves exhaustion.

### Stability and deformations of the new target

Require two independent linear entries for $b=1$ and $H\ne0$ for $b=2$, and a nonzero determinant. A vanished linear entry gives an ideal on a quadric with loss one, destabilizing also for $A'$. For a full section, a different hyperplane removes at most $k$ degrees of the complete intersection, leaving at least $k$. Removing $H$ itself requires $H\mid F_b$, which can occur only for $b=2$. In that case the residual loss is at least one, sufficient since the allowed gain is $3/4$. For a proper section the kernel $I_{L/S}(-1)$ is below slope. The intersection calculation for the first graph matrices applies with the same lower entries. The extension cannot split on any finite-colength subsheaf by depth. All comparisons are strict.

The two ambient generators are recovered by taking the double dual. Their map lifts with $A'$ since $\operatorname{Ext}^1(A',\mathcal O\oplus\mathcal O(-1))=0$ by CY duality and $H^1(\mathcal O_L(1))=H^1(\mathcal O_L(2))=0$. The quotient stays a line bundle on the rigid line. The two entries generate every homogeneous polynomial on the line in degrees at least two by their coprimality. Thus for the source $E$ of the columns, $\operatorname{Ext}^{0,1,2}(A',E)=0$ and $\operatorname{Ext}^1(E,A')=0$. The extension by $E$ is unique up to basis and lifts as in the two-line calculation. These are smooth germs. The linear generator $a$ specifies one point $p$ on $L$, and the nonzero value of $c$ there fixes the relative row scale. The remaining shears have dimension $z$. The lower entries must vanish at $p$.

For $b=1$ the dimension is $1+2(s-3)+2q-z=n$. The upper entries vary in affine space. When both lower entries vanish on $L$, subtract the affine zero determinants, leaving Euler number zero for those pencils. For all other pencils the ratio $c/a$ prevents a zero determinant. This gives $2(\binom{s-1}2-\binom z2)=2z$.

For $b=2$ put $M=m_3-4$ and $J=M+B$. The first linear entry through $p$ has $s-1$ choices in Euler number. Its quadratic partner has $h$ affine parameters. The second column after the column shifts has vector rank $J-1$, giving total dimension $1+s-2+h+J-2=n$. A zero determinant requires the first linear entry to vanish on $L$ and the quadratic entry to be its multiple. The second lower entry then also vanishes on $L$. The choices of multiplier modulo the shears are affine. Delete $z(B-3)$ per $p$, leaving $2((s-1)(J-1)-z(B-3))$.

### One mark on the first matrix

At a mark on the original smooth matrix family a nonzero image of $I_L$ supplies the two column equations by variations of the quadratic and degree-$(r-1)$ entries. The ideal relation at a point of $L$ uses a normal translation. When the image on $I_L$ vanishes normalize the other image to one. The two equations use the two lower entries, and at a point on $L$ the relation remaining is $x\beta_2-y\beta_1$ with $x,y$ normal coordinates and $\beta_1,\beta_2$ the two normal generator images. Thus the singularity has rank four. In the conjugate chart the same calculation is transposed. A nonzero value on one of the two column generators uses the two varying normal coefficients and a lower entry. Otherwise the relation uses the two normal displacements and the remaining equation pairs the two column values with $H,F_b$. The singular condition in either case is $p\in L$, $H(p)=F_b(p)=0$.

For a general such mark let $a$ cut $p$ and use the new target with entries $(a,\epsilon c)$, $c(p)\ne0$. At zero its flat limit is $I_L\oplus I_p(-1)$ by the image ideal $(a,\epsilon)$. Both columns lift because $H,F_b$ vanish at $p$ and $cH/a,cF_b/a$ have the required lifts. The resulting limit removes the single value from the second summand. As in the preceding matrix limits the relative dual gives the transposed mark. The singular incidence is a bundle over the graph and the choices of the two lower entries, with the nonzero determinant and pivot conditions open. Its dimension is $n-1$, while the smoothing has dimension $n$. Thus the one-reverse calculation gives the regular sign. The Euler integral can be performed with either orientation because a square presentation and its transpose have equal numbers of fibre generators.

Before deleting zero determinants the marked count for $b=1$ is $P$ of the [rank-three pencil count](#a-point-on-the-existing-matrix). For $b=2$ it is
$$
 (J-1)\big[(s-1)h e+(s h-s+1)(e+2)\big].
$$
Indeed when the ideal has zero image both lower entries vanish at the point, imposing one condition on each. Otherwise choose a direction on the blowup of the line of Euler number $e+2$. The first column fixes the value on the free generator if $H$ is nonzero there, and otherwise imposes one condition on its quadratic partner. The second column always imposes one condition. These computations use the generation of both ideals at the mark and the free variation of both high entries.

### Two marks in the ordinary family

At the ground curve use the negative ideal chart with equations $H,F_b$ through $L$ and the residual generator $g$. Here $H,F_b$ have degrees one and $b$, and $g$ has degree $r+1$. The two relations for generator images $\alpha,\beta,\gamma$ have the form
$$
 x\gamma=A\alpha+B'\beta,\qquad
 y\gamma=C\alpha+D'\beta ,
$$
using the coefficients of $H,F_b$ in the two linearized normal coordinates to $L$. The support equation is $\alpha U+\beta T=0$. Both high coefficients vary freely on all pairs because their degrees are $r-1,2$. Hence precisely the quotient by the submodule generated by $\alpha,\beta$ measures the loss.

Other low CM curves have no high loss. On X5 in degree four there is no CM loss one. In degree nine the high test at intrinsic loss one has no additional primitive module. On X6 in degree two the cost-one conic has a generated ideal, and in degree five the primitive conic on the opposite side has its generated ideal in twist three. At cost two the graph-quadric primitive vanishing applies. On the off-plane sextic curves use the separate degree-five and skew-line restrictions. Where the high equations evaluate, transport the actual low Hilbert germ from rank ten by the projective bundle argument, including any low singular strata.

Here are the local tests at the high losses. At a canonical point $\alpha=\beta=0$ the two relations eliminate the two normal displacements. At a second, noncanonical point at least one of $\alpha,\beta$ is nonzero. Off the graph one needs the corresponding normal combination of the two forms to vary. Away from the common base this follows by variation of the forms. On the residual base of the sextic the two ordinary linear forms are transverse at an unramified lift and the quadrics through the graph are generated. On the graph the two normal coefficients of a varying quadric are independent. For a varying linear combination only a singular hyperplane at the mark can require the contact check. There the plane ratio and motion along the graph give both values by simple contact on X6, and the linear forms supply both directly on X5. The remaining support evaluations are independent at distinct points. This verifies the single four-variable pairing, with dense open stratum carrying a free second mark. In fact off $L$ the exceptional point fibres over the low curve have dimension at most one. On $L$ the three-generator fibre has projective dimension two only at isolated common normal zeros, since $H$ is nonsingular generically on $L$. Thus every regular second mark is in the closure of the free ones.

At a cyclic double point where the high values fail put $\gamma=1$. The two eliminated normal coordinates leave exactly the [cyclic pair calculation](#the-point-equations-and-the-single-reverse-direction) with both coefficients independently variable even to first order. This gives either the rank-four pairing for a single miss or the two-reverse chart for a divisor on the line. In the split case the two high images must span one line and $\gamma$ gives the other basis vector. The normal-coefficient check just made and the two normal translations suffice to eliminate the first two relations. The remaining [split calculation](#the-split-length-two-module) has all three first derivatives available by varying the high coefficient of the normalized image.

For one loss carry the free mark along the [first matrix limit](#a-limit-of-nonzero-determinants). For two canonical values on the divisor cut by $c$ use $(\epsilon a,c)$ on the new target with $a$ coprime to $c$. The limit is $I_Z\oplus I_L(-1)$. Adjust the lower entries by lifts of $aT/c$ and $aU/c$ on the line, possible since $T,U$ vanish on the divisor. This is the simultaneous marked limit with the two missing values restored on the smooth new family. Its dimension $n$ supplies both reverse directions exactly as in the two-mark calculation. Thus the regular sign holds in all the needed charts.

### The deleted and restored marked counts

Fix the ground curve and write $\mu(p)$ for its ideal generator number, $j(p)$ for the normal rank of $H,F_b$ on $L$. Then $\mu(p)=3-j(p)$ on $L$. The deleted family is the first matrix at zero determinant. The second row vanishes on $L$ and the first row is its product with a linear multiplier on $L$ up to scale. Away from $L$ the integrated mark is $2\mu(p)$, and on $L$ it is $6-j(p)$ by separating the unique multiplier with zero at $p$.

For a missed pair in the ordinary incidence a distinct canonical point on $L$ and an arbitrary second mark contribute
$$
 2\int_X\mu\,de-\int_L\mu\,de .
$$
At a repeated point on $L$ the cyclic possibilities have projective coordinates given by one tangent along the line and the two first-order high images. Exclude the directions with zero actual tangent, of Euler number $2-j(p)$. Add the extra loss for a pure tangent on the line. The cyclic contribution is therefore $3-(2-j(p))+1$. The split contribution is $\mu(p)-1$ from the planes containing the canonical functional. Their sum is four. Thus after subtraction of the deleted marked count, the remaining integral on $L$ is
$$
 \int_L \big[\mu(p)+4-(6-j(p))\big]\,de=2 .
$$
The ground choices per graph are $\binom z2$ or $z(B-3)$. This proves the claimed restoration also in rank four. The sum of the gross marked incidence, this restoration and the new CM term is multiplied by $(-1)^n N$. It reproduces both original rank-three results on X5 and X6 and both rank-four results in the [two-orientation table](#complementary-contributions-at-the-next-loss-flag-g).

## Marked cubic on the double octic, flag G

Consider $(r,d,j)=(3,1,4)$ on X8 with complementary degree five. There is a direct local test of the [three additional contributions](#additional-cm-configurations). It explains why their total is multiplied by $-1$. There is also a sign issue at a vertical pair in the ordinary family. The two tests use the same deformation of a pair of lines. See `marked_cubic` and `vertical_cubic` in [octic_five.py](octic_five.py). Throughout, $L$ projects to $\ell$, $C$ is its conjugate, and $P$ is the cubic support. The high space has dimension $16$ for $C$. Write $n=15$.

### The three extra families

As in the [marked calculation for X5 and X6](#marked-matrices-on-x5-and-x6-flag-g) we use the positive hull $F$ and the complementary hull $G=F^\vee_P(1)$. When $F$ has no section the first-loss matrix with one mark and the coprime linear and quadratic target with no mark occur unchanged. Indeed the only uses of generation in the CM analysis there are the [classification of the nonplanar curves](#classification-by-the-ordinary-projection) and the two proper-section evaluation tests. Here the latter tests acquire the following exceptions. The proper support $T$ of the section of $G$ is quadratic, the remainder $S$ linear, and the gain bound is $4/3$. The characteristic differences at gains zero and one are $-2,-1$.

* At gain one and cost two one needs a missing value on the quadratic ideal of $L$. The quadrics generate the two ordinary normals to $\ell$. Modulo these the graph ideal is a line bundle on $C$, including the simple contacts. The missing quotient is consequently a single value at a point of $C\cap S$. In the ideal of $L$ its kernel is $I_{L\cup Z}$ with $Z$ the full fibre over the projected point $p$. At a branch point this follows by restricting the graph equation to the algebra of the double fibre, where its image spans the socle. Dualizing gives the extension of $I_{L\cup Z/T}$ by $\mathcal O_S(-1)$.
* At gain zero only the primitive graph dual with a pair can add a case. In the lower-cost test the primitive characteristic for a graph cannot drop on a CM hull, and a single value on the canonical generator gives the first matrix. On a nonvertical pair the unit multiples evaluate on the whole pair and the coprime target argument applies. The additional possibility is the full fibre $Z$ over $p\in\pi S$ off $\ell$, with the functional killing constants. Indeed every such pair required by the depth test is cyclic, with a functional nonzero on each simple summand or on the socle at a double point. On $\ell$ one has the relation $y g=z'e$ on $S$, with $e$ the unit, $g$ the canonical generator, $y$ the equation of $\ell$ on the ordinary plane, and $z'$ the conjugate graph equation. Thus the image of $e$ on the full fibre is killed by $z'$. At a double fibre it lies in the socle and at a reduced fibre in one summand. It has to vanish under the functional, hence is zero. But a quotient killing $e$ is supported on $L$, which cannot contain the full fibre. This proves the claimed exclusion. Dualizing in the additional case gives the extension of $I_{Z/T}$ by $I_{L/S}(-1)$.
* A full section beyond the coprime case gives the skew pair or ribbon with a graph quotient computed in the [two-line calculation](#the-two-line-residual-and-its-deformations).

All three cases have the same presentation
$$
 0\longrightarrow\mathcal O_X(-2)\longrightarrow K\longrightarrow F\longrightarrow0,
 \qquad K=\ker\big[A=\pi^*A_0\longrightarrow U=\mathcal O_L(-1)\big].
$$
In the full case $A_0=I_{Z_0}(1)$ for the skew pair or ribbon $Z_0$. In the proper cases it is the nonsplit extension of $I_p$ by $\mathcal O_{\Pi}(-1)$, where $\Pi=\pi S$. Use the [four-generator presentation](#resolutions-at-the-proper-boundary) in variables $h,x,y,t$. A constant row $(a,b,c,d')$ on its generators $H,X',Y',v$ must satisfy on $\ell$
$$
 hb=xa,\quad hc=ya,\quad yb-xc=td',\quad hd'=0 .
$$
For $d'=0$ there is exactly one projective row when $p\in\ell$ and none otherwise. It is the restriction of $I_p$ divided by the linear equation of $p$ on $\ell$. For $d'\ne0$ we need $\Pi\supset\ell$ and $p\notin\ell$, giving exactly one row. The torsion kernels are respectively $\mathcal O_S(-1)$ and $I_{L/S}(-1)$, as required.

In each proper case pull the extension on $T$ back to the corresponding ambient ideal. The first Ext has dimension at most one. For gain one use $\operatorname{Ext}^1(I_L,\mathcal O_S(-1))=0$ and the exact sequence removing the missed point from $I_L$. For gain zero use $H^1(I_{L/S}(-1))=0$ and the restriction to $Z$ in the hypersurface resolution. Off $L$ the boundary space before evaluation has dimension two, and the constant values remove one. A zero pullback would extend to a section by depth at gain zero. At gain one a split pullback would leave the extra point in the quotient of the dual hull uncorrected. More directly, in both cases a split pullback has depth one at a removed point, whereas the pullback is an extension of $F$ by $\mathcal O_X(-2)$ and has depth at least two. The displayed kernels also have depth at least two by the resolution and depth of $U$. This establishes the unique extension in each case.

For stability, in the full skew or ribbon case removing a hyperplane still leaves at least two degrees. In the proper cases the primitive kernel has slope at most $-3$, below $-8/3$. At gain one a competing ideal of the quadratic support must retain exactly the graph loss up to finite modifications. Splitting over it would split the nonzero ambient class, since restriction to a finite-colength subideal is injective on the first Ext against a depth-two kernel. At gain zero push out to $\mathcal O_S(-1)$, obtaining the original nonzero vertical extension. An ideal losing at most one curve degree cannot split it by the [vertical restriction argument](#the-stability-checks), now with twist two. Images of smaller rank satisfy the strict slope test as before. A map defining $F$ need only project nontrivially to the ambient ideal. These arguments also ensure CM depth for all the allowed cokernels, by the length-one free kernel and the resolution of $K$.

### An alternating resolution with one fixed row

In the resolution of $A_0$ the first map can be fixed to the column of the four coordinates. Each row of the next map is then an alternating form on the four-dimensional coordinate space. The four rows are independent, since otherwise the cokernel would split off a free summand. Thus the local chart modulo bases is open in $\operatorname{Gr}(4,6)$. Injectivity on tangent spaces follows also by uniqueness of the graded minimal resolution, since the free resolution computes the graded space of sections by the vanishing of intermediate cohomology. Perturbing the rows preserves exactness in the family by the fibre criterion. The eight-dimensional smooth germ on $X$ was checked in the [even complementary calculation](#resolutions-at-the-proper-boundary).

The map to $U$ says exactly that the row space contains the alternating form with radical $\ell$. Thus its projective choice is unique and the incidence is smooth of dimension six, with chart $\operatorname{Gr}(3,5)$. Here is a check on possible deformations lost by taking the kernel. Applying $\operatorname{Hom}(-,U)$ to the resolution gives dimensions $4,8,3$ with last map onto. Thus $\operatorname{Ext}^1(A,U)$ has dimension two and the next Ext vanishes. The map from $\operatorname{Ext}^1(A,A)$ to this two-space is onto since its kernel consists precisely of the tangent vectors lifting the row. Rigidity of $U$ and CY duality give
$$
 \operatorname{Ext}^1(U,K)=\mathbb C,\qquad
 \operatorname{Ext}^2(U,K)=\operatorname{Ext}^2(U,A).
$$
The second group injects into $\operatorname{Ext}^2(A,K)$ by composition to $\operatorname{Ext}^2(A,A)$ and the preceding surjectivity. In the first group the boundary of the identity on $K$ generates. Consequently $\operatorname{Ext}^1(K,K)=\operatorname{Ext}^1(A,K)$ is exactly the six-dimensional kernel just found. A smooth source with this tangent isomorphism supplies the full germ. To recover the presentation, the extension by $K$ with quotient $U$ is unique for the given graph. A different graph cannot give such an extension. Indeed the full case recovers the degree-one residual from the two-line ideal calculation. In the proper cases the plane torsion and torsion-free quotient of $K$ recover the graph, from $I_{L/S}(-1)$ or from $I_{L\cup Z}$ respectively.

The four generators supply all the values in $H^0(U(2))$. Thus $h^0(K(2))=16-4-2=10$ with no higher cohomology. By duality the extension from $F$ to $K$ is unique up to scale and unobstructed, exactly as for the even complements. The dimension is $6+9=15$. The skew and ribbon choices have Euler number two together, giving $2\cdot10=20$. At gain one choose $p$ on $\ell$ and a plane through $p$ then discard the three-dimensional space mapping into torsion. This gives $2\cdot3\cdot7=42$. At gain zero choose the plane through $\ell$ and $p$ in its complement of $\ell$ then discard the one-dimensional space mapping into torsion. This gives $2\cdot1\cdot9=18$. Thus both proper strata carry the full sign, irrespective of their own dimensions.

### A marked matrix at the conjugate graph

In the [first matrix](#a-point-on-the-existing-matrix) use the positive chart. If the mark kills $I_L$ the earlier single pairing and smoothing to the coprime target apply. Otherwise the direction on $I_L$ gives a point of the blowup of $L$. Over $C$ the two ordinary planes through $\ell$ cut out its strict transform transversely. At a contact, use coordinates with $L=(u,y)$, $C=(v,y)$, $v=u+\theta(t)$, where $\theta$ has a simple zero. The ordinary normals after a local change are $uv,y$. On the blowup in the chart $y=uY$ the two strict sections are $v,Y$. Away from their common zeros the quadrics supply both column equations.

Along this transform let $x$ consist of the free generator value and the two strict sections. The two equations are exactly $Mx=0$ for a free two-by-three matrix $M$. Its first column consists of the two linear entries and the others of the two pairs of coefficients of the quadrics. It is harmless to keep the smooth row and column bases while varying the coefficients. For a general singular point $x=0$, $\operatorname{rank} M=1$. Change the columns of the original presentation so that the first linear entry $H$ vanishes at the projected mark and the first quadric $Q$ is singular there. The second linear entry is nonzero there. In the presentation by $H I_L+(Q)$ the missing value is on $H$ at the conjugate lift. Use the [two moving lines](#one-mark-on-the-moved-curve) to smooth it. All the supporting cubics lift. The original cubic space $H I_L(2)+Q H^0(\mathcal O(1))$ has dimension $7+4-1=10$, still ten after the mark since both generators through $\ell$ already vanish there. The skew space also has dimension ten. This gives dimension $15$ smoothing a locus of dimension $n+3-4=14$.

For clarity about the rank-zero points, after regular pairs are removed the potential at first order in the reverse variables $w$ is $w^t Mx$. An additional term of order $j\ge2$ in $w$ containing $x$ is removable by changes in $M$ of order $j-1$. At $x=0$ its coefficient vanishes on $w^t M=0$ for a general rank-one matrix and nonzero reverse direction, by the preceding smoothing. Indeed after projectivizing this direction and dividing by its scale the leading transverse quadratic pairing uses the three entries of $x$ and the three of $w^t M$ for a normalized $w$. Elimination and the dimension of the smoothing force the restricted critical value to vanish, as in the [cyclic pair argument](#a-cyclic-double-point-with-two-missed-values). The closure has ideal given by $w^t M$ and the two-row minors of $M$. These are the minors of the two-by-four matrix obtained by adjoining the column $(-w_2,w_1)^t$. The ideal is prime by the rank-one parametrization. Multiplying any minor by either entry of $w$ puts it in $(w^t M)$. This removes the remaining coefficient by changes of $x$, at every order. The circle acting oppositely on $x$ and $w$ gives zero fixed potential. This proves the regular sign throughout the marked matrix.

The Euler integral of its mark before deleting determinants can also be taken on the blowup. In the [earlier notation](#a-point-on-the-existing-matrix), the zero direction on $I_L$ gives $AWe$. Away from the conjugate transform the nonzero directions give $(A(W-2)+(B-A)(W-1))e$. Over that transform the equations reduce to the linear entries times the free generator value, giving $2BW$. Their sum recovers the gross marked count.

### The ordinary graph with a pair

For the unweighted integral on a fixed support we may use the negative ideal chart. A square presentation and its transpose give the same numbers at a point and a split pair. At a fixed tangent the two transposed linearized matrices have the same rank, giving equal cyclic Euler numbers as well. In the ideal of $C$ the two ordinary planes through $\ell$ have arbitrary quadratic multiples. Off a vertical pair the deleted and restored integral is exactly the [one computed above](#the-deleted-and-restored-marked-counts). On a vertical pair over $\ell$ the two images are killed by the graph equation of $C$, by the Koszul relations. Thus they already span their generated submodule over constants. Away from the line a vertical pair loses one further value, contributing $4-2=2$. This gives the restoration $2+2$.

For the signs work on the positive chart $D_C$ exclusively. Name the local coordinates so that $C=(u,y)$, $L=(v,y)$ and $v=u+\theta(t)$, with $t$ a coordinate on $\ell$. The ordinary normals are $uv,y$. Such a choice follows by the implicit function theorem applied to the branch equation, subtracting its restriction on the line. In this frame write the support $yA+uvB$. The point equations on the unit and canonical images $\alpha,\beta$ are
$$
 u\beta=A\alpha,\qquad y\beta=-vB\alpha .
$$
If $\alpha$ is a nonunit and $\beta=1$ the normal coordinates $u,y$ eliminate the two relations, also with a nilpotent $\alpha$. One can perform the elimination on framed length-two algebras before fixing a nonzero tangent coordinate. For $\alpha=1$ on a nonvertical algebra eliminate $A$ by its evaluations. In the remaining equation $y\beta+vB$ the four entries are free at a double miss. The functions $v,y$ are normals to $L$, and the ordinary coefficients vary on all nonvertical pairs. At a single miss with one nonzero first-order entry the same independence holds in a framed algebra, prior to fixing its tangent coordinate. The simple and cyclic pairings are therefore those of the [two canonical marks](#the-point-equations-and-the-single-reverse-direction). Away from both graphs there is just the cubic evaluation. At two different lifts with a nonunit on one of them the corresponding local normal equations are regular and the other needs at most one ordinary evaluation. At two distinct canonical misses the smoothings to the first matrix and to the coprime target apply unchanged. For example take the quotient row $(\epsilon a,c)$ on $L$, with $c$ cutting the missed pair and $a$ nonzero there. At zero its kernel specializes to $I_Z\oplus I_L(-1)$. The limiting linear entries cut out $\ell$ and the quadratic entries vanish on $Z$. The linear entries can be perturbed by lifts of the two quotients by $c$ times $a$, giving the required deformation.

At a split pair normalize $\beta=e_1,\alpha=e_2$. The first two entries use the translation in $u$ and the variation of $A$, and the first entry of the second equation uses translation in $y$. The last equation is $y_{21}+(v B)_{22}=0$ in the two-by-two multiplication matrices. A miss requires a contact with $B=0$. Modulo the lower off-diagonal entries it is $v_{22} B_{22}$, an independent pair by simple contact and the variation of $B$. The coefficient of the lower entries has nonzero gradient given by the normal $y$. Hence the [constant-vector split argument](#the-split-length-two-module) applies.

### The two critical components over a full fibre

Here the basis can be taken to be $1,u$. Use ordinary coordinates $x+ju,y+lu,t+du$ for the two normals and the position along the line. In the relation $v=u+\theta(t+du)$ divide $v$ by its linear coefficient in $u$, a unit near the fibre. Absorb the corresponding scaling into $B$ and the first normal. These changes are invertible near the fibre by the implicit function theorem. In the resulting frame
$$
 v=u+\rho,\qquad u^2=x+(j-\rho)u .
$$
Write subscripts for the coefficients of $1,u$. In the chart $\alpha=1$ the relations eliminate
$$
 A_0=x\beta_1,\qquad \beta_0=A_1-(j-\rho)\beta_1,\qquad
 B_0=-y\beta_1-lA_1-jB_1 .
$$
The remaining equation is
$$
 q=(y-\rho l)(A_1-j\beta_1)+(x-\rho j)(B_1+l\beta_1)=0 .
$$
These are identities in the fibre algebra, checked by `vertical_cubic`. The two last factors are linear combinations of the three differences $b=(d,j,l)^t$ with freely varying coefficients from the ordinary first jets of the two quadrics. It is enough to use the original ordinary polynomial frame and then change the two normals by the invertible local matrix. The two first-jet maps remain onto after prescribing the values. Smooth redundant coordinates from ordinary lifts can be retained. Thus $q=p^t M b$ for $p=(y-\rho l,x-\rho j)^t$ and a free two-by-three matrix $M$.

The gradient ideal is reduced with components
$$
 (p,Mb),\qquad (b,p^t M,\text{two-row minors of }M).
$$
The first is a complete intersection, irreducible since $b\ne0$ gives a bundle and $b=0$ has smaller dimension. It is generically reduced. The second is the rank-one ideal used above with $b=0$. To see the intersection equality, discard terms involving both $p$ and $b$ using the six derivatives in $M$. Pure $M$ terms vanish by setting both vectors to zero in the first component. On the $b$ side use $Mb$ and on the $p$ side use $p^t M$, since each minor times $p_i$ belongs to that ideal. As a finite check, `tangent_cones` in [line_marks.py](line_marks.py) constructs matrices of homogeneous multiples of the eleven derivatives through degree five. The quotient dimensions agree with the sum for a complete intersection of two quadrics in nine variables and the two-by-four rank-one locus, minus the two-by-three rank-one locus.

The first component has a general simple canonical miss and an independent free mark. The second has a general vertical pair off the projected line, with the cubic singular at the projected point. Off the line this last description follows just by evaluating a cubic on the pair. One value eliminates the constant and the other pairs the three projected differences with three independent derivatives. The transverse ranks are four and six. The corresponding singular dimensions $n+5-4$ and $n+5-6$ are one below the dimensions $n+2$ of the marked first matrix and $n$ of the skew family respectively.

For the second smoothing take a general nodal cubic through $\ell$, with node $p$ off the line and away from the branch. Its restriction to the plane $H$ spanned by $p$ and $\ell$ is $\ell$ and two distinct lines meeting at $p$. The two meet $\ell$ at different points. Move one out of the plane while retaining its intersection with $\ell$. The product ideal of the two lines specializes to $(H\mathfrak m_p,Q)$ where $Q$ restricts to their conic. For instance in coordinates with line ideals $(x,H),(y,H)$ take the second ideal $(y,H-\epsilon t)$ with $t$ vanishing at its intersection with $\ell$ and nonzero at $p$. The four products at zero span $Q,H\mathfrak m_p$ in degree two, and the Hilbert polynomial gives the flat limit. Add $L$ after pullback. This keeps the ordinary union at its two transversal intersections and adds the full embedded fibre at $p$. The CM part on the cubic is residual to $C$ in the plane section. Its ideal twisted by one is therefore $D_C$ by the residual ideal identity. The two extra values remove precisely the marked pair.

All supporting cubics needed here lift. In ordinary space the limiting ideal gives $H$ times quadrics through $p$ together with the plane cubic, a space of dimension ten. The given nodal cubic belongs to it because its normal derivative vanishes at $p$. The nearby tree of three lines has the same cubic dimension by the two-line resolution and the condition on $\ell$. Thus this is a smoothing to the full complementary family of the required dimension. For the other critical component carry a second general point along the [first matrix limit](#a-limit-of-nonzero-determinants).

Finally, for one reverse variable $\lambda$ the leading potential is $\lambda q$. At each higher order the general transverse pairing on each component and the dimension-one increase just proved force the remaining coefficient to vanish there, by the [full-fibre argument](#the-full-fibre-at-the-graph). Reducedness puts the coefficient in the gradient ideal everywhere. The resulting formal model has opposite circle weights on $p,b$ with zero fixed potential. This proves the regular sign also at the intersection. Combining the restored high evaluations, both marked counts and the new CM terms gives $+857\,740\,288$ on top of $-17\,546\,205\,824$, hence $-16\,688\,465\,536$.

## The first middle cubic on X8, flag G

Set $(r,d,j)=(3,3,4)$. Here $V=13$, $\chi=12$ and $n=(2-1)+(4-2)+12=15$. The slope is $-2$. A proper section of the positive hull would include the unit of a quadric, which would have characteristic at least nine even after the mark. This exceeds $2\chi/3=8$. In a full ordinary presentation the only equality of slopes on a proper support requires all three degrees of the curve to be in a plane. The largest possible hyperplane part has characteristic three by the primitive bound in degree $-1$, below $\chi/3=4$. Thus the positive presentations at the stated cost are stable. The projection test forces a section of the positive or complementary hull.

### A fixed target with two linear values

With no positive section the complementary degree is again three. A full complementary section requires the nonplanar graph and pencil of the [graph calculation](#cm-curves-and-their-deformations). At this loss their quotient on $L$ has two coprime linear entries. In the proper case there is no saturation gain at slope equality. The primitive quotient has CM hull $D_{L/S}(-1)$ on a plane $S$ containing $L$, and the only miss on twisting by two is the canonical point $p$ on $L$, also on the quadratic support $T$. The extension on the positive side is
$$
 0\longrightarrow I_{L/S}\longrightarrow F\longrightarrow I_{p/T}\longrightarrow0 .
$$
Pulled back to $I_p$ its class is unique up to scale, by the one missing value of $D_{L/S}(1)$ and $H^1(I_{L/S})=0$. It must be nonzero by depth. As in the preceding extension tests this also prevents splitting on a finite-colength subsheaf, which would be necessary for a competing rank-two support. A rank-one piece in the quotient has slope at most $-3$. The full complementary case has no ordinary section, and the same slope inequalities follow by cutting the ideal in a hyperplane. In particular removing a plane from a nonplanar curve leaves at least one degree.

Both complementary cases give
$$
 E=\mathcal O(-1)\oplus\mathcal O(-2)\longrightarrow
 A=\ker[\mathcal O^2\xrightarrow{(a,b)}\mathcal O_L(1)],
 \qquad F=\operatorname{coker}(E\longrightarrow A).
$$
Here $a,b$ are a basis. For a full section take the two pencil forms as the linear column, with the Koszul signs. A quadratic lift of any cubic support through the curve gives the second column. Indeed express the cubic by the pencil generators and restrict the resulting pair by the quotient on $L$. Its image vanishes identically since the cubic is in the kernel. For a proper section take the first column $(0,H)$ for $H$ defining $S$ after a basis change, and let $b$ cut out $p$. Modulo the column, projection to the first coordinate gives the extension over $I_p$ just described. Its kernel is $I_{L/S}$ and its depth at $p$ excludes the split class. A lift of the equation of $T$ supplies the quadratic column. These two alternatives exhaust all nonzero determinants.

The isomorphism class of $A$ is rigid. Its double dual and quotient lift as in the coprime-target proof since $H^1(\mathcal O_L(1))=0$, and all ordered bases are equivalent. The only automorphisms are scalar. Restrictions of linear and quadratic forms give all values after multiplying by $a,b$. Thus $\operatorname{Ext}^{0,1,2}(A,E)=0$ by duality. Both columns lift with $F$ by the same evaluation vanishings. The extension is recovered up to the automorphisms of $E$. Hence this is a smooth space of dimension
$$
 (8-3)-1+(20-4-4)-1=15.
$$
The linear entry has projective Euler number five. After the column shifts the quadratic entry has rank twelve. Proportional linear entries have Euler number $2\cdot2=4$ and each loses a rank-three zero determinant locus, from the seven quadrics through $L$ modulo the four multiples of $H$. This leaves $60-12=48$ per graph. The same number follows from the open full locus with twelve choices and the four proper flags with nine choices each.

### One mark in the ordinary orientation

Let the ground ideal be $(H)+fI_L$ on $X$. The low factor can be taken from rank ten. The support at a point now has one loss when the quotient kills $H$ and uses the missing direction of $I_L(2)$ on the conjugate graph. This is the entire high excess by the generation of the two plane normals. Its Euler number is $2\cdot2\cdot3=12$ per graph. At fixed support the transpose chart gives the same Euler number of point quotients. The nonplanar low curve at cost one has all cubic restrictions by the pencil presentation.

For the signs write $I_L=(u,y)$ near a contact with conjugate graph $(v,y)$ as in the preceding calculation. Use
$$
 H=uv D+yE',\quad Q=uvR+yT',\quad P=HU+fQ .
$$
The mark on the positive hull has three generator values $a_0,x,b_0$ with equations
$$
 f b_0+U a_0=0,\qquad
 y x+v(Ra_0-Db_0)=0,\qquad
 -u x+T'a_0-E'b_0=0 .
$$
When $a_0=1$, the first and third equations eliminate $U,T'$. The second gives exactly the four-variable pairing, since $R$ varies by the remaining normal coefficient. Away from the contacts on the conjugate graph use $u$ a unit and take $v,y$ as ordinary normals. Outside this graph a nonzero ambient image uses both free normal coefficients. When $a_0=0$ the usual canonical-point calculation applies. With $b_0$ a unit use $f$ and the strict plane equations, including motion of the plane ratio and of the point along $L$ at a singular plane. With $b_0=0$ normalize $x=1$ and use the two normal translations, leaving the pairing in $f,b_0,U,a_0$. Its smoothing to the nonplanar low family is the original [one-point graph deformation](#the-intersection-with-the-marked-family).

For the new pairing take a general singular point on the conjugate graph $L'$. Write $Q=H\lambda+yf'$ with $f'$ linear and $y$ the second ordinary plane through the projected line. The singular conditions say $f'(p)=0$ and $(U+f\lambda)(p)=0$, since $\lambda(p)=b_0$. In the plane section of $P$ the residual curve has ideal $(H)+f'I_{L'}$ and its twisted ideal equals the original dual by linkage. Perturb the pencil to $H+\epsilon A,f'$ with $A$ nonzero at $p$ on $L'$. Intersect with the graph ideal for general $\epsilon$. The limit loses the single value of $H$ at $p$ by the coprime restriction calculation. The high supports lift since $U+f\lambda$ vanishes there. The twelve-dimensional space of cubics through the perturbed curve is exactly the dimension after that value is removed. Thus this smoothing is to the preceding dimension-fifteen space, one greater than the singular dimension $n+3-4$. Both pairings give the regular sign. The result is
$$
 833\,783\,040-(12+48)\cdot29\,504=832\,012\,800 .
$$
The implementation in `first_middle_cubic` in [middle_octic.py](middle_octic.py) checks this count against the two orientations and the independent rank-ten transport in [verify.py](verify.py).

## The middle quintic on X8, flag G

For $(r,d,j)=(5,5,8)$ the two complementary degrees are equal. Both have $V=42$. Use the positive hull and $\chi=40$. A proper section is impossible since $36-2>4\chi/5$. On a hyperplane the largest possible subsheaf at slope equality has characteristic six, strictly below $\chi/5$. The degree-one primitive bound gives this number after twisting. At smaller subsupports the same slope inequalities as in the [even calculation](#the-stability-checks) apply. The test for a section in at least one orientation is imposed separately. The ground CM family has dimension $n=6+41=47$. In this section all signs refer to sheaves at this polynomial. The calculation of the high excess uses the transposed point presentation only for unweighted Euler numbers.

### The two incidence counts

The ordinary degree-five curve factor is computed in the [degree-five argument](#degree-five-on-the-double-octic-flags-j-and-g). Here we must let its two marked points fail to evaluate on the degree-five support. The additional hulls with no ordinary section are the following.

1. At cost one take the [first matrix](#first-complementary-graph-matrices-flag-g) on a graph $L$, with columns in degrees two and four and target $I_L\oplus\mathcal O(-1)$. Write the columns $(Q,H),(U,F)$. Both $H$ and $Q\bmod H I_L(1)$ must be nonzero. There is one remaining mark.
2. At cost two the ordinary nonplanar quotient is the [coprime target](#the-two-cm-families) with the same column degrees. Write this target as the kernel of $(a,c)$ to $\mathcal O_L(1)$, where $a,c$ have degrees one and two. The other target is the kernel $K$ of the [alternating resolution](#an-alternating-resolution-with-one-fixed-row), now with single column $\mathcal O(-4)$.
3. At a proper complementary section there is no saturation gain. The primitive kernel on the positive side is $I_{L/S}(-1)$ on a plane $S$ containing $L$. The test on the twisted primitive dual uses $D_{L/S}(2)$, exactly as for the [marked cubic](#the-three-extra-families). Thus one missing point gives the first matrix. The canonical pair gives the coprime target and the full fibre off the line gives $K$. There is no gain-one branch of $K$. For stability it suffices to exclude splitting over a finite-colength subsheaf, by the nonzero class of the pulled-back extension and depth. The kernel has characteristic six. For a full section, a residual degree of one after omitting a hyperplane already gives strict inequality. For the coprime target $H=0$ gives the destabilizing quadratic graph ideal. If $Q$ is divisible by $H$ then $H$ must vanish on $L$, since $a,c$ are coprime. This is precisely the allowed proper limit.

There is no additional intrinsic loss on the nonplanar skew or ribbon family. In twist five the ordinary and covering-coordinate summands on the two lines have dimensions twelve and four, and the remaining line bundle on the graph has four values supplied by the cubic multiples of the quotient. Thus the support has dimension $60-12-4-4=40$. The generated pencil cases use the same restriction proofs as at rank six, since the nonplanar first-loss ideal is generated through degree five and the second loss is unmarked.

Here is a direct count per graph, checked by `marked_middle_five` in [octic_five.py](octic_five.py).

* The first matrix has linear Euler number four, first quadratic rank five after the shifts and second column rank $31+20-10=41$. The dimension is $3+4+40=47$. Before deleting zero determinants the mark killing the graph ideal contributes $15e\cdot40$. Otherwise the complement of the conjugate transform in the blowup has Euler number $e$. Off a plane through the point the free generator value is fixed, while on it one condition is imposed on the first quadratic. This gives $(5+3\cdot4)e\cdot40$. On the conjugate transform this condition disappears, giving $2\cdot4\cdot5\cdot40$. The second column always imposes one condition because degree four generates the ideal. The gross count is $40(32e+40)=-377\,280$.
* In the ordinary negative chart write $I_C=(H)+fI_L$ with $H$ linear through $L$ and $f$ quadratic. The second ordinary plane normal multiplied by $f$ and the generator $H$ give the residual complete intersection of degrees one and three. Off a vertical pair the [deleted and restored calculation](#the-deleted-and-restored-marked-counts) applies since both sets of multiples separate the pair. There are $2\cdot6=12$ ground choices. At a vertical pair over the projected line the normal images from $f I_L$ are killed by the graph equation, so their constant multiples suffice. Quartics multiplying $H$ separate even the full fibre. Elsewhere a further miss requires the image of $H$ to be zero, hence the pair is over the plane off the projected line. This gives one extra direction per ground choice. Thus the net restoration is $12(2+1)=36$.
* On the coprime target the point cut by $a$ on $L$ has two choices in Euler number. The first linear entry must pass through it, and there are five affine coefficients in the first quadratic after shears. The next column has rank $36+20-6-10=40$, giving dimension $1+2+5+39=47$. For a zero determinant the first entry must contain $L$ and its partner must be its multiple. The lifts of the multiplier are affine. The second lower entry must vanish on $L$, leaving six choices modulo the first. Thus this target contributes $2(3\cdot40-2\cdot6)=216$.
* The alternating kernel has $4\cdot20-4\cdot10+4-4=40$ sections after twisting by four, with no higher cohomology. The last subtraction uses the generated quotient $\mathcal O_L(3)$. As in rank three the six-dimensional kernel germ lifts and the total dimension is $6+39=45$. The skew and ribbon choices give $2\cdot40$ and the proper plane and point give $2\cdot1\cdot(40-6)$. The subtraction here is $h^0(I_{L/S}(3))$. This gives 148.

The three CM targets are smooth by the earlier lifting proofs, which require exactly the displayed cohomology and the column restriction surjections. All have odd dimension. The candidate correction is consequently
$$
 -29\,504\,(-377\,280+36+216+148)=11\,119\,467\,520 .
$$
This reproduces the [two-orientation formula](#complementary-contributions-at-the-next-loss-flag-g). What needs checking for the sign are the marked germs, especially two marks of opposite kinds.

### One mark in the two moved families

For the complementary first matrix the mark killing $I_L$ has the four-variable pairing, smoothed to the coprime target. For a nonzero ideal value use the blowup as for the [marked cubic](#a-marked-matrix-at-the-conjugate-graph). The second column supplies one equation everywhere. The other pairs the free generator value and the two strict sections with three free coefficients, giving rank six. Its general singular point has $H$ through the projected point, $Q$ singular there, and the high lift vanishing in the conjugate direction. The two-line smoothing lifts as before. The first-loss curve has 41 quintic supports and its extra value cuts this to 40. At a proper limit the same equations apply, since the point and the linear and normal coefficients remain free in the parameter space before the pivot restrictions.

For the ordinary moved curve with ideal $H I_L+(Q)$ use the positive chart. Near a simple contact write $L=(u,y)$, $L'=(v,y)$ with $v=u+\theta(t)$, and $Q=uvR+yT$. A support has form $H A+QB$, where $A\in I_L(4)$ supplies both normal coefficients $A_y,A_u$ independently. The relations for a point are
$$
 H b+B a=0,\qquad -u x-T b+A_y a=0,\qquad y x-vR b+A_u a=0 .
$$
With $a$ a unit they evaluate. At $a=b=0$ normalize $x=1$ and eliminate the two normal coordinates, leaving the rank-four pairing. At $b=1,a=0$ eliminate $H,T$. The last equation gives the rank-six pairing at $y=v=x=R=A_u=a=0$. Off a contact use the same normal frame on $L'$ with $u$ a unit, or generation of both ordinary normal coefficients on $L$. These are precisely the two [one-mark limits](#one-mark-on-the-moved-curve), using the relative dual for the positive chart. In either orientation the singular dimensions are $n+3-h$ at rank $h=4,6$, with smoothing dimensions $47,45$ respectively.

### The forward equations with two marks

Now $H$ contains $L$. Use a second ordinary normal $Y$ and write
$$
 I_C=(H)+fI_L,\qquad P=HA+Y f g .
$$
Here $f,g$ are quadrics in the plane and $A$ is a quartic on the cover, including the covering coordinate. One can retain arbitrary polynomial lifts by varying $A$. In particular $f$ is nonzero modulo $H$ but $g$ can be zero. In the contact frame write $H=uvD+yE$ and $Yg=uvR+yT$. The square presentation of the positive hull gives
$$
 f b+A a=0,\qquad y x-vD b+vR a=0,\qquad u x+E b-T a=0.             \tag{1}
$$
Nonzero local frame factors and changes of $b$ by multiples of $a$ are allowed. The two last rows with $a$ normalized to one are exactly the point equations of the *opposite* ground ideal $(H)+gI_{L'}$ with normalized first value. Indeed in this notation the values on the two generators of $g I_{L'}$ are the two unknowns in these rows. The syzygies use $H$ and $Yg$. When $g=0$ use the same equations before requiring a nonzero quadric, on the full affine space of coefficients. The first equation independently evaluates by the quartic $A$ on every pair. Hence in this chart the [two-point tests](#two-marks-on-the-ground-curve-away-from-a-full-fibre) and [full-fibre identity](#the-full-fibre-at-the-graph) apply to the opposite ideal, including at the origin of the space of $g$. Their gradient variables come from ordinary first jets with no division by a coefficient of $g$. The one- and two-mark limits now go to the complementary first matrix and the coprime or alternating target.

For the other cyclic charts the following details describe the possible loss of rank.

* If the top value of $a$ vanishes and $b$ is a unit the first equation uses $f$. At $a=0$ the two normal rows give the strict plane chart, with the plane-direction and movement tests of the [two-mark argument](#two-marks-on-the-ground-curve-away-from-a-full-fibre). Explicitly, on $L$ one needs both plane normal coefficients zero, exactly the singular plane at a contact. There $D$ is a unit, the first normal row uses $v$ and the other uses the plane parameter. On $L'$ away from the contact one uses the ratio $x$ and the nonzero transverse plane derivative. Off the line there is the ordinary plane incidence. At a node off the line the plane parameter and Hessian along the nonzero tangent supply the two values. An additional nilpotent $a$ can also use the constant of $g$ there. A branch fibre over the line with $a$ a nonunit and $b=1$ is impossible. It would require $E=0$ at the contact and the linear coefficient of $vD$ would be nonzero in the second row. Off the line the vertical case is described below.
* With $x=1$ and $a,b$ both nonunits the last two rows solve for $y,u$. If $a=b=0$ throughout the algebra this is the canonical divisor on $L$. In the first row $A,f$ take independent values and first jets there. If either image has nonzero first order, use the [centered algebra calculation](#the-point-equations-and-the-single-reverse-direction). The two underlying displacements are solved in the framed algebra before taking a tangent coordinate. For a nonvertical pair use the ordinary jets of $f,A$ and for a vertical pair with $a$ nonzero to first order use the additional quartic jet of $A$. This gives the single rank-four test. The singular locus has a dense open with one canonical value and a free second mark, by varying the separation in the centered formula.
* At a branch fibre in this last chart with $a=0$ throughout, the third equation requires $E$ a unit. Take $H=y$ and the independent ordinary normal $uv$ after a change of frame. Then $b=-u$ and (1) becomes
$$
 y+vga=0,\qquad Aa-uf=0 .
$$
Use $t+du, X=x_0+ju=uv$ as plane coordinates and write $v=u+\rho$ after rescaling as in the marked cubic. Equivalently choose the ordinary normal by subtracting the branch restriction to the line and solve the first equation for the remaining ordinary coordinate. One can keep $f,g$ as functions on the plane in these coordinates. To see the freedom here, choose the extension of a plane coefficient off $H=0$ using $X,t$. Changes divisible by $H$ are absorbed by the unit row or by $A$. The first row solves for $y$ at $a=0$, so $A_0,A_1$ remain independent by the quartic evaluation. Write $a=p+qu$ and $f_1=jR'+dS'$. Eliminating $f_0$ gives precisely
$$
 p A_0+x_0(q A_1-jR'-dS')=0 .                                \tag{2}
$$
This coefficient calculation is checked by `low_vertical_pair`. The two derivatives $R',S'$ vary independently on the plane. If the projective quadric is singular there, scaling its coefficients removes no first jet. Otherwise the expression in parentheses is already regular at a zero with those derivatives nonzero. The same calculation covers a reduced fibre with $x$ a unit on both lifts. There one may use ordinary plane coordinates and an algebra generator $u$ taking values zero and a unit, with $uv$ the second normal. The two algebra structure constants are obtained from the two lift values. This uses only the étale double-cover frames at the two points.
* Off the line the local ideal is $(H,f)$. Eliminate the value of $H$ on the algebra using the normal coordinate, keeping the two projected plane differences and the two free coefficients of the generator image. When the marked ratio is zero the remaining equation after eliminating the constant of $f$ pairs the two plane differences with two plane derivatives and the two ratio entries with the two values of $A$. This is the vertical rank-eight pairing. If the other generator is a unit use the opposite chart. Over two distinct lifts above the line the cases of a common unit $x$ or $a$ have already been treated. If neither is a common unit, in the smooth plane frame one lift uses $x=1,a=0$ and the other $a=1,x=0$. The two quartic values vary independently. With the canonical value on $L$ and the ambient value on $L'$ this is the mixed test below. With the assignments exchanged the independent variations of $f,g$ give regular equations.

In (2) put $R_0=q A_1-jR'-dS'$. The gradient ideal is $(p,A_0,R_0,x_0\,\partial R_0)$. Its two reduced components give the free mark with a single miss and the singular conic with a vertical mark. The latter is general off the projected line. The proof and formal reduction are those of the [degree-five full fibre](#the-full-fibre-at-the-graph). The ranks four and eight give singular dimensions $n+5-4,n+5-8$ with smoothings of dimensions $n+2,n-2$. In the low orientation use the relative dual of the two-line limit. The high supports lift since $A$ separates the fibre and the nearby skew family has the required 40 sections. In the opposite orientation use the alternating kernel. At two pure misses on the same side both coefficient pairs vary on the divisor. The simultaneous deformation to the coprime quotient and the [cyclic double-point reduction](#a-cyclic-double-point-with-two-missed-values) apply, with the high restrictions supplied by the two actual columns.

### A mark of each kind at distinct points

The only new pair of singular equations at distinct points consists of the canonical quotient at $p\in L$ and the opposite one at $q\in L'$. They require
$$
 f(p)=A(p)=0,\qquad g(q)=A(q)=0 .
$$
Each uses a four-variable pairing, and their eight transverse coordinates are independent. In particular $A(p),A(q)$ are independent even over the same base point. If one of the marks is regular the corresponding equation and reverse variable are eliminated. For distinct projections the ordinary coefficients separate the marks. At a regular point needing a plane motion off the projected line, the incidence with a prescribed plane has smooth dense open and its node is smoothed by the plane parameter, independent of the two pairing values at the other point. Thus the single-miss locus is the closure of that with its other point free. For a common projection the preceding fibre charts apply.

Write the two reverse variables as $s,t$. As in the separate-mark proof the potential takes the form
$$
 s Q_1+t Q_2+st\,R,
$$
where $Q_i$ are the two pairings. At zero transverse coordinates and zero reverse variables, $R$ measures the obstruction at the second point to moving in the first reverse direction. This follows by differentiating the second reverse equation. First-order changes of the forward coordinates give zero in that equation at its singular point. We compute this scalar, including its order of vanishing.

Let $l$ cut out $p$ on $L$ and choose a linear lift $B$ of $f|_L/l$. Write $A=lZ+C$ for a cubic $Z$ and $C\in I_L(4)$. On a disc with coordinate $\epsilon$ use
$$
 H_\epsilon=H+\epsilon B,\qquad Q_\epsilon=H_\epsilon l-\epsilon f,\qquad
 P_\epsilon=H_\epsilon C+Q_\epsilon Z+Y f g
            =H_\epsilon A-\epsilon fZ+Y f g .
$$
The moving ideal is the kernel on $(H_\epsilon,f)$ of the map to the graph with values $\epsilon,l$ in a local line frame. It has special fibre missing the value of $H$ at $p$ and gives the canonical positive deformation on taking the relative dual. The parameter is first order in the reverse direction, including when $f$ vanishes identically on the graph. For a local verification the image on the graph times the disc is the ideal $(\epsilon,l)$. Its first Ext into that smooth surface is the reduced point on the central fibre, by the two-generator resolution. The complete intersection quotient is relatively CM. On the Gorenstein three-dimensional family of supports it follows that the ideal of the moving curve has first Ext into the unit equal to this reduced point and higher Ext zero, by the two exact sequences with the complete intersection and the support unit. Dualizing the resulting triangle once more gives the same first Ext for the relative dual. In particular its point defect is killed by $\epsilon$, with no thickening. In the one-point presentation the last reverse entry generates this defect ideal on the disc after the regular rows have been removed. Equivalently, if it vanished to second order the point quotient chart would hold over the dual numbers, and the defect would be flat over them. Thus the computed obstruction has the normalization of a reverse coordinate up to a unit.

Away from $L$ near the second point the two equations use $H_\epsilon,f$ and the support coefficients $A,Yg-\epsilon Z$. The perturbation of the missing equation is $Z(q)$ divided by the graph equation $u(q)$ up to a unit. Indeed multiplying the last two rows of (1) by the two normal coordinates gives the equation $H b-Yg a=0$. At $q$ its missing row is multiplied by $u$ up to the nonzero change of the two ordinary normals. Normalize the sheet equation $u$ to be the covering coordinate minus its value on $L$. Write $c$ for the coefficient of this coordinate in $A$. Since $A(q)=0$, one has $l(q)Z(q)=-c\,u(q)$. Hence the remaining mixed coefficient is, up to a unit, $c/l(q)$. The computation extends to a contact with distinct projections by the same normal frame, since the cancellation is before evaluation. The formula for the perturbation uses $H_\epsilon,f$ themselves and needs no division by $f(q)$ or by $B(p)$.

For distinct projections $c$ is free after the two ordinary values of $A$ have been chosen. For equal projections with distinct lifts solve the second value of $A$ for $c$ instead. The extension of $c/l(q)$ is then the divided difference of the restriction to $L$ divided by a unit, with its first derivative free. In both cases the mixed coefficient is a coordinate at every zero. A unit case would also be regular after a change of reverse scale. In the coordinate case use $R$ itself in place of that coordinate in the potential. For instance give weight two to each reverse, weight minus one to each transverse variable and weight minus four to $R$. The fixed potential vanishes, proving the sign at the mixed pair. This argument does not require the two marks to smooth simultaneously to a CM sheaf.

### The split pair in degree five

Use the [split trace coordinates](#the-split-length-two-module). Write $L_0,d_0,z_0$ for the three-vectors of lower entries, diagonal differences and upper entries. Use $\det(L_0,d_0,z_0)$ for the trace up to a nonzero scalar. The remaining relations to first order in reverse variables can always be computed modulo commutators since those are the trace gradients. For all three choices of two independent generator values take them as basis vectors. An affine change of root coordinates or a smooth redundant lift of an ordinary form is harmless.

First let $x=e_1,a=e_2$. In the smooth-plane coordinates $H=y$ the two rows after eliminating $b$ are $y e_1+v g e_2$ and $-u f e_1+A e_2$. Eliminate the first component of the former and the second component of the latter. The remaining components have the form
$$
 L_0\cdot Y_0+p q,\qquad z_0\cdot C_0+\alpha\beta .              \tag{3}
$$
In the first take $p=v_{22}$, $q=g_{22}$ and in the second $\alpha=-u_{11}$, $\beta=f_{11}$. At a double miss the two sheet motions are independent by simple contact. Here $Y_0$ has nonzero value $dy$ and $C_0$ varies in all three directions by the first jets of $A$.

For a singular plane use $H=uv+yE$, $Y=y$, with changes of local frame as above. Write $b=(b_1,b_2)$. The relations become
$$
 y e_1-v b=0,\qquad u e_1+E b-g e_2=0,\qquad f b+A e_2=0 .
$$
Eliminate the first entries of the first two equations and the last entries of the last two. Now take $p=-v_{22}$, $q=b_2$, $\alpha=f_{11}$ and $\beta=b_1$. The first gradient is $dy-b_1\,dv$ and the second again uses the full quartic jet. At a single miss one only needs the pair associated to that row. For example $v_{22}$ is independent of the solved $u_{11}$ at a contact. If $v=0$ and $u\ne0$ the two equations use the smooth transverse plane frame instead.

Here are the details of the formal test for (3). Use a determinant-preserving basis change to make $Y_0$ the second coordinate vector. The free variables $C_0$ can still be used since the basis change only involves the other normal coefficients. Let $t,s$ be the two reverse entries. After normalization the first-order model is
$$
 W_0=\det(L_0,d_0,z_0)+t(L_{0,2}+pq)+s(z_0\cdot C_0+\alpha\beta) .
$$
An arbitrary mixed error $tsJ$ can be absorbed exactly in this expression. Shift $L_{0,2}$ by $sJ$ and compensate the induced determinant term by changing $C_0$ by $-J(d_{0,3},0,-d_{0,1})$. This is an invertible formal coordinate change even for a constant $J$ and is checked in `low_vertical_pair`. At reverse order two do this before reducing the pure powers. Later mixed shifts change the forward variables only in positive reverse order.

For a pure $t^j$ use the constant-vector split argument modulo the second equation of (3). The required vanishing on $d_0\times z_0=0$ and $d_{0,2}=z_{0,2}=0$ now includes the equation $z_0\cdot C_0+\alpha\beta=0$. This ideal is reduced and the simple distinct-point test is dense. Indeed the collinear vectors in the coordinate plane have an integral coordinate ring by the minor parametrization, and adjoining $\alpha,\beta$ with their product equal to a nonzero element again gives a domain, by embedding into the Laurent algebra in $\alpha$. Generically the second relation eliminates a regular pair. The coefficient therefore vanishes by the single smoothing. Multiples of the extra equation are removed by changes in $s$ of order $j$. For $s^j$ use the free-gradient version with vectors $d_0,L_0$ and $C_0$, now adjoining $pq=-L_{0,2}$. The same domain argument applies. The changes preserving the determinant or shifting a vector along the other two can introduce mixed terms of the current order. Remove these by the mixed shift. This proves reduction at every order, with the transverse elimination at a general distinct pair made after each finite step as in the split proof above. The circle weights can be taken as two on both off-diagonal vectors, minus four on the diagonal differences, minus two on the reverses and one on the four scalar factors. The gradients have weight zero. This also covers a single missed equation by the original split calculation.

Next let $b=e_1,a=e_2$. Off the projected line the normal equations reduce to a single ratio and the plane incidence, whose differential is onto with the plane parameter. On $L$ away from a contact the plane has nonzero normal derivative, incompatible with the $b$-only value. On $L'$ in the smooth frame solve $x$ using $u$ a unit. The remaining row is the first of (3). In the other frame use $x=x_1 e_1+x_2 e_2$ and the equations $y x-v e_1=0$, $u x+E e_1-g e_2=0$. Use the transverse motion $v-x_1 y$ in the first component and the plane parameter and $g$ in the next two. The remaining equation is the constant-gradient case with pair $y_{22},x_2$ and gradient $x_1 dy-dv$. The two entries of the last row use $f,A$ as usual.

Finally let the ambient value be zero at the split point, so $b=e_1,x=e_2$. It requires a contact with $E=0$ in the second frame. Write the varying $a=(a_1,a_2)$. The equations are
$$
 y e_2=v e_1,\qquad u e_2+E e_1=g a,\qquad f e_1+A a=0 .
$$
Four entries use the three point translations and $E$, and another uses the constant of $f$. Choose the first two base coordinates to be position along the line and $y$, and take $u$ for the third. The last equation to first reverse order is
$$
 L_{0,1} B_1+L_{0,2} B_2+L_{0,3}a_1 c +a_2 D_0 ,              \tag{4}
$$
where $c$ is the covering coefficient of $A$. Here is an explicit reason that there are two free ordinary derivatives. Modulo commutators the first two equations give
$$
 (H-a_1 y g)e_1=y g a_2 e_2 .
$$
Solve the ordinary hypersurface on the left for the remaining ordinary normal, since its derivative there is a unit. Reducing the ordinary part of $f+a_1 A$ on $e_1$ leaves two independent first differences $B_1,B_2$ from the quadric. The reduced multiple of the right side is included in $a_2 D_0$. The coefficient $D_0$ is free by variation of the constant of $A$. The remaining term in $u$ gives exactly the third entry of (4). In particular one cannot assume three independent first differences of the plane conic.

For the reduction of (4) put $C=(B_1,B_2,a_1c)$. Terms involving either of the first two lower entries, $a_2,D_0$, or the third lower entry times $a_1$ or $c$, are removed by the corresponding gradients at each order. The third lower entry times $B_i$ is removed by a shear adding the third coordinate to coordinate $i$ simultaneously on all three trace vectors. This preserves the determinant. With a factor $L_{0,3}$ the minor gradients also dispose of the first two entries of $d_0,z_0$. Thus two vanishing tests suffice.

1. With $L_0=0$ use the minor and scalar-product ideal for $d_0,z_0,C$ in the [split proof](#the-split-length-two-module). Substituting $C_3=a_1 c$ preserves integrality by the same adjoining-product argument. General distinct points give a single smoothing. The minors and scalar products are removed by the changes in that proof.
2. With $L_{0,3}\ne0$ the three trace vectors are vertical and $B_1=B_2=a_1=c=a_2=D_0=0$. Generically the points are distinct lifts over a point off the line. In fact $y$ takes the value $L_{0,3}$ up to a unit, both first derivatives of the plane conic vanish and the support coefficient vanishes at the two lifts. In the trace eliminate two transverse pairs using $L_{0,3}$ as a unit. In the remaining equation (4) there are four transverse pairs, with $L_{0,3}$ the unit coefficient of $a_1c$. This is precisely the vertical rank-eight smoothing to the two-line residual. Thus each subsequent correction vanishes there too.

After the first test all remaining terms have the third lower entry as a factor, and after the second they lie in the stated removable ideals. This completes the formal reduction. Give the lower vector weight minus two, the diagonal and upper vectors weight one, the reverse weight two and $a_2,D_0$ weight minus one. The remaining coefficients have weight zero. As in the original split test the fixed potential vanishes, and the number of eliminated variables has even change. These checks give the common odd sign at the marked intersections and establish
$$
 \overline\Omega=2\,320\,024\,427\,520+11\,119\,467\,520
               =2\,331\,143\,895\,040 .
$$

## Rank two with two generated sections, flag G

Consider these three quadric coefficients. The incidence sums are the original ones in [low_rank.py](low_rank.py). The tests `quintic_two_columns` and `sextic_two_columns` implement the complementary target calculation below. [verify.py](verify.py) reconstructs the ordinary factors from rank ten and the small-curve counts from the primitive series.

| Model | $d$ | $i$ | $j$ | $\chi$ | $\overline\Omega$ |
|---|---:|---:|---:|---:|---:|
| X5 | 2 | 2 | 5 | 8 | $-106\,923\,470\,750$ |
| X5 | 3 | 1 | 4 | 8 | $-14\,310\,768\,375/4$ |
| X6 | 1 | 2 | 4 | 6 | $-1\,029\,182\,382$ |

### Recovering a two-column presentation

Write $s=m_1$, $j'=k-d$ and let $F$ be the positive hull. Its slope is $-k+d/2$, and the slope of $G=F^\vee_P(1)$ is $-d/2$. Suppose $F$ has no unit. The projection lists have no profile at smaller cost. Hence the sheaf is CM and all the allowed profiles have zero slack. The plane bundles of the successive factors are as follows, with $V=\Omega^1_{\mathbb P^2}(1)$ and $a[n]=\mathcal O_{\mathbb P^2}(a)^n$.
$$
\begin{array}{c|l}
 (k,d)&\text{factors}\\ \hline
 (5,2)&-1[3],-2[3],-3[2],-4[2]\\
 (5,3)&-1[4],-2[2],-3[2],-4[2]\\
 (3,1)&-1[2],-2[2],-4[2]\quad\text{or}\quad V,V(-2),-4[2].
\end{array}
$$
This uses the minimal plane bundles from the Euler sequence and the zero discriminant trivial bundles after twisting. The factors give $h^1 F=0$, $h^2 F=2s-2$, and $h^0G=2$ by finite duality. In the last equality dualize the plane bundle and twist by $-4$, starting with the dual of the last quotient.

Use both classes of $\operatorname{Ext}^1(F,\mathcal O_X(-1))=H^0(G)$ to form the extension
$$
 0\longrightarrow\mathcal O_X(-1)^2\longrightarrow A
       \longrightarrow F\longrightarrow0 .
$$
The two sections generate $G$ at the generic points of its support. Otherwise their image has surface degree one, hence is supported on a primitive hyperplane. Its degree there is at most $\lfloor j'/2\rfloor=1$ by semistability. A nonzero section in degree zero gives the unit and in degree one gives a graph with at most its single canonical section, since the degree-one curve is rigid and its dual quotient has negative twist. Saturating cannot supply two sections. This argument also treats a repeated supporting plane. Thus the extension is torsion-free. At each generic divisor this follows by dualizing over the discrete valuation ring, and higher-codimension torsion would map to a smaller-dimensional subsheaf of $F$.

There are at least two independent maps $A\to\mathcal O_X$ since $2s-h^2 F=2$. Any two independent maps have nonzero wedge. Otherwise their common saturated line in $A^\vee$ would have positive degree and map into $\mathcal O(1)^2$. After taking the double dual it must be $\mathcal O(1)$ by Picard rank one. This would give a constant relation between the two extension classes, which are a basis. Consequently the wedge is a nonzero constant. We recover
$$
 A=\ker[\mathcal O_X^2\longrightarrow W],\qquad \deg W=j',\qquad \chi(W)=2 .
$$
There is no finite subsheaf of $W$ by depth, and the two generator images are independent since $H^0(A)=0$. This also proves uniqueness of the free target up to basis.

Use the [generated pencil classification](#the-pencil-and-its-quotient). At degree two the possibilities are a conic with its intrinsic degree-one bundle, two line units, or on X6 the double elliptic residual with a degree-two line bundle. The two units may be copies on one line. At degree three on X5 they are a twisted cubic with its intrinsic degree-one bundle, a line and a conic with their units, or the plane elliptic residual with a degree-two line bundle. The two sections in each case generate $W$. Write $E$ for either elliptic residual and $L=\mathcal O_E(1)$.

### Stability and lifts of the two columns

The two columns in $H^0(A(1))$ must span a plane of nonzero determinant. The resulting sheaf is CM by depth. To test rank-one subsheaves enlarge $F$ to the cokernel $B$ of the same matrix in $\mathcal O_X^2$. The saturated quotient of $B$ by a primitive subsupport is generated and has nonnegative degree on its plane. If it has positive degree with two sections it has degree at least two, already sufficient for strict stability. A generated quotient with one section is the plane unit. Such a quotient comes from a constant row, and its complementary column direction maps to $W$. More explicitly the projected row is proportional to the plane equation, so after column changes the kernel in $B$ is a hyperplane unit. Its intersection with $F$ loses the degree of the image of the corresponding generator in $W$. This is the entire degree for a line bundle on an integral curve.

For two line units each individual loss of one gives equality, including the characteristic $s-1$. Thus the allowed planes have both projections nonzero for different targets. For identical targets this is the equal-dimension semistability test for the two-by-two linear matrix. A zero determinant would require a constant direction, excluded for identical targets and impossible for different ones with both projections nonzero. The latter assertion uses that two distinct lines have fewer than two common hyperplanes. At a line and conic the direction losing just the line is destabilizing. Thus projection to the two-space of equations of the conic plane is injective, and the other map must be nonzero. Conversely these tests exclude every destabilizing primitive subsupport.

The free target lifts with $A$ because $\operatorname{Ext}^1(A,\mathcal O_X)=H^1(W)^*=0$. The line and conic supports and the twisted cubics are rigid, and on the two elliptic supports the single smooth parameter is the line bundle. The plane cubic is recovered as the residual of its rigid conic and the sextic elliptic curve as the residual of its rigid graph. These are also infinitesimal identifications by lifting the linear equations of their spans. For a repeated line use $\operatorname{Ext}^1_X(\mathcal O_R,\mathcal O_R)=0$. The two sections give a basis of $H^0(W)$ and have no further parameters after changing basis. Except at $W=L$ on the sextic, multiplication by linear forms is onto $H^0(W(1))$. This follows from the generated pencil sequence, including for the plane elliptic cubic where $\deg(LW^{-1})=1$. Hence $H^{>0}(A(1))=0$. The negative line columns lift with $F$ since $\operatorname{Ext}^2(F,\mathcal O(-1))=0$, and the space of columns lifts over these smooth target families. In particular these are full deformation charts, including the stack charts at equality.

### The fixed counts and the ordinary marked limit

The usual column space has dimension $2s-2-j'$. In the rational integral cases take its two-planes. On the twisted cubic this gives ten. On the quintic conic it gives $15-2$, removing the planes with a fixed constant direction and both equations vanishing on the conic. On the sextic conic it gives six. For a fixed direction, only one ordinary linear form vanishes on the twisted cubic or sextic conic, so there is no such deleted plane. The line and conic give all nonzero maps from a two-space to a three-space up to scale, contributing $-6$ per pair. For the two line targets use the [fixed-polynomial logarithm](#isolated-quadric-calculations-flag-l2), with distinct and identical contributions $-a^2(a-1)$ and $\overline K_{a,2}$ respectively for $a=s-2$. In particular the latter values are $-21/4,-1/2$ on X5 and X6. The plane elliptic Picard family on X5 has constant column and deletion ranks, so integrates to zero.

For $d<k$ use the conjugate ideal chart as in the [small-curve argument](#small-curve-ideals-flag-i). In the ordinary sector the low factor is the rank-ten value divided by its signed support multiplicity. There is only one possible excess. In the pencil $(h_1,h_2)$ let $C$ be the ground curve and $J$ the residual. In order down the table, $J$ is the elliptic cubic, the conic or the elliptic double cover of a line. The ideal of $C$ modulo the pencil is a line bundle on $J$. Its canonical generator has degrees two, three and two respectively. On a length-$i$ divisor of $J$ the quadrics miss exactly one value. For the two elliptic cases only constants multiply the remaining generator and in the conic case there is no such multiplier. All other quotients evaluate. Indeed the plane generators admit arbitrary linear multiples separating pairs on X5. On X6 in the graph case they have ordinary linear multiples. On a vertical pair a nonzero image of the weight-two graph generator together with either independent linear image suffices. If all the images are proportional by constants the Koszul relations and the nonconstant graph equation on that fibre force the linear equations to vanish and have zero image. This leaves precisely the divisor quotient on $J$. At smaller remaining lengths the other quintic curves need only the quadrics through two skew lines at a single point, or unmarked restriction, as in the low calculation.

The integral of this excess is zero on the two elliptic symmetric squares and two on the conic. To check the sign use the remaining generator as unit at the missed quotient. Two normal displacements to $J$ eliminate its two relations. The remaining support equation eliminates $i-1$ values and gives the perfect pairing of the two pencil images against the two linear coefficients on the divisor. These coefficients restrict independently, including at a double point on the sextic elliptic curve when its projection has length two. For the exceptional double-cover divisors on that curve an additional argument is given below.

At a general singular flag the support is $h_1 U_2-h_2 U_1$ with both $U_i$ vanishing on the divisor. Let $l$ cut it out, and $b$ be a second generator of $W=\mathcal O_J(\mathrm{div}(l))$. Write $U_i|_J=l t_i$ and take $a_i|_J=-b t_i$, possible by linear restriction. Then the matrix with columns $(h_i+\epsilon a_i,U_i)$ and quotient row $(l,\epsilon b)$ gives the smoothing. At zero its image on $J$ has the value of $l$ and one extra value at each zero, by the flat ideal $(l,\epsilon)$. Killing the first image leaves the positive dual of the curve ideal, and the extra values remove precisely the marks. This is the same local residual identity as for the [one-mark octic](#a-mark-on-the-conjugate-graph). Taking the relative dual gives the negative ideal limit. In the elliptic cases use a general divisor with two distinct projected points. With $V=m_2-2d+P(d)$ the singular dimension is $i+V-(i-1)-2i-1$. The smooth column families have dimensions seven, eight and five, respectively, exactly one greater. This proves the regular sign off the exceptional sextic divisors.

### The exceptional double-cover divisor

At the rank-two graph on X6 use the ideal $(h_1,h_2,g)$, with $g$ the weight-two graph equation. The support equation is $h_1U_1+h_2U_2+\lambda g$. Work near a full fibre in $J=E$. Use a centered cyclic basis $1,\xi$ with $g=\gamma+\xi$ and $\xi^2$ scalar. This basis works because the graph equation is nonconstant on the fibre. Normalize the generator images to $(\alpha,\beta,1)$. The relations include $h_1=g\alpha,h_2=g\beta$. The third is the residual monic quadratic equation shifted by the two normal coefficients times $\alpha,\beta$. It solves for the two structure parameters $\gamma,\xi^2$ at the fibre. Indeed modulo the normal equations it is the ordinary quadratic defining $E$ on the projected line, with linear coefficient of the centered generator equal to $2\gamma$ plus a function of the line coordinate, and constant coefficient having derivative one in $\xi^2$. Thus the remaining coordinates are the four images and the two entries of the line coordinate $t_0+d\xi$.

Use $X=(x,y)=((h_1)_1,(h_2)_1)$ in place of $\alpha_0,\beta_0$. Here $(h_1)_1=\alpha_0+\gamma\alpha_1$ and likewise for $h_2$. Eliminate $\lambda$ by the scalar equation. The remaining equation is
$$
 \alpha_1\big((U_1)_0-\gamma(U_1)_1\big)
 +\beta_1\big((U_2)_0-\gamma(U_2)_1\big)
 +x(U_1)_1+y(U_2)_1=0 .
$$
Each last coefficient is the sum of its line derivative times $d$ and its two normal derivatives times $x,y$. The ordinary linear forms give arbitrary coefficients. In a redundant frame the single Koszul shift of the $U_i$ removes just the skew part of the matrix of normal derivatives. Thus this is a rank-four pairing $Q_4$ plus
$$
 q=d\,X\cdot u+X^t M X,
$$
where $u$ is a free two-vector and $M$ a free symmetric two-by-two matrix. As usual the projective scaling can be retained as a smooth parameter.

On $X=0,u=0$ the general point with $d\ne0$ has the rank-eight pairing and the dimension-five smoothing above. On $X=0,d=0$ a general point has $u\ne0$ and $D=w^t M w\ne0$, where $w=(-u_2,u_1)^t$. The rank is seven with the four other variables included. Here $W=L$ and the smoothing above uses the extra column direction since the two restrictions of $U_i$ are not both zero. Its dimension is six. Indeed the plane now varies in a five-space and can be taken to project nontrivially onto the extra direction. It has the smooth six-dimensional germ described below. The singular dimensions are four and five respectively.

For completeness the order argument in the one reverse variable $\tau$ needs care because the gradient ideal at the intersection need not be reduced. Divide by $\tau$ and eliminate the transverse $Q_4$ variables by the formal Morse lemma with parameters. Suppose the first remaining additional order is $\tau^j$, $j\ge1$. The constant in $X$ vanishes for $u=0$ and for $d=0$ by the general smoothings just proved. Its coefficients are therefore in $(d u_1,d u_2)$. Remove them by changes of $X$ at order $j$, using the linear term in $q$, and remove terms quadratic in $X$ by changes of $M$. A term linear in $X$ with coefficient divisible by $d$ uses a change in $u$. It remains to remove $\tau^j R\cdot X$ with $R$ evaluated at $d=X=0$.

At general $u,M$ in the second component eliminate $X,d$ by their transverse derivatives. At order $2j$ the change in the restricted critical value from the linear term is $-(R\cdot w)^2/(4D)$. All other contributions at that order are regular. Indeed the new transverse displacements begin in order $j$, and the terms at intervening orders have zero contribution from such a displacement through order $2j$. The restricted critical value vanishes by the dimension-six smoothing. Hence $D$ divides $(R\cdot w)^2$. It is reduced, being a primitive linear polynomial in the three entries of $M$ with coefficients $u_2^2,-2u_1u_2,u_1^2$. This gives divisibility by $D$ itself, also locally on the degeneracy locus by reducedness. Now shift $X$ by a multiple of $\tau^j w$ to remove the projection onto $w$ without affecting $d X\cdot u$. The remaining vector is a multiple of $u$ by the two-variable syzygy, and is removed by a change of $d$. These operations have no poles at $u=0$. Iteration gives $\tau(Q_4+q)$. Give the four pairing variables, $X$ and $d$ weight one, $\tau$ weight minus two and the other coordinates weight zero. This proves the regular sign throughout the double-cover divisor.

### The elliptic potential on X6

To finish the complementary count we derive the exceptional column germ. Put $W=L=\mathcal O_E(1)$ on the sextic elliptic residual. The plane of columns now lies in the five-space
$$
 V_5=V_4\oplus\mathbb C,\qquad
 V_4=H^0(I_E(1))\otimes\mathbb C^2 .
$$
There is one extra skew relation and one missing value in $H^1(A(1))$. For a single column consider the cyclic deformation chart for $\mathcal O_X(-1)[1]$ and $A$. The shifted groups give five forward arrows and one reverse. There are no negative or off-diagonal degree-zero maps, by $H^2(A(1))=0$ and the sheaf degrees. The only diagonal parameter is the Picard direction $\delta$ for $A$. The latter lifts exactly the elliptic bundle by the double dual and the plane of sections. The first-order equation for the reverse arrow is the simple jump $\delta$ times the fifth entry, by the [elliptic pencil sequence](#the-special-sextic-pencil).

For two columns write their map as $\phi$ and the two reverse entries as $y$. Cyclic composition implies that the same potential is a function of $\delta$ and $w=\phi y$ only. Between successive visits to $A$ the path must enter and leave the shifted free vertex once, contracting the two column indices. There is no diagonal degree-one entry on that vertex. This is the matrix extension of the one-column calculation. In these coordinates the potential starts with $\delta w_5$ and has no term independent of $w$.

At $\delta=w_5=0$ the quadratic part on $V_4$ is a nonzero multiple of the determinant. To verify this, take a single column $(h_1,h_2)$ whose entries form a basis of the two plane equations. Its cone is the twisted ideal of the pencil curve with the elliptic quotient used in the [special sextic pencil](#the-special-sextic-pencil). Indeed the map from the free two-space to the pencil ideal by $(h_2,-h_1)$ sends the kernel of the graph row onto the kernel of the corresponding elliptic quotient. That calculation gives Hilbert tangent dimension five. The single-column chart after removing scale has dimension six with zero differential of $\delta w_5$ at this column. Its remaining quadratic coefficient in the reverse parameter must be nonzero. This holds for every basis. The quadratic polynomial in the column entries therefore has zero locus contained in the determinant divisor, forcing a scalar multiple of its irreducible equation.

This quadratic identification suffices at all orders. Absorb the terms containing $w_5$ into a new $\delta$, writing the rest as $w_{\rm ord}^t B(\delta,w_{\rm ord})w_{\rm ord}$ before the change of parameter. The matrix of this quadratic form is invertible at zero. A formal congruence with parameters changes it to the constant determinant form, by applying the same invertible linear operation to the ordinary parts of both columns. This is a coordinate change on the full chart, since dependence on $w$ has zero forward derivative at $y=0$. It respects change of column basis. The resulting potential on the Grassmannian chart is exactly
$$
 \delta\,z\cdot y+\det(\phi_{\rm ord} y),
$$
where $z$ is the row of fifth entries. Its ambient dimension is $6+1+2=9$.

When the plane lies in $V_4$ and $\delta=0$, localize on ordinary matrix entries by the weights $(1,3,-3,-1)$ in row order. This preserves the determinant and the excluded planes of zero support. The local model therefore has constant weight along the torus orbits. At each coordinate plane the two reverse weights are nonzero, giving zero fixed potential and sign $-1$. Four of the six planes survive, contributing $-4$. At $\delta\ne0$ only ordinary columns occur. The Euler number of the punctured elliptic Picard space is $-1$ and the smooth dimension is five, giving $+4$.

For a plane projecting nontrivially to the last coordinate use columns $v$ and $e_5+w'$. Eliminate the paired reverse and $\delta$. The result is the square of the remaining reverse times $\det v$. In particular the reduced column locus has the six parameters of this Grassmannian open. Where $\det v\ne0$ the critical scheme is smooth of dimension six, and the general rank-seven smoothing of the preceding subsection lands here. More explicitly, on the vertical singular family the restrictions of the two linear coefficients are multiples of the same linear form. The kernel column of this pair has two independent ordinary normal entries for general data, so its determinant is nonzero. Where $\det v=0$ its derivative is nonzero on the projective line-direction space and the product with the square has zero Milnor Euler number. The complement of the rank-one quadric in $\mathbb P^3$ has Euler number zero and that quadric has Euler number four. The remaining lifts are affine. All these planes have nonzero support since the skew relation restricts to two independent entries on the projected line. The extra integral is $-4$. Together the three terms give $-4$ per graph as in the direct formula.

## Rank-two residual lines with two marks, flag G

These three rows have $r=2$, $d=k-1$, $i=2$, $j=4$. Here $V=2s-1$, $s=m_1$, $z=s-2$ and $n=2(s-4)+V-1$. The ordinary ground curve $C$ is residual to a graph $L$ in the pencil $(h_1,h_2)$. We give the deformation tests for the [original two-mark counts](#isolated-quadric-calculations-flag-l2). They apply to the following coefficients.

| Model | $d$ | Ground dimension with support $n$ | $\overline\Omega$ |
|---|---:|---:|---:|
| X5 | 4 | 10 | $28\,015\,012\,000$ |
| X6 | 2 | 6 | $7\,018\,729\,218$ |
| X8 | 1 | 6 | $6\,162\,707\,008$ |

### Classification at the two losses

The projection test forces a section in at least one orientation of the hull. The slope is $-(k+1)/2$. Its strict inequality with the slope of a hyperplane unit excludes a proper positive section. Conversely the ordinary hull with a full section satisfies the proper-support test, since even allowing all $k-1$ degrees on one hyperplane gives at most $-3k/2+k-1<-(k+1)/2$. Use the conjugate ideal chart to count modifications there.

Suppose there is no ordinary section. A full complementary section requires a nonplanar curve of degree $k+1$, namely the [pencil with graph quotient](#cm-curves-and-their-deformations). At losses one and two, respectively, the two entries of the quotient are coprime of degrees one and two on the line. The complementary ideals on the quadric are precisely cokernels of
$$
 \mathcal O(-1)^2\longrightarrow
 A_j=\ker[\mathcal O^2\longrightarrow\mathcal O_L(j)],\qquad j=1,2 .
$$
Indeed the generators of the pencil give the first column with Koszul signs. A quadric through the curve written in those generators gives the second column, satisfying the same graph quotient relation. At loss one there is still one mark.

For a proper section the bound on saturation gain is $1/2$. Let $S$ be the remaining plane and $T$ the support of the section, also a plane. The primitive quotient has degree one. The [primitive calculation for a graph pencil](#cm-curves-and-their-deformations) gives vanishing of the first cohomology after twisting by one, and the sextic conic at cost one has a generated quadratic ideal. Thus one needs the primitive graph dual $D_{L/S}$ and a missed evaluation on the point quotient. The ordinary multiples of its unit in twist one and the quotient $\mathcal O_L(-2)$ give exactly these possibilities.

* One canonical point or a canonical pair $Z$ on $L$. In the dual extension over $I_Z$ the kernel is $B=I_{L/S}$. The class is obtained by dividing on $L$ by the polynomial cutting $Z$, then multiplying by a second polynomial of the same degree. This gives all the classes by the evaluation defect. Coprimality is the depth condition. In the displayed target take one column a constant vector times the equation of $S$. Projection to the other coordinate gives exactly this extension modulo the first column.
* On X6 and X8 the unit may evaluate on an entire vertical pair, where the ambient linear forms have only constant multiples. A generating functional of the finite dual must kill its image. Thus the unit image is either zero, already treated, or a generator. Indeed a nonzero nonunit on a pair generates a simple ideal on which such a functional cannot vanish. The quotient is cyclic by the depth sequence. Normalize the unit image to one. The resulting additional presentations are described next.

The matrices with $A_j$ are stable. In the rank-two test above any constant direction generating a primitive subobject loses at least the graph degree one, greater than $1/2$. They are smooth by the earlier lifting proof. For $A_2$ one needs only note that the two coprime quadratics times linears generate the four cubics, $H^1(\mathcal O_L(2))=0$, and the two-space of quadratics has a smooth open in $\operatorname{Gr}(2,3)$. This gives dimensions $2(2s-3-2)$ and $2+2(2z-2)$, both $n$. The relevant projective space of complementary sections has dimension one. In particular a formula counting a *unique* complementary section, such as the higher-rank two-orientation formula, would not compute these rows. The verifier uses the actual planes.

### The unit-valued vertical pair

Write the extension corresponding to the proper image as
$$
 0\longrightarrow B\longrightarrow K\longrightarrow I_Z\longrightarrow0,\qquad
 0\longrightarrow\mathcal O(-1)\longrightarrow K\longrightarrow F\longrightarrow0.
$$
Here $Z$ projects to $p\in\pi S$. On X8 we need $p\notin\ell=\pi L$, by the socle test for the [marked cubic](#the-three-extra-families). Thus the first choices are a plane through $\ell$ and a point off the line in it, Euler number two. The full fibre is unique and the functional annihilating the constant is unique projectively.

On X6 a vertical pair is the residual of one lift $\zeta$ in the cubic fibre. Off $\ell$ the remaining lift fixes $S$ and the extension. Near $\ell$ write $Y$ for the equation of the line in the ordinary plane, $t$ a coordinate on it and $u$ the weight-two coordinate translated to vanish on the graph. The equation on $S$ and the dual graph relations are
$$
 uR(u)=bY,\qquad R(u)=u^2+\alpha u+\beta,\qquad
 u g=b,\qquad Y g=R(u) .
$$
Here the unit is normalized, $g$ denotes the other generator image, and $b,\alpha,\beta$ are ordinary coefficients. Division by $u-\zeta$ gives $u^2+(\alpha+\zeta)u+R(\zeta)=0$ on $Z$. With $g=g_0+g_1 u$ the equations reduce to
$$
 g_0=(\alpha+\zeta)g_1,\qquad Yg_1=-\zeta,\qquad b+R(\zeta)g_1=0 .
$$
They imply the fibre equation at $\zeta$. At $Y=0$ the first two solve for $g_0,\zeta$. The third solves for $g_1$ if $\beta\ne0$, or for the angle of the plane by smoothness of the threefold if $\beta=0$. There are four simple contacts. This is a smooth three-dimensional incidence, with the off-line part dense. Off the line its Euler number is $e-(2+0-4)=e+2$. On the line we have $(2-4)2+4=0$, since the angle is free at an ordinary point and the extra value is affine at contact.

Here is a tangent-space check for the extension, especially at a singular plane. Let $b_0$ be the length of $B\otimes\mathcal O_Z$, two except possibly three at a singular contact. The two-term presentation and its transpose have cokernels of the same vector dimension over the pair algebra by the perfect trace pairing. In particular $\dim\operatorname{Hom}(B,\mathcal O_Z)=\dim\operatorname{Ext}^1(B,\mathcal O_Z)=b_0$. The exact sequence with $I_Z$ and $H^1(B)=0$ gives
$$
 \dim\operatorname{Ext}^1(I_Z,B)=b_0-1,\qquad
 \dim\operatorname{Ext}^1(B,I_Z)=b_0+2 .
$$
Indeed $\operatorname{Ext}^1(B,\mathcal O_X)=H^0(D_{L/S}(1))$ has three sections and the restriction has rank one. Both cross Hom groups vanish by torsion and depth. The deformation spaces of $I_Z,B$ are smooth of dimensions six and one. For $B$ the support and line are recovered by the plane-unit lift, with the line rigid.

The incidence just computed is the full first-order space of the projective extensions. To see the scheme conditions, identify a class by duality with the functional on $\operatorname{Ext}^1(B,\mathcal O_Z)$ annihilating the three unit multiples. The unit-valued condition is open. The functional on the length-two algebra is then perfect. It kills the constant and forces each ordinary coordinate to be scalar on the algebra. It also forces the plane equation to annihilate the algebra. The remaining relations are exactly the equations for $g$ above. The same description holds over the dual numbers by the two-term resolution and the free trace pairing.

Consequently the map from the seven diagonal deformation directions to $\operatorname{Ext}^2(I_Z,B)$ obtained by composing with the extension class is onto. Indeed the dimension three of the incidence is $7+(b_0-2)-(b_0+2)$. By CY duality the reverse first Ext maps injectively to the diagonal second Ext groups. In the two-step filtration of the endomorphism complex of the extension this kills every reverse tangent. Equivalently a first-order deformation failing to lift $B$ would give a nonzero class in $\operatorname{Ext}^1(B,I_Z)$ whose two products with the original extension vanish. Thus the smooth extension family supplies the full germ of $K$.

The torsion section space $H^0(B(1))$ has dimension one and the ordinary linear forms through $p$ have dimension three. They lift since $H^1(B(1))=0$. Hence $h^0(K(1))=4$. This gives three choices in Euler number after omitting the torsion maps. Although $H^1(I_Z(1))$ has dimension one, its connecting map to $H^2(B(1))$ is nonzero. Its dual evaluates the unit against the given functional on the fibre modulo constants. One can also check the lift directly on $F$. The dual section of $G=F^\vee_P(1)$ is unique since the primitive quotient lost its unit. Also $\chi(G)=4$ and $h^2G=h^0(F(1))=3$. Thus $H^1G=0$, so the section and the extension by $\mathcal O(-1)$ lift. The germ has dimension six. Stability follows since $B$ has slope $-k/2-1$ and the nonzero class over $I_Z$ cannot split on a finite-colength subsheaf by depth.

In the count just made, restoring the deleted torsion map in the projectivization of this four-dimensional space adds one more per vertical flag. Below this is supplied by the extra high evaluation on the same pair. In particular the gross vertical contribution after restoration is four per flag.

### A point on the first two-column kernel

The target $A_1$ has a local free generator and the two generators of $I_L$. If the mark kills $I_L$ it makes the two scalar coefficients of the skew linear relation vanish. After those two equations the ideal relation pairs the two normal coordinates with the two ideal images, as in the marked matrix proof. To smooth the rank-four miss let $a,b$ be the original two linear graph values, $l$ a linear form vanishing at the mark and take the graph row $(la+\epsilon c,lb+\epsilon d')$, with $ad'-bc$ nonzero at that point. The kernel specializes to $A_1$ with its free value removed. Both columns lift since all their entries vanish on the line. This is the dimension-$n$ family with $A_2$.

For a nonzero ideal image use the blowup of the line. The linear forms through $L$ generate there on X5. On the covers they cut out the strict residual $C$ transversely, including at the four contacts by the two normal equations $y,uv$ with $L=(y,v)$ and $C=(y,u)$. The two mark equations are a two-by-three matrix times the column of the free-generator value and the two strict sections. The two rows vary freely by the coefficients in the column plane before quotienting by basis changes. The rank-zero stratum is impossible since both columns would then have entries in the same constant direction. At rank one eliminate one equation, leaving the ordinary four-variable pairing.

At a general such mark $p'$ on $C$ the column giving the zero row has the form of a constant vector times the equation of a plane $S$ through $L$. The constant vector annihilates the normalized graph row at the point $p$ on $L$ over the same base. Modulo that column, $A_1$ is the extension of $I_p$ by $B$. The point at $p'$ removes the value in the $I_p$ quotient. Move the projected point inside $\pi S$ off the line and move the two lifts with it. For the new vertical pair use the class above, represented by the difference of the two evaluations of the unit. At the limit the primitive unit vanishes at $p$ in its graph dual fibre. The limiting class is supported at $p$ alone. More explicitly, on the punctured disc the unit image is one on each lift. At $p$ the value of the other local generator has a simple pole, by the local equation of the Cartier graph on the general plane. Multiplying the functional by the disc parameter gives a nonzero limit concentrated at $p$. This is precisely the extension over $I_p$ pulled back to $I_{\{p,p'\}}$. All the last columns lift as well, since the four-dimensional space at the limit is still the sum of the three linear values vanishing at the projected point and the one torsion section. This gives the vertical smoothing of dimension six. The singular families in both cases have dimension $n+3-4$ and are closures of the stated general points by the free-row calculation. This proves the sign of the first target with a mark.

### The residual ideal and the two ordinary marks

Use the ideal of $C$ on the quadric. The point count before correcting the number of supporting quadrics is the rank-ten low calculation. Indeed the other quintic curves at loss two require only unmarked restriction, as in the [small-curve classification](#small-curve-ideals-flag-i). The extra sextic conic at loss one is generated through degree two, and two skew graph lines at loss two have the free quadratic restrictions on their projections. At the ground the quadric is
$$
 h_1 U+h_2 V' .
$$
Modulo the two pencil forms the ideal is a line bundle on $L$ generated in degree four. A quotient entirely on this generator is the canonical length-one or length-two quotient on $L$. On cyclic marks the two images $\alpha,\beta$ of the pencil forms cut the lifted line transversely in the blowup of $C$. This follows also by taking the last generator as unit and eliminating the two normal coordinates to $L$ in the two relations of the residual ideal. At two pure canonical values the linear entries $U,V'$ restrict independently to their divisor. Thus the two canonical mark calculation, including its double-point limit, applies. A single such value smooths to $A_1$ by the construction with the row $(l,\epsilon b)$ in the [two-column argument](#the-fixed-counts-and-the-ordinary-marked-limit). For the pair take a quadratic $l$ on the graph. The two normal coefficients now vanish identically on the graph at a singularity, so the same columns lift for the row $(l,\epsilon b)$ with $b$ a coprime quadratic. This gives the dimension-$n$ simultaneous smoothing to $A_2$.

Off the canonical values the only further loss occurs over a vertical pair for which the pencil images have constant ratio. Normalize the first image to one and write the other as $k_0+l\xi$ in the fibre algebra. The defect equations are $l=0$ and zero projected differences in the two coordinates on the distinguished plane $h_2-k_0 h_1=0$. These three equations are independent. In fact their scheme is exactly the smooth unit-valued incidence above. On the plane the ideal of $C$ modulo its equation is $D_{L/S}(-1)$, with that equation here meaning the defining linear form of the plane. The surviving pencil generator is its unit up to twist, so the relations at the exceptional points are exactly the equations for $g_0,g_1,\zeta$ already checked. The space of framed point quotients after cancelling the free cyclic frame is smooth of dimension six here. The ground curve on each cover is smooth and this is the open chart of pairs in its blowup projecting isomorphically to the pair on $X$. Hence the three equations cut dimension three with the required rank.

Eliminating the constant support value leaves the three differences paired with the two plane derivatives and the remaining entry of the support. These are independent linear coefficients, giving rank six. At the general singularity the quadric is $ST$, with $S$ the distinguished plane and $T$ another plane through the projected point. To see the smoothing, the unmarked positive dual fits into the extension of $\mathcal O_T$ by $I_{L/S}$ by the plane residual identity. Removing the pair on the quotient gives an extension over $I_{Z/T}$ with zero pullback to $I_Z$. Add a nonzero multiple of the vertical class in this extension. It lifts from the ambient ideal since $H^1(B(1))=0$. This is a CM smoothing and gives the negative ideal limit by relative duality, since the general points are off the graph and its residual. Its dimension is six, one more than $n+5-6$.

Here are the collision checks linking these two computations. When $\alpha,\beta$ span a simple image in the top failure and are not both identically zero, choose the first with nonzero linear entry. In a local trivialization use the basis $1,\alpha$ and set
$$
 \alpha^2=u+v\alpha,\qquad \beta=k_0\alpha+c,\qquad
 h_1=\lambda\alpha,\quad h_2=\lambda\beta .
$$
The last two equations use the tautological ideal generator $\lambda$ on the blowup. They also hold on disjoint charts at distinct marks. Let $A=U+k_0 V'$. Eliminate $A_0$ from the linear entry of the support equation. Its remaining equation is
$$
 c V'_0+u A_1=0 .
$$
In a nonvertical pair the pairing is regular at a miss since the first differences are supplied by linear forms. For the covers write $d$ for the difference of the coordinate along the line and $j$ for the difference of $h_1$. Since $(h_2)_1=k_0 j+c\lambda_1$, absorb the term in $c$ into $V'_0$. The equation is exactly
$$
 c W+u(d R+j T')=0
$$
with independent derivative coefficients $R,T'$. At $u=c=d=j=0$ the four quantities are independent. At two distinct lifts the first mark supplies the two lifted-line normals and the position along the line, while motion of the exceptional divisor coordinate at the second supplies the normal difference. At a double contact use $\alpha,\beta$ and the line coordinate on the blowup. Then $j=\lambda_0+v\lambda_1$ has a free derivative in the line coordinate, by simple intersection of the graph and the residual. In this last check $\lambda$ is the chosen local generator of the exceptional ideal and has a simple zero on the lifted line. This proves independence also at a collision. As in the [full-fibre argument](#the-full-fibre-at-the-graph) the reduced gradient ideal has two components, with a general single canonical miss and a general vertical pair. Their smoothings have dimensions $n+2$ and $n$, giving the regular sign throughout. On X5 the nonvertical argument suffices. At off-line marks variation of the two plane forms through the graph supplies the two normal equations. On the line their normal coefficients vary freely. Thus even a singular member of the plane quartic family causes no omitted normal equation.

At a split pair on $C$ the pencil images are independent unless at the intersection with $L$. Use a local frame $y,uv$ for the pencil, with $I_C=(y,u)$ and $I_L=(y,v)$. On X5 use a plane parameter for the value of $u$ if the intersection is tangent. In detail the two linear forms through $L$ have at least one independent normal, and the restriction of the other after eliminating that normal has coefficient on $v$ varying by the remaining plane choice. The three translations needed below are then supplied by two coordinates and the plane parameter. Normalize the images of $y,u$ to $e_1,e_2$. The equations are
$$
 y e_2=u e_1,\qquad U e_1+v V' e_2=0 .
$$
The first two entries and the first high value use translations and the constant of $U$. On X5 the last is the ordinary free-gradient split chart, since linear forms on the embedded threefold have all jets.

On the covers use the position along the line, $y$ and $u$ for the three coordinates. The functions $U,V'$ are ordinary functions of the first two and $uv$ after a local change of ordinary normals. In matrix entries, $(uv)_{21}=y_{21}v_{12}+y_{22}v_{22}$ by the first relation modulo commutators. Consequently the last equation is
$$
 L_{0,1} B_1+L_{0,2} B_2+v_{22} D_0=0 .
$$
Here $L_0$ denotes the lower vector as in the [split calculation in degree five](#the-split-pair-in-degree-five). Both ordinary derivatives and the value of $V'$ vary independently. Use that split proof with $C=(B_1,B_2,0)$. For clarity the collinear-vector test is still integral, since the extra equation in the rank-one parametrization is $h_1 B_1+h_2 B_2=0$, a primitive irreducible bilinear form. With a factor of the third lower entry use the same shears and minors to discard $B_1,B_2$ and the first two entries of both other vectors. The remaining test with nonzero vertical lower entry is the rank-six vertical pair. Indeed at commuting vertical matrices the relations give a common projected point with constant pencil ratio, and the two ordinary derivatives and $D_0$ vanish. The general member is away from the projected line, since $y_{22}$ equals the vertical lower entry in this frame. Thus after eliminating two transverse pairs of the trace the vertical smoothing forces the same vanishing. The circle weights are those of (4) with the pair $a_1,c$ omitted. This proves the sign at the split marks as well.

### Integration of the residual terms

For each line, before deleting zero determinants the marked $A_1$ count is
$$
 (2e+2)\binom{2s-4}{2}+(2s-4)\,\nu ,
$$
where $\nu=0,0,2$ on X5, X6, X8. The first term uses the ordinary fibre ranks of the target and removes one column condition. The second restores that condition on the strict residual of Euler number zero on X6 and two on X8. There is no strict base on X5. The coprime two-space has Euler number $3-2=1$ and adds $\binom{2z}2$. The vertical family adds $4(e+2)$ or $4\cdot2$ on the covers. As in [the point-flag count](#isolated-quadric-calculations-flag-l2), the deleted marked determinants are cancelled by the first canonical loss, the deleted coprime determinants by the double loss and the deleted vertical columns by the full-fibre excess. Thus the net corrections per line are $30e+45,16e+26,12e+34$. The code compares the counts using the individual strata and the independent gross ranks, then checks the sum against transport of the ordinary term from rank ten.

## The marked rank-two cubic on X5, flag G

The coefficient at $(r,d,j)=(2,3,5)$ has $\chi=7$. The ordinary term is $535\,071\,817\,000$ by the rank-ten calculation with the quadric support multiplier. The correction computed by `marked_cubic_targets` is $13\,861\,683\,750$, giving $548\,933\,500\,750$. There is no multicover term at this charge.

### Two generators even at cost two

If the positive hull has a unit, the ordinary ideal presentation applies as in the previous rank-two cases. If it has no unit and still needs a mark, it is the [first two-column target](#rank-two-with-two-generated-sections-flag-g) at characteristic eight. Indeed its slope is $-7/2$. The largest characteristic on a primitive plane at this slope is four, by the primitive line bound. The hull is thus semistable at characteristic eight. The mark must remove a value on every rank-one subobject at equality.

Suppose now that $F$ itself is CM and has no section. We claim the complementary $G=F^\vee_P(1)$ has two sections. Here are details of the lower bound. If a section has full support, the complementary nonplanar curve has degree seven and cost two. It contains the [pencil subcurve](#a-quadratic-slice-forces-a-pencil). By duality $\omega_C(-2)$ then has a section from the pencil, in addition to the ambient unit in $G$. On a proper section the gain is at most one by slope.

* At gain zero the quotient on the remaining plane is a degree-two primitive module. Its CM hull $J_0$ has $H^1(J_0(1))=0$ except for a possible primitive case already with a section. This is the [degree-seven primitive test](#independent-and-dependent-ribbon-generators). With no finite quotient either that section lifts, since $H^1(\mathcal O_T)=0$ on the first plane, or dualizing lifts a positive unit by the vanishing. With a finite quotient the twisted cubic at primitive cost one is generated in twist one and cannot give a missed value. For the other cost-one case, two skew lines, and at cost zero, the conic, the hull already has a section. If a mark kills this section nontrivially in the point quotient, its linear multiples must be annihilated by the functional pairing the entire quotient perfectly. Linear forms separate a pair. This forces the image of the section to be zero. Thus in all remaining cases a second section lifts.
* At gain one the saturation is $D_{L/T}$ and the quotient has degree one with loss one, necessarily the dual of a line with a point removed. The saturation has vanishing first cohomology since $h^0=1$, $h^2=2$ and $\chi=3$. If the removed point kills the primitive unit, its image is nonzero and the values from the first line ideal in twist one give the whole required evaluation. Indeed $\operatorname{Ext}^1(D_{L/T},\mathcal O_X)$ is supplied by the linear equations of $L$ modulo the plane equation, which generate the line ideal on the plane. Pushing along the primitive unit gives surjective evaluation in the point Ext by its two-term resolution. This contradicts the CM depth requirement. Otherwise the quotient keeps its unit, giving two sections again.

The projection test forces at least one orientation, and bounds $h^0 G\le2$, $h^2 F\le8$. For detail the two profiles are
$$
 ((2,-1),(2,-3),(2,-4),(2,-6),(2,-8)),\qquad
 ((4,-4),(2,-4),(2,-6),(2,-8))
$$
with slack zero and one respectively. For the upper bounds only the last two factors contribute to maps to $\mathcal O(-3)$ and just the last to $\mathcal O(-4)$. A normalized semistable plane factor of slope zero and second Chern number at most one has at most its rank in constant sections and at most three times its rank in twist one. This follows by filtering by trivial and point-ideal factors. A stable factor of rank at least two at this cost would have positive Euler characteristic with no zeroth or second cohomology. The same bounds apply to its dual.

The [universal extension argument](#recovering-a-two-column-presentation) now gives a kernel of $\mathcal O^2\to W$ with $W$ pure of degree two and characteristic three. The two independent values generate. By the [classification of these quotients](#charts-of-the-residual-degree-two-module) the choices are an intrinsic degree-two bundle on a conic, a degree-one bundle and a unit on two distinct lines in either order, or the unit of a minimal ribbon. The linear multiples span $H^0(W(1))$ in all cases. For the last case the two independent generator values can be normalized to $1,t$ for a nonzero nilpotent section of $\mathcal O_L(1)$. The extra multiples of $t$ supply the values even at a direction root of the conormal pencil. The target and column lifts are thus the full deformation charts as above. The minimal ribbon varies smoothly in its one direction parameter. For instance in normal coordinates with ideal $(y,x^2)$, the two conormal generators give successive Hom contributions from $\mathcal O_Y(-1),\mathcal O_Y(-2)$ with at most one section altogether. The direction parameter attains this bound. The unit stays a unit since $H^1(\mathcal O_Y)=0$.

### Stable new targets

For a conic choose a coprime two-space in the three quadratics, of Euler number one. Two-planes in the five linear lifts give ten before deleting two zero determinants. This family has dimension eight. On the other two targets a direction whose image in $W$ is supported with degree one gives a primitive kernel of characteristic four whenever there is a column in that direction. Stability excludes just such columns, by the [constant-row test](#stability-and-lifts-of-the-two-columns).

For a chosen order on distinct lines $L,M$ normalize the values on $L$ to a basis $a,b$ and on $M$ to $(1,0)$. The zero of $b$ gives one projective line of choices. A column $(H,F)$ has $H$ through $M$, $H|_L$ a multiple of $b$, and $F|_L$ fixed by $aH+bF=0$. Stability requires projection to the two-space of $H$ to be an isomorphism. The lifts give six affine parameters and zero determinant would require both $H$ to contain both lines, impossible. Each order has dimension seven and Euler number two.

On the ribbon the two projective lines of choices are its direction and the zero of $t$. Now $H$ passes through the line and $\partial_v H$ must be divisible by $t$. This again gives a two-space, by generation of the conormal pencil even at a root. The remaining entry restricts to $-\partial_v H/t$. Its lifts give six parameters, modulo one shear from the units of the ribbon preserving the two generator values up to basis. The shear adds a common multiple of $H$. A zero determinant would require two independent forms through the ribbon, impossible. This is a smooth seven-dimensional family and contributes $-4$ per line.

### The marked first targets

For the conic target all point evaluations of the linear relations generate. In a plane frame $x=a^2,y=ab,z=b^2$ the two skew relations are $(-y,x),(-z,y)$ with determinant $xz-y^2$. Together with the two equations of the plane they generate the target also along the conic. There is one extra fibre generator on the conic. Before deleting zero determinants the integral is $(2e+2)\binom52$. The mark that kills the ideal summand on the conic has the four-variable pairing, since evaluating the two skew coefficients eliminates the two column equations. To smooth it replace $(a,b)$ by $(la+\epsilon c,lb+\epsilon d')$ with $l$ cutting the point and the perturbation transverse there. Each column restricts to the corresponding skew pair times a linear coefficient vanishing at the mark. Dividing by $l$ gives the required lifted scalar. This gives the dimension-eight new target.

For distinct lines the first target is $I_L\oplus I_M$. For each of its two nonzero mark directions the evaluation is a nonzero linear functional on the three-space of linear forms through that line. If both directions survive, their relative scalar is fixed. We obtain $\binom52-2=8$ choices after deleting the one-direction planes. If only one survives, projection to the kernel of its functional must be an isomorphism for stability. The plane is the graph of a nonzero map to the other three-space modulo relative scale, giving six. The point off the lines consequently contributes $8+2\cdot6=20$ before the sign. On either line there are two choices of its direction in Euler number, giving $2\cdot8+3\cdot6=34$. When a mark on $L$ kills $I_L$, the single ideal relation has the four-variable pairing with the two normal coordinates. For the smoothing take the row $(l,\epsilon b)$ on $L$ and the row $(0,1)$ on $M$, with $l$ cutting the point. The second entries vanish there, so their restrictions divided by $l$ give the required perturbations of the first entries. The surviving projection is independent by stability. The old dimension was $8-1=7$ and the new dimension is seven, exactly one above the singular family.

For a repeated line the mark off the line has rank one on the two target copies. After fixing its direction, remove the shear from the preceding six-dimensional graph space before taking the projectivization. This gives five. On the line a rank-one mark specifies a normal direction as well, giving ten. A rank-two mark fixes the projective row basis completely. The plane lies in a five-dimensional evaluation kernel and the two projective choices of constant-direction planes are deleted, giving eight. The total on the line is eighteen before the sign.

At a rank-two mark the two ideal relations eliminate the two normal motions. For a rank-one mark normalize the first pair of normal generator values to $(1,b)$ and the second to $(c,d')$. With ideal $(x,y)$ the two relations eliminate $y=xb$ and leave $x(d'-bc)=0$. Both column equations use free linear coefficients. This time the transverse rank is **two**. To verify the smoothing, take the ribbon in the specified normal direction $v$ and a nilpotent section $t$ vanishing at the mark. Use generator values $(\epsilon,t)$ on its unit over the disc. The image is $\epsilon\mathcal O_Y+t\mathcal O_L$ inside the ribbon. At zero its kernel in the ambient two-space is $I_L\oplus I_L$ with precisely the value $\partial_v H(p)$ removed from the first summand. Indeed reducing $\epsilon H+tF=0$ first on the reduced line forces $H|_L=0$, then $F|_L=-\epsilon\,\partial_v H/t$. This proves both the limiting point condition and the lift of each column. The old stack dimension after scalar restoration was $8-3=5$. The singular dimension $5+3-2=6$ is one below that of the new ribbon family. This establishes the odd sign also at the rank-one mark.

The ordinary ground curve is the residual plane cubic of the conic. Its two marks have precisely the residual-line calculation with the line replaced by the smooth conic. The ambient linear forms restrict to all intrinsic quadratics, separating every pair. Use $l$ of intrinsic degree one for the one-mark smoothing and of degree two for the simultaneous one. The lifted coefficients are the corresponding restrictions divided by $l$ times a coprime second generator. The split check uses the full three ordinary jets. At cost one the twisted cubic ideal is generated through quadrics, and the line and conic at cost two have independent quadratic restrictions in their disjoint spans. Thus the deleted marked conic planes and the two deleted coprime planes are restored by the ordinary high excess, as in the [flag count](#isolated-quadric-calculations-flag-l2).

Putting $C$ for the number of conics and $N$ for the number of lines, the resulting correction is
$$
 (20e+30)C-(20e+60)\binom N2-(5e+30)N .
$$
Here $20e+60=20(e-4)+4\cdot34+4$ and $5e+30=5(e-2)+2\cdot18+4$. This separates the actual point incidences from the four new choices on each type of line target.

## Weights of the middle quartic on X8, flag S4

Here are the additional arguments for the [equal-slope coefficient](#the-equal-slope-octic-coefficient-flag-s4). The arithmetic in `checked_square` in [middle_octic.py](middle_octic.py) compares the original incidence sum with an independent sum using the dimensions of the full extension spaces. In this calculation
$$
 V=26,\qquad W=V-2=24,\qquad n=3+5+V-1=33 .
$$
We use a single reduced Hilbert polynomial throughout.

### Section strata and their possible equality

Use the positive hull $F_0$ and its twisted dual $G$. On a full positive section the [double-fibre classification](#full-double-fibres-on-x8) leaves the plane conic with two marks and the skew or ribbon family with none. On a subsupport of degree $t$ the slope is at most $t-8+4/t$. To attain the slope $-3$ one needs a hyperplane through the entire curve. The nonplanar cases are strict. For the conic this requires the defining plane $S$ to divide the support. Dualizing the residual ideal identifies the largest hyperplane subobject as $A=\mathcal O_S(-1)$ of characteristic six. It remains at equality just when the marks kill this subobject. The quotient is then $J=I_{Z/T}$ with $T$ cubic. If instead a positive section has only proper support, the unit of $T$ could lose at most the two marks. Both are required to reduce its characteristic from twenty to eighteen for stability, and the quotient at equality is $A$ by the rank-one bound. Here stability of the factors and semistability of the whole object are meant at this same polynomial.

With no positive section a full complementary section requires the nonplanar family. A proper complementary section has no gain and the primitive quotient hull is the neutral twist on $S$. The evaluation is by quadrics on $S$. The only defect is a full fibre in $S$, giving the extension with $A$ as subobject and nonzero additional direction over $I_Z$ by the [even calculation](#the-rank-one-sheaf-of-the-complementary-section). When neither section exists the [linear square](#the-no-section-case) is forced. Its presentation supplies the full stack germ. In fact for source $E=\mathcal O(-2)^4$ and target $B=\mathcal O(-1)^4$ one has $\operatorname{Ext}^{0,1,2}(B,E)=0$ and both are rigid. Thus the columns and basis description lift uniquely modulo their automorphisms. At a simple square the dimension is $(4-2)4^2+1=33$. On the stack this gives the quadratic normalization used in the fixed logarithm. This also applies to lower square sizes at this polynomial.

### The two resolution limits of linear squares

For a nonplanar family or an additional vertical extension write the sheaf as $K/\mathcal O(-3)$ with the [ordinary four-row resolution](#resolutions-at-the-proper-boundary) for $K$. This includes the case where the plane is the torsion of $K$. We have
$$
 h^0(K(3))=4\cdot10-4\cdot4+1=25,\qquad
 h^1(K(3))=1,\qquad H^{\ge2}(K(3))=0 .
$$
The extra first cohomology is from the initial $\mathcal O$ in the twisted resolution on the threefold. Thus the cyclic deformation chart for $K$ and $\mathcal O(-3)[1]$ has dimension at most $8+25-1+1=33$ after removing scale, including one reverse. There are no negative or cross degree-zero maps. This bound applies also to the simple nonsplit extension of the distinct factors. To see the opposite dimension explicitly, use the presentation
$$
 0\longrightarrow\mathcal O(-3)\xrightarrow{(X,0)}
 \mathcal O(-2)^4\oplus\mathcal O(-3)
 \xrightarrow{(M,Q)}\mathcal O(-1)^4 .
$$
The initial $X$ is a basis of ordinary coordinates. Express the quadratic column $Q$ as $D X$ with $D$ linear, possible since all its entries are ordinary. Replace the first arrow by $(X,\epsilon)$ and the second by $(M-\epsilon D,Q)$. Exactness before the last term is open and the quotient is flat by the fibre criterion. For $\epsilon\ne0$ cancel the two degree-three terms. This is a linear square. The open square family has dimension 33, so its closure and the tangent bound prove smoothness of that dimension here. Semistability is open and simplicity holds near a simple specialization. Duality gives the same conclusion for the other orientation of the full skew and ribbon family. This explains the odd sign although the visible family of columns in $K$ has even dimension 32.

For a marked plane conic let $H,f$ be its linear and quadratic equations and let $P=H U+f V'$ with cubic $U$ and quadratic $V'$. Write $a,b$ for the two generator images of its positive dual. The relations are
$$
 H b-V'a=0,\qquad f b+Ua=0 .
$$
For a nonvertical pair either image generating the local algebra gives the two evaluations of the corresponding forms. At separate marks the four forms separate the two projected points and at a split pair independent images give four independent equations. If the fibre is vertical but the two generator images are independent over constants, the same statement follows already from constant terms.

At a vertical pair with proportional images normalize one to be one. For example take $a=1$, $b=c+d\xi$ and use the three projected differences $x_i$ in the basis $1,\xi$. Absorb $c$ in $V',U$ and eliminate the two constants of the equations. The remaining two equations are $M_0 X'=0$, where $X'=(x_1,x_2,x_3,d)^t$. The first three entries of each row come from the three ordinary derivatives and the last from the values of $H,f$, up to terms in the projected differences. They can all be varied independently by using redundant polynomial lifts. In the $b=1$ chart the roles of the forms are exchanged. In particular a nonzero gradient of a plane can simply be used as a pivot. This calculation holds at a branch double point since the three differences and positions are coordinates by the monic cover equation. At rank one eliminate a row and obtain a pairing of rank six. The rank-zero reduction is the [two reverse matrix calculation](#a-marked-matrix-at-the-conjugate-graph) with four columns instead of three. Specifically the minors of the two-by-five matrix including the rotated reverse vector are prime and every minor of the original matrix times either reverse component belongs to the reverse-row ideal. The same induction applies once the rank-one smoothing is checked.

A general singular flag is over $p$ outside the conic, with $P$ singular at $p$ in ordinary space. In the normalized chart $U(p)=V'(p)=0$ and the two derivative rows with last entries $f(p),-H(p)$ are proportional. Resolve the kernel of the quotient at the fibre by replacing $\mathcal O$ in the target $\mathcal O\oplus\mathcal O(-1)$ by $\pi^*I_p$. Use the three coordinate forms $X$ cutting $p$ and their Koszul matrix $M_3$. The resulting presentation is of the preceding shape, now with initial column $(X,0,0)$ and with last arrow given by the three Koszul columns, a fourth linear column $D$ and a quadratic column $Q$. In the top three entries $D,Q$ lift $V',U$ through $X$ with the signs of the presentation. Their last entries are $-H,f$ up to the same signs. Thus $D(p),Q(p)$ are proportional exactly by the singular condition. Choose a linear $l$ with $Q+lD$ vanishing at $p$. Express this column through $X$, and change the initial column to $(X,\epsilon l,\epsilon)$, adjusting the first three columns as above. The cancellation again gives a linear square. This time the singular family has dimension $n+5-6=32$. The full smoothing to dimension 33 supplies the reverse direction, since an ordinary marked sheaf is not CM. The general flags just used are dense by the free two-row presentation at every rank-one or rank-zero point. The resulting potential has opposite circle weights on the reverse vector and $X'$ and vanishes on the fixed part. Hence all the marked weights have the regular odd sign.

### Two orders of the same distinct factors

Both $A$ and $J$ are stable. For $J$ a smaller-degree subsupport in a cubic unit has strictly smaller slope. The factors have no Hom between them. The usual resolution of $I_{Z/T}$ by $I_Z$ and $\mathcal O(-3)$ gives
$$
 h=\dim\operatorname{Ext}^1(J,A)
    =6+\mathbf 1_{\{Z\text{ is a full fibre in }S\}} .
$$
Indeed the ordinary part is $H^0(\mathcal O_S(2))$ and the additional part is the dual failure of restriction of quadrics, as in the proper-section test. The opposite first Ext has the same dimension by the zero Euler pairing and CY duality. In the order with subobject $A$ the six-dimensional space gives precisely the marked conic sheaves already counted. A nonzero extra component contributes the affine complement in projective space, of Euler number one. Both signs have just been proved.

Here is a local verification that the two projective extension integrals agree. It uses only these objects and their deformations at the fixed polynomial. Use the analytic cyclic potential at $A\oplus J$ with diagonal variables $b$ and off-diagonal vectors $x,y$ of length $h$. The potential is invariant under $(x,y)\mapsto(zx,z^{-1}y)$, so it depends on the latter entries by products $x_i y_j$. At a nonzero extension in one order, take a small representative on that axis and remove relative scaling. Near the projective family the potential is therefore on the total space of $\mathcal O(-1)\otimes\mathbb C^h$ over $\mathbb P^{h-1}$, times the diagonal variables. For the other order use the reversed products. This quotient chart computes the full deformation germ by the triangular twisting argument for the cyclic model.

Blow up the zero vector bundle section in each of the two spaces. The result on both sides is the line bundle $\mathcal O(-1,-1)$ over the product of projective spaces, with the same pulled-back potential. The diagonal coordinates are unchanged. The two ambient dimensions agree. For a blowup with centre of codimension $h$ the integral of the vanishing-cycle Euler function on the exceptional fibres equals the original value plus $h-1$ times the value for the restricted potential on the centre. This follows by proper direct image of vanishing cycles and the projective fibre formula for the constant sheaf. See [Sabbah, lecture 3, p. 19](https://ananddeopurkar.org/seminars/mhm/sabbah_notredame1305.pdf#page=25) for proper direct image. It suffices to integrate over the projective directions at $b=0$, so all comparisons are local near the zero sections. The two restricted terms agree because they are constant in the projective direction, with the same diagonal potential. Hence the projective integrals of the critical weights are equal.

For these distinct factors the length-two fixed-polynomial logarithm subtracts half the two flag orders. The split term therefore cancels, leaving half of each nonsplit projective integral. By the equality just proved, use the single order with $A$ as subobject. No information at another stability parameter enters the calculation. The three exceptional counts are now $156$ from the vertical marked conics, $228$ from the nonordinary extension direction and $3+75$ from the two nonplanar contributions. For the first count, over a projected point outside the conic the ratio is fixed, and on it the constant ratios form a projective line. Thus the two contributions add to $4(4\cdot6+3\cdot5)$. For the second use the projected point, the plane through it and the nineteen cubic choices. With the singular square deletions the correction is $-6545/4-15\cdot24=-7985/4$. The rational and integer entries are as in the [original computation](#sections-at-equality).

## Three further terms from the existing evaluation tests

The conservative rank cutoffs can be extended in three individual sectors. The same [plane projection](projection.py) and [Chern tests](bounds.py) are run before any use of the curve formula.

| Model | $r$ | $d$ | $i$ | $j$ | $\chi$ | $\overline\Omega$ |
|---|---:|---:|---:|---:|---:|---:|
| X5 | 3 | 1 | 3 | 5 | 28 | −96,245,478,000 |
| X8 | 5 | 2 | 3 | 6 | 49 | 10,018,378,104 |
| X8 | 6 | 1 | 3 | 7 | 84 | −9,960,640,564,224 |

In rank three on X5 the four surviving profiles all have a section in the complementary hull. In rank five on X8 there are no surviving profiles. In rank six on X8 the Chern tests suffice. The complementary section gap is four throughout, and the proper-section and evaluation tests pass at loss three. The line uses the full linear generators on X5. On X8 the ordinary multiples have degree five, at least the standard-monomial bound four, and the quotient supported on the conjugate line uses degree two, enough for three values. For the octic pencil the two high coefficients have degree four, also sufficient. This extends [three marks on the pencil](#three-marks-on-a-linear-pencil-flag-q) to the fifth octic rank. The sign and transversality arguments there are unchanged. [verify.py](verify.py) recovers the same low factors from other ranks.

## Four marks on the quintic pencil, flag Q

Here $d=k=5$, $4\le r\le10$ and $i=4$. The support and primitive tests are checked separately at each rank. In particular the loss-three and loss-four lift tests in the complementary orientation are needed in rank four. Write $N=2875$, $e=-200$, $V=m_r-5r+5$ and $p_4=[t^4]\prod_{j\ge1}(1-t^j)^{-je}$. The formula in `quintic_four_marks` in [pencil_marks.py](pencil_marks.py) is
$$
 B_4=h_{1,0}[4]-p_4+4e+3N^2=75\,441\,932\,225.
$$
The following gives the details of the fourth-order calculation.

### The nonplanar competitor and primitive cost four

At this loss the CM curve has degree five and genus two. If it spans $\mathbb P^4$ and has constant functions, its general linear section spans $\mathbb P^3$. Its Hilbert values from degree one are at least $4,5,5,\dots$ since the affine span of the values increases until saturation. Thus the genus is at most one by the linear-section estimate. A nonconstant function gives a split by a nontrivial idempotent or by a nonzero square-zero power after subtracting the constant on a connected component. In the latter case the image of multiplication is a quotient of the unit and has degree at most two. The quotient by that image may first be cleaned of any zero-dimensional submodule. The only possible degrees are one and four since $P(2)+P(3)<1=P(1)+P(4)$. Equality forces the maximal line and plane quartic and no finite discrepancy. In particular the ideal of a quartic $Q$ would map onto the unit of a line $L$.

Every maximal quartic is plane and residual to a line $R$ in its plane $\Pi$. The quartic cannot contain $L$. In fact distinct lines on the general quintic are skew, and a double copy of $R$ in the plane section would give a constant relation on the three normal quartics, contradicting rigidity. For a finite nonempty intersection with $L$ the map $I_Q\to\mathcal O_L$ factors through the negative-degree ideal of that intersection on $L$, since the kernel of restriction to this ideal is torsion. Such a line bundle cannot surject onto the unit. Thus the split is the disjoint union. Conversely these disjoint unions use distinct $R,L$ and planes through $R$ missing $L$. Indeed a meeting of the plane with $L$ away from $R$ would already lie in $Q$. For $L=R$ the plane quartic has nonempty intersection with it. The allowed planes form $\mathbb P^2\setminus\mathbb P^1$, of Euler number one and dimension two. Both components have their usual smooth Hilbert germs, including singular plane quartics by factorization on the plane. Since $\Pi$ and $L$ are complementary subspaces, ordinary restriction to the union is onto in the high degree. This contribution to $B_4$ is $+N(N-1)$.

For a primitive CM kernel $K=I_{C/S}(1)$ at cost four one has $\chi(K)=1$, $H^0(K)=0$. Hence $K^\vee(1)$ has a section. A curve arising this way lies on a hyperplane $S$, so it has constant functions by the preceding argument. It cannot lie in a plane since that gives the pencil with cost zero. Also $H^1(\mathcal O_C(1))=0$. Otherwise a section of $\omega_C(-1)$ has a supporting subcurve whose twice genus minus two is at least its degree. For the whole curve this fails and for a proper subcurve only a maximal quartic can work. A quartic subcurve would again leave a quotient of its ideal of degree one and characteristic one, a line unit, which was excluded on a hyperplane. Therefore the four linear restrictions span $H^0(\mathcal O_C(1))$. This gives the unique hyperplane with its infinitesimal lifting property. The same sequence gives $H^1(K)=0$ and exactly one section of $K^\vee(1)$. Thus the primitive CM germ is recovered unchanged, with the supporting surface contributing the factor $V-4$. Its intrinsic signed index can be used without assuming smoothness.

### The cost-three curve with a mark

Use the [neutral primitive calculation](#neutral-primitive-reduction). The nontrivial cost-three kernel is the difference of two distinct lines $R,L$ on their smooth hyperplane section $S$. There are $N(N-1)$ ordered choices. The pencil of residual quartics through $R$ on $S$ is basepoint free after removing $R$. On $R$ this follows from smoothness of $S$. On the other line $L$ it induces an isomorphism to the pencil base. Thus each curve $Q\cup L$ has a transverse meeting of the components at the moving point, and the residual family is smooth there. Its incidence with a canonical mark has Euler number
$$
 2\cdot2+e(S)-2=57,\qquad e(S)=55.
$$
Here the family with a mark on the residual quartic is the surface itself. In the primitive index the same kernel with one point contributes 55, with positive sign. For high support and one evaluation, first use the hyperplane generator. On $S$ the remaining bundle is $\mathcal O_S((r-1)H+R-L)$ with $H$ the hyperplane class. Removal of $R$ gives the ideal of $L$ in twist $r-1$, with vanishing first cohomology and generated there. The quotient on $R$ has degree $r-4\ge0$. This gives the high restriction and generation also at $r=4$.

At the meeting, the canonical marked incidence needs a sign check. In smooth local coordinates the two equations of the curve are the plane normal and the product $xy$ of the two branches. The positive presentation with the canonical generator normalized uses the ambient value $a$. Eliminate the normal translation. The remaining equation is $xy+aU=0$ up to units and changes of frame, where $U$ is the high coefficient of that normal and varies freely. Its singular set requires $x=y=a=U=0$. Move the quartic plane out of the three-space spanned with the line, keeping its residual line $R$ fixed. The disjoint union tends to the union with one embedded value at the meeting, given by the normal generator. Indeed in the total family the two component ideals have sum the maximal ideal at the meeting including the disc parameter, since the plane motion there is transverse. The ideal-intersection sequence then gives exactly one extra value at zero. Equivalently in the transverse local model the two branch ideals are $(x,h)$ and $(y,h-\epsilon)$ and the limiting product ideal is $(xy,xh,yh,h^2)$. The limiting supports are precisely those with $U=0$ there because this removes a single independent condition. Taking the relative dual gives the canonical mark. The singular dimension is one below the smoothing dimension
$$
 (1+V-3-1)+3-4+1=2+V-4-1.
$$
The single reverse proof now gives the regular sign. Away from this meeting the residual incidence is smooth by the pencil description, including a singularity of an individual residual fibre. The contribution at cost three with one mark has positive sign in $B_4$ since the base has dimension one.

### Comparing the two unit incidences

For the primitive unit with four marks the signed count is the integral of $5-j$ over length-four subschemes of $X$, with $j$ the rank of the linear forms there. For the pencil it is the integral of $\binom{5-j}2$. Both signs are positive by the [point test](#point-weights-for-the-longer-rows). For the two linear equations, use the stratum transversality of the [pencil argument](#three-marks-on-a-linear-pencil-flag-q) at length four. All types on the ambient plane are planar, every quintic evaluation there is onto, and the high multiples of degree $r-1\ge3$ evaluate independently. For the primitive unit the nonplanar square-zero type also has the point test above.

The two integrands differ by $-1+[j=2]$. In the exceptional case the scheme spans its unique line. Off lines contained in $X$ the residual point of the length-five intersection determines the divisor of length four, also with multiplicities. This incidence has Euler number $4e-2N$. Each contained line adds $e(\operatorname{Sym}^4\mathbb P^1)=5$. Thus the difference is $-p_4+4e+3N$. Combining the extra two from the cost-three mark and one from the disjoint split per ordered line pair gives the stated $B_4$. The plane Hilbert integral at two sets of torus weights gives $48\,854\,725$ for the pencil, hence $105\,770\,850$ for the single hyperplane. Subtracting the latter and $55N(N-1)$ from the primitive term leaves $74\,913\,838\,000$ for the intrinsic cost-four kernel. Only the resulting D4 coefficient, with the lower point factors restored, goes in the polar table.

## One more mark on a pair of curve ideals, flag Y

The following extends the [first pair calculation](#first-pair-of-nonzero-curve-degrees-flag-y) on X5. It adds 14 coefficients in ranks 4–10, $d=1$ at $i=r+2$ and $d=2$ at $i=r+1$. The numerical checks are in `marked_correction` in [pairs.py](pairs.py). Write $N$ for the number of lines, $C$ for the conic count from the Grassmannian and $T$ for the number of twisted cubics given by the [primitive calculation](#small-curve-ideals-flag-i). The ordinary part has the same point product as at the preceding loss. Put
$$
 V=m_r-rd+P(d),\qquad M=m_r-(d+2)r+P(1)+P(d+1),\qquad M-1=V-i-r .
$$
The correction to that product is
$$
 (-1)^{M-1}N(M-1)\begin{cases}
 (e+4)C-\binom N2 & d=1,\\
 (e+2)C-T & d=2 .
 \end{cases}
$$
In the second line the bracket is equivalently $\binom N2-h_{1,2}[3]$.

### Two positive curve degrees with one unit of slack

After the [rank-four reduction in degree two](#further-reductions-at-ranks-four-to-six) the only cases are the two full signatures of the first pair. The first-curve degree in the second signature is one, with no possible genus loss. If the second curve $U$ is maximal it is a smooth conic or plane cubic. It is disjoint from the line $L$ on the generic quintic. For the cubic the line-incidence dimension count is the one in the [primitive cost-two argument](#cm-curves-and-their-deformations). The finite colength of $F_0+\mathcal O_{P_r}$ in its CM hull can be supported only on $L\cap U$. Away from $U$ it already contains the unit, and away from $L$ it is the CM positive hull itself. Thus the remaining cost is exactly one finite modification.

At intrinsic loss one the new $U$ is a pair of distinct skew lines for $d=1$, or a twisted cubic for $d=2$. This uses the same [small-curve classification](#small-curve-ideals-flag-i). In particular a ribbon on a rigid line has characteristic at least three. A twisted cubic and a line are disjoint on a general quintic. A twisted cubic has twelve parameters in its span, with four more for the span. Marking a point and a line through it gives at most twenty parameters, whereas restriction of quintics has rank $16+6-1=21$. Surjectivity follows by restricting the ideal generators of the cubic to the line after removing the meeting. A line with two or three intersections is in the span, determined by its length-two subscheme on the cubic, and its intersection has length at most two by quadratic generation. In that case the count is at most eighteen parameters with twenty conditions. The same normal and restriction tests apply to the isolated conics and cubics as in the original calculation.

Use the cone presentation of the [two ideals](#the-family-with-two-curve-ideals). In the disjoint case all tensor restrictions are onto. In fact the ideals of the conic, plane cubic and twisted cubic have generators of degrees at most two, three and two respectively. When restricted to the line, the linear equations of the span and a possible plane equation generate the required sections in degree $r$. For example, with just one independent linear restriction use that generator for all values except at its zero, and an equation nonzero there for the remaining value. This applies also to the twisted cubic when the line lies in its span, using the basepoint-free quadrics on the line. For two skew lines containing $L$, first use the tensor-square calculation for $L$ and then restrict to the other line. Products of the linear forms through $L$ already give all the quadrics on that other line. For a third line disjoint from both, products of their respective linear forms likewise evaluate. Thus the same rigidity argument recovers the presentation in families with tensor dimension $M$ or $M-1$ respectively. The proper-support inequalities and absence of an ordinary section are unchanged. All new curve spaces here are isolated and smooth.

At a mark on the first family, the incidence with a support gives $M-1$ in Euler number off the two curves. On either curve the sheaf has one additional generator precisely when the support is singular there, giving $M+(M-2)$. The two normal coefficients vary independently because the product ideal is generated in the stated degree. The local point equations are regular. Indeed one can vary a support coefficient at a nonzero ambient value, or use the two transverse motions when only the canonical value survives. In the ideal orientation a nonzero generator value evaluates one linear relation by its normal coefficient, and the syzygy by a transverse motion. Since $L,U$ are disjoint this suffices everywhere. The signed count is therefore
$$
 (-1)^{M-1}NC(M-1)\big(e+e(L)+e(U)\big).
$$
The second family has the opposite sign and no remaining mark. Only when $U$ is a pair of lines containing $L$ do zero determinants have to be deleted. The deleted Euler number is $N(N-1)(r+3)$ by the determinant of the conormal on the shared line. It cancels the support excess computed next.

### Ordinary degree one at the longer length

In the surface ideal chart write the fixed curve as $R$ and consider a quotient of $I_R$ of length $n=r+2$. If evaluation fails, choose a functional killing $H^0(I_R(r))$. The dual of the cyclic module generated by the functional is a quotient of the original finite module. We may therefore test a quotient $\mathcal O_Z^*$ where $\mathcal O_Z$ has length at most $n$ and the star is the finite vector-space dual. The three generator images in this dual annihilate the polynomials of degree $r-1$. Any smaller length evaluates by the preceding degree-one argument, including length $r+1$.

At length $n$ write $h(j)$ for the value rank of ordinary polynomials of degree at most $j$ in this algebra. Until saturation $h$ increases by at least one, by multiplying by the affine coordinates. If the three images span at least a two-space, then $h(n-3)\le n-2$, forcing $h(1)\le2$. If their span is one, its generator defines a perfect multiplication pairing, since it generates the whole dual. Then $h(1)+h(n-4)\le n$ by orthogonality. When $h(1)\ge3$ one has $h(n-4)\ge n-2$ and this is impossible. Thus in either case the scheme is collinear. It lies on a line $L\subset X$ because $n>5$. For $L=R$ the conormal in twist $r$ is $\mathcal O_L(r+1)^2$, generated on global sections by the ambient normal sequence since $r-5\ge-1$. It evaluates on the full divisor. For $L\ne R$ the curves are disjoint and the linear forms of $R$ span those of $L$. There is exactly one missing direction at the quotient by this divisor.

The configurations are $\operatorname{Sym}^{r+2}L$ for each ordered pair of distinct lines. The support fibre jumps by one. At the singular flags the two full normal variations of $L$ are available even after imposing $R$. To see this first lift the conormal, then correct the restriction on $R$ by squares of the linear ideal of $L$. This works at $r=4$ as well. We are in the [neutral jump chart](#the-jump-and-its-sign) with the fixed disjoint curve added. Its transverse pairing has rank $4n$. The extra-family smoothing uses the quotient $D_L\to\mathcal O_L$ of that calculation together with the unit quotient to $\mathcal O_R$ on the disjoint component. It limits to the ideal of $R$ and the specified divisor. The smoothing dimension is
$$
 (V-1)+2n+1-4n+1=(M-1)-1 .
$$
The jump consequently has sign $(-1)^{V-1}=(-1)^{M-2}$ and size $N(N-1)(n+1)$, cancelling the determinant deletion.

### Ordinary degree two at the longer length

Let $c$ be the characteristic of the CM curve and $n=r+2-c$ the number of points.

* For a smooth conic $n=r+1$. If the functional kills the submodule generated by the two linear forms, only the residual elliptic cubic in twist $r-2$ remains. It evaluates since $n<3(r-2)$. Otherwise the same dual cyclic test forces length $n$ on a line, because the linear generator image kills all values of degree $n-2$. For $r\ge5$ the line lies on $X$ by length. At $r=4$ use the [quintic relation on the divisor](#the-quintic-conic-at-length-five) below. It is disjoint from the conic. The linear forms and the conic equation give all quadrics there, hence evaluation.
* For two skew lines $n=r$. The common linear form evaluates, so its image in the dual must vanish. If evaluation fails the quadratic products of the two ideals have constant proportional images on a collinear scheme of length $n$ since $h(n-2)=n-1$. One of these images generates the finite dual. The line lies in the span by the relation with the linear generator. For $r>5$ it lies on $X$. When $r=4,5$ write the quintic equation in that span as a sum of the four products times cubics. Their constant image vector is nonzero. The Koszul relations make the restrictions of the four products proportional to this same vector on the whole line, since degree-two relations vanishing on the divisor vanish identically. The hypersurface relation on the generator images then kills the corresponding constant combination of cubics. Again it vanishes identically, proving containment. On either original line the conormal evaluates by the two-line adjustment just proved. On any third line the products supply all quadrics by skewness. This excludes the failure.
* Otherwise the curve is a ribbon on $L$, with $c\ge3$. The ideal contains $I_L^2$ and the quotient by that square is $\mathcal O_L(4-c)$, the kernel of $\mathcal O_L(1)^2\to\mathcal O_L(c-2)$. The squares give their full submodule since $r-2\ge n-1$. Their first cohomology in twist $r$ vanishes by the conormal sequence. The remaining line term evaluates since $r+4-c\ge n-1$.

Thus no additional jump occurs here. The ordinary fixed-ideal computation extends to eleven added boxes on a single edge and eighteen on a double edge, with [a separate local proof](CHARGED_PAIRS.md#signed-calculation-at-a-smooth-graph-through-nineteen-points) used for [twenty-two on a single edge](SKEW_PAIRS.md#arithmetic-checks). [line_ideals.py](line_ideals.py) now checks 75,095 and 17,645,949 ordered pairs of charts respectively, in addition to the 659 and 3,334 pairs on the degree-three profiles after the [next quintic extension](QUINTIC_PAIRS.md). The independent product check in [verify.py](verify.py) uses the geometric series for each edge.

## A marked line and an elliptic residual on X6, flag Y

Here $d=1$, $6\le r\le 10$ and $i=r+1$. Use $N=7884$ for the number of graph lines, $e=-204$ and $C=6028452$ for the number of smooth graph conics. As in the [small-curve calculation](#small-curve-ideals-flag-i), $C=h_{1,1}[2]+(e+2)N$. The full-signature and proper-support tests in [pairs.py](pairs.py) are the ones for [one more mark on a pair](#one-more-mark-on-a-pair-of-curve-ideals-flag-y). Rank six uses the [low-rank reduction](#low-rank-reduction-for-the-first-pair) before this test.

With $V=m_r-r-1$, $M=m_r-3r-1$, the addition to the ordinary signed point product is
$$
 (-1)^{M-1}N(M-1)\big((e+2)N-C\big).
$$
[verify.py](verify.py) reconstructs the answer using $-h_{1,1}[2]$ and $M-1=\chi-r$. The calculation below is at the one fixed Hilbert polynomial. In particular the complex describing a marked elliptic curve in the local weight calculation contributes no input invariant.

### Ordinary degree one on the sextic

Test a length-$n$ quotient of $I_{R_0}$ for a graph line $R_0$, where $n=r+1$. As in the quintic proof, a missed functional gives a quotient $\mathcal O_Z^*$ of length at most $n$. Dehomogenize on a common affine chart. If both linear generators map to zero, the map factors through the residual elliptic curve in twist $-2$. Its sections in degree $r-2$ are ambient and separate the full quotient since $n<2(r-2)$.

Otherwise a nonzero generator image annihilates all polynomials through weight $n-2$. In a standard monomial basis ordered by weight, a monomial using the sheet variable to degree $j=1,2$ has weight at most
$$
 2j+\lfloor n/(j+1)\rfloor-1\le n-2
$$
by counting its divisors. We use the monic sextic relation, breaking ties in favour of eliminating the sheet cube. A missing monomial must be a pure ordinary power of degree $n-1$. Hence the basis is $1,t,\ldots,t^{n-1}$. Ordinary coordinates have degree at most one in it and the sheet coordinate degree at most two, by multiplying up to the last power. This places $Z$ on a graph line on $X$ since $n>6$. For a different graph the projections are skew, so the two linear entries already give all sections of $\mathcal O(r)$ there. On $R_0$ itself the restriction is $\mathcal O(r+1)^2$, generated on global sections by the ambient normal sequence with relation of twist $r-6$. Both separate $Z$. There is no jump in the ordinary part.

### The two positive degrees

The line $L$ in the second signature is rigid. At intrinsic loss one the other curve is a smooth graph conic, by the degree-two classification. It is disjoint from $L$. For a meeting over a plane not containing the projected line, count seven line parameters, a point, two plane parameters, four conic parameters and four lift parameters. The 18 parameters face 19 independent sextic conditions. For a plane containing the projected line there are at most $7+1+5+5-s$ parameters if the common length is $s=1,2$. Matching the lift imposes $s$ conditions also at a tangent. There are $20-s$ sextic conditions. Indeed on the graph line the linear and two quadratic equations of the conic generate the ideal of their common divisor in degree six. Restriction to the conic is onto. The tensor dimension is $M-1$ with no zero determinant, by the [two-ideal argument](#the-family-with-two-curve-ideals). This gives $(-1)^{M-2}NC(M-1)$.

At intrinsic loss zero the second curve is the smooth elliptic residual $E$ of a graph $R$. Write $D_E$ for the dual of its surface ideal. For $L\ne R$ the curves are disjoint by skew projection and one mark gives $(e+2)(M-1)$ before the sign, as in the quintic proof. When $L=R$ there are four transverse contacts $\Sigma$. On the pencil the line is cut by the graph equation of weight two and the residual by the weight-four factor. The four simple roots and smooth residual hold for a general sextic containing the graph, since this factor varies freely. They hold simultaneously for the finitely many graphs on a general threefold by the same incidence dimension count. The tensor space still has dimension $M$. Its determinant is injective since $L$ is not contained in $E$. Locally at a contact it gives the product ideal of the branches. Sections in degree $r$ generate the product since the ideals have generators through degree two and four respectively.

Two cases now use the last unit of loss. One is a mark on the ordinary CM pair $F_0$. The other is a CM sheaf $F$ for which $F+\mathcal O_{P_r}$ has colength one in $D_E$. This can occur only at a contact. The two cases have different local weights and both must be included.

### A mark at the contact

Use local coordinates with $L=(y,z)$ and $E=(x,z)$. Write the determinant as
$$
 P=x(ay+bz)-z(cy+dz).
$$
All four initial coefficients vary independently. With generators $u=y$, $v=z$ and the adjoined generator $w$ of the dual ideal, the three relations for $F_0$ are
$$
 zu-yv=0,\qquad xw=cu+dv,\qquad zw=au+bv .
$$
They also follow from the square presentation, whose determinant is $P$ up to sign. Use the same letters for the projective values of a quotient at the mark. When $(u,v)\ne0$, one point motion and two coefficients give independent equations. At the fixed contact the integral over supports is $2(M-2)$ for these values, using a projective direction and a free affine coordinate. The single remaining value $[0:0:1]$ is allowed on every support and contributes $M$. For its sign take $w=1$ and eliminate $x,z$. The last equation has form
$$
 vY+a u^2=0,\qquad Y=-y+bu
$$
with coefficients evaluated after substitution. At $a(0)=0$ its coefficient varies freely in the support parameters. At other points of the two curves the regular one-mark test applies. Thus if the canonical mark has the regular sign, the integral per coincident pair before that sign is
$$
 (e-2+4)(M-1)+(2-8)2(M-1)+4\big(M+2(M-2)\big)
 =(e+2)(M-1)-4 .
$$

### The extra CM sheaves and the limit

Put $W=H^0(I_L\otimes I_E(r))$. The colength-one defect at $p\in\Sigma$ gives a quotient $D_E\to\mathcal O_L(p)$ with the unit mapping to the canonical section. Indeed $D_E/F$ contains $\mathcal O_L$ with length-one quotient. It has depth at least one since $F,D_E$ are CM. Therefore it is annihilated by $I_L$ and is a line bundle on $L$. Conversely this quotient gives precisely the required intersection and sum. There is no ambiguity in extending the prescribed unit map since $E$ does not contain $L$.

The supporting sections form a space $W_p$ obtained by allowing the full intersection ideal at $p$, retaining the product ideal at the other contacts. Locally the difference is the class of $z$. Thus $\dim W_p=M+1$ by the higher vanishing for the product. Write $P=xA-zB$ with $A\in(y,z)$ and $B(p)=t$, the extra coordinate up to sign. The quotient on the adjoined generator is $B|_L$ in a frame where the unit has value $x$. This follows from $xw=B$, $zw=A$. It is onto exactly when $t\ne0$, and the surface is then smooth at $p$. At $t=0$ the limit of the kernels is the marked pair with quotient $[0:0:1]$ at $p$. Indeed the image is locally $(x,t)$ on $L$ times the parameter space, flat over that space, and the extra special-fibre class is generated by the image of $w$ after subtracting its unit multiple. This constructs a smooth parameter family through every such mark, with parameters the $M-1$ projective support variables and $t$. Its $t$ tangent changes the linear term in $z$ of the determinant, whereas all marked deformations in the preceding incidence have determinant in the product ideal. The slope and section exclusions are unchanged since the new kernels are contained in $D_E$ and the unit survives in the quotient.

### Weights on the contact and its extra family

First use the cyclic chart of $F_0$ and the shifted point, as in the [single missed evaluation](#a-single-missed-evaluation-on-a-graph-flag-j). The unhindered equations eliminate two pairs. The remaining reverse variable $s$ multiplies a function reducing to $vY+a u^2$ at $s=0$, up to a unit. The number of smooth ambient coordinates is $M-1+3+1=M+3$. The Morse lemma with parameters applied **inside** this factor separates $vY$. The extra family just constructed projects isomorphically as a germ to $s$ and the $M-1$ support parameters. Indeed at $s=0$ it is the full canonical-mark locus, and its transverse tangent is nonzero modulo the incidence tangent, detected by the linear determinant term.

For $s\ne0$ this critical family has $v=Y=0$. The residual factor and its $u$ derivative vanish on it, using constancy of the critical value. These identities extend to $s=0$. Translate $u$ by the critical graph and divide twice by $u$. This gives the potential
$$
 s(vY+\alpha u^2).
$$
The coefficient $\alpha$ is a unit if $a(0)\ne0$, and otherwise a coordinate since its support differential there is a nonzero multiple of that of $a(0)$. Absorb a unit by a square root. The circle action of weights $-2,1,1,1$ on $s,v,Y,u$ preserves the potential with no fixed point on a nonzero Milnor fibre. Thus the sign at the marked limit is $(-1)^{M+3}=(-1)^{M-1}$, as used above.

To integrate over the **entire** extra family one must also check where the rank of the quadratic part changes away from the limit. Use
$$
 A_0=I_L,\quad T_p=[\mathcal O_X\to\mathcal O_E(p)],\quad
 B_p=R\mathcal Hom_X(T_p,\mathcal O_X)(-r)
$$
with the unit in degree zero. The same sheaves, including the marked limit, are the cones of the nonzero maps $B_p\to A_0$. To see this, duality gives a triangle
$$
 \mathcal O_E(-r-p)[-2]\longrightarrow\mathcal O_X(-r)\longrightarrow B_p .
$$
A map to $I_L$ gives a determinant in $H^0(I_L(r))$ whose restriction in $I_L\otimes\mathcal O_E(r+p)$ vanishes. Restriction here includes multiplication by the point section. The kernel is $W_p$ by the calculation below. The cone extends $\mathcal O_E(-r-p)$ by $I_{L/P_r}$. Concretely its local generators at the contact are $y,z$ and the extra generator $yw$ modulo a unit multiple, with $y$ a uniformizer on $E$. Indeed $y w$ has zero image on $L$, its class generates the point-twisted canonical quotient, and its products by $x,z$ are $yB,yA$. This is the pullback of the dual-ideal extension to $\mathcal O_E(-r-p)$ with the indicated lift to $I_{L/P_r}$. One can check the lift directly with the Koszul resolution of $(x,z)$, where the null homotopy uses $yA,yB\in I_L$. These formulas hold also at $t=0$ and cut out the marked kernel there. Off $p$ use the original two-ideal presentation.

Here are the deformation spaces needed for an analytic cyclic chart at $A_0\oplus B_p[1]$.

* The diagonal for $A_0$ is rigid. The one for $B_p$ is the smooth motion of $p$ on $E$. In fact $T_p\to\mathcal O_X$ is unique up to scale and lifts, since $\operatorname{Ext}^1(T_p,\mathcal O_X)=H^1(\mathcal O_E(p))^*=0$. The cone recovers the flat deformation of the line bundle with its section. A flat deformation of this locally cyclic sheaf recovers its flat support by the annihilator, with a line bundle on it. The curve is rigid and the section cuts out a simple point. Negative diagonal groups vanish and the only endomorphisms are scalars by the triangle and the injection $\operatorname{Hom}(\mathcal O_E(p),\mathcal O_E(p))\to H^0(\mathcal O_E(p))$.
* The complex computing the forward maps and obstructions is
$$
 H^0(I_L(r))\longrightarrow H^0(I_L\otimes\mathcal O_E(r+p)).
$$
Indeed the higher tensor with $\mathcal O_E$ vanishes for $I_L$ by the transverse branch equations. Its ordinary restriction is an extension of $\mathcal O_E(-\Sigma)$ by a length-one torsion summand at each contact. Both terms have the required higher vanishing after twisting. Untwisted by $p$ the map is onto by the tensor vanishing. Multiplication by the point section kills the torsion at $p$ and misses one free value and one torsion value. The kernel and cokernel dimensions are $M+1,2$. By CY duality this gives $M+1$ forward and two reverse degree-one variables, with no cross maps in degree zero or below. In particular the arrow $A_0\to F$ is unique up to scalar. For a different graph the same higher vanishing reduces its Hom to $F$ to its Hom to $I_L$, which is zero.
* With $b_0$ the displacement of the point along $E$, the obstruction linear in $b_0$ is, in a suitable basis, $(b_0t,0)$. On the torsion summand at $p$ the varying point section vanishes to first order. The free component of the restriction of any element of $W_p$ was already zero before multiplication, so there is no second component.

Use the analytic cyclic potential and the strictly triangular slice as in the earlier [local calculation](https://arxiv.org/abs/2306.00771). Denote the forward vector by $X\in W_p$ and the reverse variables by $Y_1,Y_2$. The potential has equal degrees in $X,Y$ by vertex rescaling. There is no diagonal potential. The term linear in the reverse variables starts with $b_0 tY_1$ and the remaining linear terms are divisible by $b_0^2$. At $b_0=0$ the quadratic part in $Y$ is $Y^{\mathsf T}H(X)Y$ for a symmetric matrix of homogeneous quadratic forms. This computation applies at every nonzero $X$, since one can rescale into the convergence neighbourhood and remove the free projective scaling.

At $t=0$ the tangent dimension at the canonical mark is $M+3$, exactly the ambient dimension in this second chart. Its Hessian is zero there. Therefore $H=tK$ with $K$ a matrix of linear forms. Moreover $K_{22}$ cannot vanish identically on $t=0$. Otherwise at a general such point the initial cubic would be a product of three independent linear forms
$$
 tY_1\big(b_0+K_{11}(X_0)Y_1+2K_{12}(X_0)Y_2\big).
$$
The possible terms $b_0^2Y_j$ have a forward coefficient vanishing on $W$ since every section in $W$ lifts for every moving point. More explicitly, choose the forward coordinates over the point disc by splitting off the constant subspace $W$ of the kernel of restriction. In the two-term complex, after eliminating the invertible block, the residual map vanishes on that subspace for the entire disc. This analytic linear choice, with identity at the centre, does not change $H$ there. The zero set of the quadratic equations of a triple product is a union of linear spaces. In the first chart the cubic at general $a(0)\ne0$ is $s(vY+\alpha(0)u^2)$. The zero set of the quadratic equations has an irreducible nonlinear component $s=0$, $vY+\alpha(0)u^2=0$. The two spaces of quadratic equations must be equivalent under the linear tangent isomorphism of the two minimal germs, a contradiction.

Finally set $t=1$ on the affine space of extra CM supports. The $b_0,Y_1$ pair is nondegenerate. Splitting it off leaves $Y_2^2(K_{22}(X)+O(Y_2))$ since the entire zero-reverse locus at $b_0=0$ is critical. Off the affine hyperplane $K_{22}=0$ the sign is $(-1)^M$ and that locus has Euler number zero. On the hyperplane the model is $Y_2^2 Z$ with $Z$ a coordinate. Its Milnor fibre has Euler number zero, so the sign is $(-1)^{M+1}=(-1)^{M-1}$. The hyperplane contributes one in that sign. This restores exactly the one missing unit per contact. Summing over the four contacts and all graph pairs gives the stated correction.

## A marked line and a moving quartic on X5, flag Y

Here $5\le r\le10$, $d=3$ and $i=r$. Put $V=m_r-3r$ and $M=m_r-5r+1$, so $M-1=V-i-r$. The [marked calculation](pairs.py) adds to the ordinary [degree-three ideal answer](#small-curve-ideals-flag-i)
$$
 (-1)^{M-1}(M-1)\,4(e+2)N^2 .
$$
[verify.py](verify.py) reconstructs the factor $4(e+2)$ from $h_{1,0}[1]+8$ and uses the independent products for the ordinary ideal. In rank four more signatures appear and this argument does not supply the next value there.

### Restriction for the cubic with points

In the [first-pair degree-three estimate](#restriction-on-the-ordinary-ideal-chart) one can save another degree. For the plane cubic the two linear entries already evaluate on $r$ points. The residual conic in twist $r-3$ also separates them by $r\le 2(r-3)+1$. For the twisted cubic the quadrics suffice at length $r-1$. Otherwise write $c=\chi(\mathcal O_{C_0})\ge2$ and $n=r-c$. The two-linear-combination argument there gives all restrictions in degree $c$ in the generic rank-two case since the kernel has degree $-1-c$. In the rank-one case $3+2a\le c=3+3a$. These are restrictions from ordinary polynomials on the threefold. Also $H^1(\mathcal O_{C_0}(c-1))=0$ by generation in degree two on projection to the line. This gives regularity in degree $c+1$, enough since $r-(c+1)=n-1$. At $n=0$ only restriction in degree $c$ is needed. The fixed-ideal calculation now goes through four added boxes on the straight degree-three profile and five on the fork.

### The quartic family with a mark

The signature and slope tests in `marked_correction` apply. The second positive degree is four. There is no intrinsic loss-one curve of degree four and genus two. Nonconstant functions would violate the split bound since $P(x)+P(4-x)<1$ for every proper split. A nonplanar curve with only constant functions has a hyperplane slice with at least three linear and four quadratic values, giving genus at most one. A plane CM quartic has genus three.

The maximal curve $U$ is the quartic residual to a line $R$ in a plane $\Pi$ through it. The planes form $\mathbb P^2$. No line is contained in $U$, by the [quartic argument](#the-nonplanar-competitor-and-primitive-cost-four). The universal quartic $\mathcal U$ is the blowup of $X$ along $R$. In fact it is the closure of the graph of projection from $R$. For a point off $R$ the plane is uniquely determined. On $R$ the equation left after division by the line equation is the nonzero normal-linear equation on the plane parameters. This gives the projective normal fibre, with the scheme structure of the blowup by the same local equations. Thus $\mathcal U$ is smooth and $e(\mathcal U)=e+2$ even though a quartic fibre may be singular.

Let $L$ be the first line. The locus of contacts in $\mathcal U$ is the inverse image of $L$. For $L\ne R$ it is a line of codimension two and Euler number two. For $L=R$ it is the exceptional surface of codimension one and Euler number four. These are counts of the **total** loci, so branching over the space of planes requires no simple-root assumption.

The dimension $M$ of the ordinary tensor space and the smooth CM pair family come from the [two ideals](#the-family-with-two-curve-ideals). The product is generated in twist $r\ge5$. At each contact one also has all four tensor coefficients independently. Indeed the ideal of $U$ has generators through degree four and that of $L$ through degree one. Away from the contacts the usual one-mark test works. At a canonical mark of $U$ use smoothness of $\mathcal U$, allowing the plane to move together with the point.

At a contact use $I_L=(y,z)$ and $I_U=(x,z-\beta)$ in coordinates on the product of $X$ and the base of planes. For $L=R$ take $\beta=0$. One common generator is supplied by a plane equation independent on the threefold, and the residual equation restricts on the line to a function with nonzero derivative in the plane parameters at a zero. To see the common generator description, on the line the ideal of $U$ is the single residual equation. Subtract a multiple of a lift of this equation from the other generator. The resulting generator in $I_L$ has nonzero normal derivative by smoothness of the universal incidence. Thus $x,y,z$ are independent on the total space even over a singular quartic. For $L\ne R$ take $\beta$ a parameter transverse to the planes meeting $L$. The quartic is smooth at the meeting, by the basepoint-free pencil on the smooth hyperplane section spanned by the two lines, as in the [cost-three calculation](#the-cost-three-curve-with-a-mark). On $L$ one equation cuts a simple point and after subtracting its multiple the other is a unit times the transverse parameter. These give the stated local equations.

At the fixed contact the ordinary mark contributes $M+2(M-2)$ as in the [elliptic calculation](#a-mark-at-the-contact). The canonical value has one remaining equation
$$
 vY+u(\beta+a u)=0
$$
after two independent eliminations. In the persistent case $\beta=0$ the coefficient $a$ is free at its zero. In the other case $\beta$ is an independent coordinate. The extra CM family and its limit are described next.

### The extra direction for the quartic

The defect-one quotient is $D_U\to\mathcal O_L(p)$ with prescribed unit, by the same depth proof as for the elliptic contacts. This includes a nontransverse meeting in a single fibre. At such a point put $\beta=0$ and write $P=xA-zB$ with $A\in I_L$. The class of $B$ on $L$ modulo $x$ measures the difference between intersection and product ideals. Indeed $x|_L$ is a nonzero divisor and $z$ is the common equation. In a parameter $\tau$ on $L$ vanishing at $p$, the new condition is $\tau B|_L\in(x|_L)$. Thus the allowed difference is precisely the one-dimensional socle at $p$ even at a multiple root. The adjoined generator maps to $\tau B|_L/x|_L$. The quotient is onto when its value $t$ at $p$ is nonzero. The supports have dimension $M+1$ before scaling, by the higher vanishing of the tensor ideal. At $t=0$ the flat image argument with $(\tau,t)$ gives the canonical mark.

For details of the deformations, let $J_p=\mathcal Hom_U(I_{p/U},\mathcal O_U)$. This is an extension of $k_p$ by $\mathcal O_U$ since the plane quartic is Gorenstein. It is the nonsplit extension, with no point submodule, also at a singularity. Use
$$
 T_p=[\mathcal O_X\to J_p],\qquad B_p=R\mathcal Hom_X(T_p,\mathcal O_X)(-r).
$$
There is a triangle $I_U\to T_p\to k_p[-1]$. The last arrow to $I_U[1]$ is the nonzero extension class. This follows by the unit sequence of $U$ and depth on $X$. The diagonal chart of $T_p$ is exactly the smooth universal quartic. Indeed the two objects $I_U,k_p[-1]$ have only scalar degree-zero maps and no negative maps by depth. The nonzero arrow space $\operatorname{Ext}^2(k_p,I_U)$ has dimension one by duality and the length-one free resolution of the curve ideal. The reverse space $\operatorname{Hom}(I_U,k_p)$ has dimension two. The equations for keeping this arrow while moving the point and curve are the two curve equations at the point, by dualizing the same resolution. Their derivatives are independent on the product by smoothness of $\mathcal U$. In the cyclic chart the two reverse entries therefore eliminate with those equations. The remaining three directions are realized by the actual point and curve family. This argument needs no vanishing of $H^1(J_p)$.

The cone of a nonzero map $B_p\to I_L$ with nonzero determinant is the sheaf just described. In fact dualizing gives the triangle with first term $\omega_U(-r)I_{p/U}[-2]$ in place of $\omega_U(-r-p)[-2]$. It supplies the extension of this point ideal in the canonical quotient by $I_{L/P}$. Locally take the kernel of the quotient above. Its projection to $D_U/\mathcal O_P$ is exactly the indicated point ideal for $t\ne0$, and the same is true of the canonical mark at $t=0$. The kernel restricted to the unit is $I_{L/P}$. The determinant condition for lifting this extension is the restriction to $I_L\otimes J_p(r)$, by the tensor-dual adjunction. This is precisely the socle condition since passing from $\mathcal O_U$ to $J_p$ kills the one socle direction described below. There is no other lift at fixed determinant, since $\operatorname{Tor}_1(I_L,J_p)=0$ by the two-generator sequence and the absence of a common curve component. Equivalently a morphism from the point ideal of the canonical quotient to $\mathcal O_L$ is zero by purity. This also identifies the limits in families.

Here is a useful direct check of the relative arrow complex, including the derivative at contacts. Tensor the triangle $I_U\to T_p\to k_p[-1]$ in the derived sense with $I_L(r)$ and take cohomology over $X$. The first term is the ordinary tensor bundle $W$ of rank $M$ in degree zero. The last is given by the two-generator sequence at the point, shifted once. Locally on the smooth base $\mathcal U$ the triangle splits as complexes, since a map from a two-term complex of free modules in degrees zero and one to $W[1]$ vanishes there. Thus the full forward complex is locally
$$
 W\ \oplus\ [\,\mathcal O\xrightarrow{(z(p),-y(p))}\mathcal O^2\,]
$$
in degrees zero and one, in local frames. At a contact the extra scalar is $t$ up to a unit. The kernel appearing on restriction from $\mathcal O_U$ to $J_p$ is the image of $\operatorname{Tor}_1(I_L,k_p)$, one-dimensional and killed by the maximal ideal at the contact. This is the socle used above. Away from the contact locus the scalar has to vanish. These complexes also give vanishing of the negative and degree-zero cross groups for the two-object chart by duality.

The derivative in the position of the point thus has rank $c$, the codimension of the contact locus in $\mathcal U$, when multiplied by nonzero $t$. At $t=0$ the tangent of the additional family in the $t$ direction is outside the incidence of marked ordinary pairs. To check this even at a multiple contact, that family carries its lifted arrow from $I_L$. In the marked incidence such a lift would have to be the ordinary arrow to $F_0$ up to scalar, since the latter is unique and persists. It must therefore have $u=v=0$. These deformations are exactly the canonical marks along the varying quartic, and their cones on the lifted arrow recover $B_p$ with $t=0$. There is no ambiguity in the lift since $\operatorname{Hom}(I_L,F)=\mathbb C$ by the same arrow complex. This excludes the transverse tangent.

For $c=2$ the equation $vY+u(\beta+a u)$ consists of two independent pairs. Its singular set has dimension $M$, the $M-1$ ordinary support parameters and the contact curve. The extra family has dimension $M+1$, so by the one-reverse argument the marked limit has sign $(-1)^{M-1}$. On the whole $t\ne0$ locus the two position coordinates pair with the two reverse entries. This leaves the actual smooth family of dimension $M+1$ and the same sign. The affine support fibre at each contact contributes one.

For $c=1$ the same critical graph and cubic comparison as in the [elliptic case](#weights-on-the-contact-and-its-extra-family) apply with two extra smooth parameters. More precisely, locally choose coordinates on $\mathcal U$ with the contact locus given by one parameter $b_0=0$. The arrow complex puts the linear reverse term in the form $b_0tY_1$. The canonical-mark equation has form $vY+a u^2$ and the three quadratic coefficients at a contact vary independently where required by generation of the tensor ideal. The graph over the remaining $M+1$ support and contact coordinates and the one reverse variable again makes the residual factor divisible by the square of a translated $u$. The marked sign is $(-1)^{M+5}$. In the second chart the tangent dimension at the mark is the full $M+5$, so the reverse quadratic matrix on $b_0=0$ is divisible by $t$. At each fixed contact the cubic comparison with a support having $a\ne0$ forces the remaining quadratic coefficient in the chart $t=1$ to be nonconstant affine. Splitting the independent pair gives sign $(-1)^{M+3}$ on its zero hyperplane, with complement of Euler number zero. This also restores one in the common sign at every contact.

Finally put $b=e(\mathcal U)=e+2$ and $z=2$ or $4$ for the Euler number of the contact locus per ordered pair of lines. In units of $(-1)^{M-1}$ the combined mark and defect integral per pair is
$$
 \begin{aligned}
 &(3e-6-b+z)(M-1)+(6+b-2z)(2M-2)\\
 &\qquad+z\big(M+2(M-2)+1\big)
 =(3e+6+b)(M-1)=4(e+2)(M-1).
 \end{aligned}
$$
This uses the Euler characteristic of the universal incidence for the canonical quartic mark, retaining all singular fibres. Multiplication by $N^2$ gives the stated result.

## Stronger bounds for a minimal equation

These seven further H entries use the same fixed-polynomial argument. At $r=8$ on X5 and X6 the middle degree is its own conjugate and is counted once.

| Model | $r$ | $d$ | $i$ | $j$ | Power of $q$ | $\overline\Omega=\Omega$ |
|---|---:|---:|---:|---:|---:|---:|
| X5 | 8 | 20 | 5 | 40 | $-250/3$ | −129,134,806,206,449,250 |
| X5 | 9 | 20 | 5 | 49 | $-8725/72$ | 190,894,930,913,881,500 |
| X5 | 10 | 19 | 4 | 58 | $-51167/300$ | −278,420,138,749,487,500 |
| X5 | 10 | 20 | 5 | 59 | $-1021/6$ | 269,498,725,996,068,000 |
| X6 | 8 | 12 | 4 | 25 | $-53$ | 127,795,858,344,528 |
| X6 | 9 | 12 | 4 | 30 | $-1829/24$ | 187,513,549,159,728 |
| X6 | 10 | 12 | 4 | 36 | $-1061/10$ | −263,355,016,495,032 |

### Genus test on both pieces

In [bounds.py](bounds.py) `minimal_gap` uses the [minimal equation test](#genus-and-hyperplane-containment) with one refinement. In the split on a minimal degree $a$ equation write $v=a-b$. For the residual pieces of degrees $x,n-x$ on equations of degrees $b,v$ respectively, use
$$
P(x)+vx+P(n-x)-[b>1]\,\mathrm{gap}(k,x)-[v>1]\,\mathrm{gap}(k,n-x).
$$
Indeed, a linear equation for either piece on a factor of degree at least two would multiply with the other factor to give a lower-degree equation of the whole curve. This follows by multiplication on the residual exact sequence, including on repeated factors. A finite defect in the plane restriction causes no problem. The product then vanishes generically on every component, and its image in the CM curve would be zero-dimensional and hence zero.

In the cubic semistable case we need two extra tests. To give $p_a-1\ge P(n)-4$, the CM ideal would have
$$
 E\le 3n/2+n^2/(6k)-P(n)+4.
$$
This is $8/15$ at $(k,n)=(5,19)$ and $0$ at $(3,12)$. The [projection enumeration](projection.py) with `no_section=False` has no surviving list at those ceilings in residues $4$ and $3$ respectively. This tests all lists including those with sections, and lower energies only tighten the inequalities. Elsewhere we retain the earlier rank-two bound and the one-point inequality.

For $(3,12)$ the same list remains empty at the stronger ceiling $E=1$. The table includes that improvement. The five columns below are upper bounds for $p_a-1$ according to the least equation degree. The last column subtracts the maximum from $P(n)$.

| $k$ | $n$ | $P(n)$ | 2 | 3 | 4 | 5 | At least 6 | Gap |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 5 | 19 | 44 | 39 | 39 | 31 | 9 | −29 | 5 |
| 5 | 20 | 50 | 44 | 43 | 37 | 15 | −24 | 6 |
| 5 | 31 | 110 | 105 | 99 | 96 | 96 | 60 | 5 |
| 3 | 12 | 30 | 24 | 24 | 19 | 5 | −19 | 6 |

At degree 19 the complementary degree is 31, so both improvements matter. The degrees 20 and 12 use complementary degrees 20, 25 or 30 and 12, 15 or 18. The section, primitive evaluation and opposite evaluation tests in [coefficients.py](coefficients.py) are still required.

### The two neutral reductions

At degree 20 the low equation on the quintic has degree four. That suffices to separate every length-five scheme, since its largest possible standard monomial has degree four. The complementary equation has degree at least four. At rank eight the two tests coincide, the middle stability gap is $5/4-5/56>0$ and the characteristic $345$ rules out multicover subtraction. Thus the [length-five argument](#length-five-in-the-middle-sector-of-rank-ten) applies, including the one-mark calculation on CM cost four. At degree 12 on X6 the degrees of both equations are at least four, the weighted bound through length four. Use [the neutral primitive calculation](#neutral-primitive-reduction), including the isolated cost-three charts with one mark. At rank eight the middle stability inequality is strict.

### Four marks at degree nineteen

The primitive residue is a quintic line up to duality. There is no CM loss one. At CM loss four take the primitive index directly. At loss three the [one-mark proof](#one-remaining-mark-on-a-primitive-cm-sheaf) applies, with both evaluations tested. At loss two the primitive CM module up to duality and twist is the [elliptic quartic ideal](#cm-curves-and-their-deformations). It is isolated and reduced on a smooth surface for general $X$. To see this, the choice of its span and a pencil of quadrics in that span has dimension $4+16=20$. Quintics evaluate onto the complete intersection, a space of dimension 20 by its Koszul resolution. Singular complete intersections form a proper lower-dimensional locus, and a general equation through a smooth member has smooth hyperplane section along it by variation of the two cubic coefficients. The ideal twist $I_{E/S}(1)$ has no sections, its dual twist has just one, and their first cohomology vanishes by linear restriction. Thus the section recovers and lifts the curve. The remaining two marks use the smooth-surface argument.

It remains to check the ground line with four marks. We extend the [argument for three marks](#three-marks-on-the-ground-primitive-chart). The annihilator scheme of a quotient module of length at most four on a smooth threefold has length at most four. The cyclic and dual cyclic cases are immediate. For a direct sum take the union. Otherwise both top and socle have dimension at least two. A socle vector outside the radical would split off a simple, so the radical and socle agree and have dimension two. The annihilator algebra is then spanned by the identity and at most three square-zero coordinate operators.

Use the same incidence with frames as for three marks, working on smooth configuration strata. In the last module type the coordinates are three maps from a two-dimensional top to a two-dimensional socle. The strata of spans follow from a matrix, a matrix pencil or a hyperplane of matrices, according to dimension. For a pencil the projective determinant has two simple roots, a double root or vanishes identically. In the last case there is a common kernel or image. For a hyperplane the dual matrix has rank one or two. In particular these configurations admit finite smooth orbit stratifications under coordinate and frame changes. For direct sums of two tangents at the same point one separates coincident and distinct directions. The cyclic algebras and their duals use the length-four strata of the neutral calculation.

Inside an ambient hyperplane through the line the two normal entries are independent linear coordinates. The two remaining coefficients in the hypersurface equation are quartics, evaluating freely on any annihilator scheme of length at most four. Away from the line one uses just the determinant equation. At a nonfree point of the module on the supporting section the removed ambient normal coordinate is transverse to that hyperplane, exactly as with three marks. The simultaneous incidence therefore descends by generic smoothness. Motions on the annihilator scheme can be realized by volume-preserving jets in a spare normal coordinate for embedding dimension below three. At embedding dimension three the annihilator is $\mathfrak m^2$. A scalar dilation on its tangent space is absorbed by rescaling the socle relative to the top, so the volume constraint removes no required variation. The point weights through length four were [checked separately](#point-weights-for-the-longer-rows). This proves the required extension of the ground term.

For all six entries [verify.py](verify.py) inverts the point convolution on the rational export and recovers $(-1)^{L-1}(L-i)h_{1,\ell}[j_0+i]$, with $\ell$ the primitive residue and $j_0$ its first supported grade. The five neutral entries also agree at each fixed degree after stripping the rank-dependent factors.

## Low-rank reduction for the first pair

This argument covers six additional coefficients. Here $j$ in the CSV is the **absolute** Fourier grade. Write $i$ for loss, $i_0=r+P(d)+1-P(d+1)$ for the [first pair](#first-pair-of-nonzero-curve-degrees-flag-y), $D=kr-d$ and $t=D-k$. The [numerical test](pairs.py) is `pair_test`. No curve-invariant value enters the reduction.

| Threefold | $r$ | $d$ | $D$ | $i_0$ | Losses used here | CSV grades | $\overline\Omega$ in grade order |
|---|---:|---:|---:|---:|---|---|---|
| X5 | 4 | 3 | 17 | 3 | 3 | 9 | 393728485161875 |
| X6 | 6 | 2 | 16 | 4 | 4, 5 | 10, 11 | 989748160781508, −46295180118603648 |
| X8 | 7 | 1 | 13 | 5 | 5, 6 | 9, 10 | 57314875197535360, −2537181289313344128 |
| X6 | 6 | 1 | 17 | 6 | 7 | 11 | 1367879359368490560 |

### Reduction to a map of a line ideal

Use the positive representative and work on the CM hull $F$. Taking the hull preserves slope semistability and consumes the length of the finite defect from the allowance. An image from the unit or a degree-one ideal on a proper surface of degree $a$ would have slope at least $-a/2-1/(ka)$. Indeed the kernel has divisorial part of degree $a$, and the image has at most one curve degree of vanishing on the surface. Equivalently intersect the kernel with the source in the unit. After removing the divisorial part, any remaining curve degree of the kernel only increases the image slope. The displayed lower bound exceeds $-r/2+d/(kr)$ at every $1\le a<r$. This excludes all the proper images returned by `costs`, since their source has curve degree at most one. Finite changes of the source make no difference by depth of $F$.

It thus suffices to find a nonzero map of the unit or a graph ideal $I_L$ to $F$. Such a map has full surface image. For the latter map identify $F$ with the unit generically on its determinant surface. The intersection with the unit contains the restricted ideal of $L$, so its degree of vanishing is at most one. The [two-ideal construction](#separating-the-two-cases) now gives either a section or the pair of degrees $(1,d+1)$. This reasoning does not require the resulting map to be a factor of the numerical filtration. The remaining signatures to reduce are the twist of degrees $(D,0)$ and the primitive kernels with $(x,y)=(0,0),(1,0)$.

### The complementary ideal

The twisted signature gives a CM curve of degree $D$ with $p_a-1\ge P(D)-i$. A linear equation supplies a section. If there is no such equation, apply the [minimal equation test](#genus-and-hyperplane-containment). In the next table $l=2$ for X5 and $l=3$ otherwise. We show the bound when there is no equation through degree $l$, the largest bound from a semistable surface ideal in degrees $2,\ldots,l$, the largest of all residual bounds except $(a,b,x)=(2,1,1)$, and the bound for this exception. The floor at the left uses the largest loss in the row.

| $(k,D)$ | Required minimum | No equation through $l$ | Semistable | Other splits | Residual line |
|---|---:|---:|---:|---:|---:|
| $(5,17)$ | 32 | 31 | 31 | 31 | 32 |
| $(3,16)$ | 44 | 41 | 40 | 40 | 45 |
| $(2,13)$ | 41 | 37 | 35 | 38 | 42 |
| $(3,17)$ | 48 | 47 | 43 | 47 | 49 |

Here the weak bound $E\ge-ka\gamma$ suffices for the semistable comparison. In a minimal cubic split the part assigned to the quadratic factor cannot have a linear equation, since replacing that factor by the linear one would give a quadratic equation on the whole curve. Use the hyperplane gap of that part. The exceptional quadric split gives a hyperplane equation $f$ for the degree-$(D-1)$ part and a CM residual line $L$ with $f I_L\subset I_C$. This inclusion follows directly from the residual ideal $(I_C:f)$, which is pure as its structure sheaf injects into a twist of the CM curve sheaf. It also works for a doubled hyperplane. Multiplication by $f$ followed by the twisted map now supplies the required map of $I_L$, extending across any finite discrepancy by depth. The composition is nonzero since a linear equation cannot kill the full image of degree $r>1$.

### Lifting through the primitive kernel

Write the extension as $0\to T\to F\to J\to0$, with $T$ a rank-one CM sheaf on the integral $S\in|H|$ of degree $-t+x$ there. It is CM by depth. The hull of $J$ contains the image of the degree-$x$ ideal on the complementary surface. Pull back through $J$ to an ideal $I'$ on $X$. For $x=0$ this is a point ideal $I_Z$. For $x=1$ it is contained in $I_L$ with finite colength. The cost $c$ of $T$ and this colength $w$ satisfy $c+w\le i-x i_0$.

For $x=0$ the lifting obstruction in $\operatorname{Ext}^1_X(I_Z,T)$ is an extension on $S$ of $I_{Z\cap S/S}$ by $T$. Multiplication by the equation of $S$ is injective on $I_Z$, and the extra finite submodule of its restriction has zero Hom and first Ext into $T$. If the surface extension splits, the map lifts and extends to the unit by depth. Otherwise denote the middle term by $Q$. Its rank-two energy is at most
$$
 \eta(t)+i+k/4-t^2/(4k)
$$
since the restricted colength is at most $w$. In table order these upper bounds are $-11/20,-20/3,-55/8,-83/12$. The respective semistable thresholds in residue $t+k\bmod 2k$, up to sign, are $69/20,7/3,17/8,25/12$. Hence there is a destabilizing rank-one subsheaf with torsion-free quotient of degree $-t+z<-t/2$. This quotient receives $T$ nontrivially, since otherwise it is a quotient of the point ideal of rank one and hence has degree zero. Thus $z\ge0$. At zero the inclusion from $T$ is an isomorphism by CM depth, splitting the extension. For $0<z<t/2$ comparison of the two rank-one characteristics requires
$$
 \eta(z)+\eta(t-z)+z(t-z)/k-\eta(t)\le i .
$$
Only $z=1$ survives, with left side $i_0$. The destabilizing subsheaf therefore maps injectively to the point ideal as an ideal of degree one. Removing its finite defect gives $I_{L/S}$ for a graph $L$. Away from a finite set the restriction of $I_L$ on $X$ maps into this subsheaf through its image $I_{L/S}$. This lifts the original map there by the extension description. Extending over that finite set by depth of $F$ gives the required map globally.

For $x=1$ we have $c+w\le1$, with zero allowance on X5. Use duality on $X$ to test $\operatorname{Ext}^2_X(T,I')$. Since $T$ is CM of codimension one, this is $H^1(T^\dagger\otimes I')$ for $T^\dagger=\mathcal Hom_S(T,\mathcal O_S(1))$. Indeed the negative tensor term has support of dimension at most one, so its second and third cohomology vanish. The following cases exhaust the primitive classes.

* On X6 in degree two and X8 in degree one, $T=\mathcal O_S(2-r)$ since no neutral CM sheaf has cost one. Use $H^1(I'(r-1))=H^2(I'(r-2))=0$. The graph has surjective restriction and its ideal is generated through weight $w_X=2,4$ respectively, so an extra quotient of length one is separated in degree $r-1$.
* On X5 and on X6 in degree one at cost zero, $T=I_{M/S}(-a)$ for a graph $M$, with $a=2,4$ respectively. The dual $T^\dagger$ is an extension of $\mathcal O_M(a-2)$ by $\mathcal O_S(a+1)$. After tensoring with $I'$ the first cohomology of both ends is zero. For the surface term apply the preceding restriction check in twist $a+1$. For the line term use disjointness of different graphs, and $I_L\otimes\mathcal O_L=\mathcal O_L(1)^2$ at coincidence. The extra point possible on X6 removes at most one value. A kernel introduced at the left by tensoring has dimension at most one, so the first cohomology still vanishes on the image.
* On X6 in degree one at cost one the primitive classification gives $T^\dagger=I_{C/S}(6)$ for a smooth graph conic $C$, and $I'=I_L$. The [line and conic incidence count](#the-two-positive-degrees) excludes a meeting. For restriction to $C$ the degree-two generators of $I_L$ have no common zero. Two general combinations form a basepoint-free pencil there. Its multiples in degree six give all sections on $C$ by the pencil sequence and surjective ambient restriction in degree four. Tensor $0\to I_{C/S}(6)\to\mathcal O_S(6)\to\mathcal O_C(6)\to0$ with $I_L$. The last term has no higher Tor, and the surface term again has vanishing first cohomology. This proves the assertion.

Consequently $I'$ lifts in every degree-one case. Extension across its finite discrepancy concludes the reduction.

### Endpoint evaluations

On X5 the maximal cubic leaves a conic separating exactly $2(r-3)+1=3$ values. On X6 in degree two the graph conic uses twist $r-2=4$ and the largest required point degree at the marked step is four. The ribbon requires at most two values on the elliptic residual, below $2(r-4)=4$. On X8 the graph case at the marked step uses weight $r-1=6$ for length six, including the sheet variable. Thus the [ordinary jump](#the-jump-and-its-sign) and both [marked-pencil jumps](RESIDUAL.md) have the same normal coefficients as in higher rank. On X6 in degree one the ordinary length seven is strictly between six and $2(r-2)=8$. The products of the graph and elliptic generators have degree at most six, so the four [contact coefficients](#a-mark-at-the-contact) vary independently even here. The original signed calculations therefore apply with no new weights.

## Further reductions at ranks four to six

We continue the [preceding map calculation](#low-rank-reduction-for-the-first-pair). There are eight new pair terms and one ordinary ideal term. All values use the original representative of $d$ and have zero multicover subtraction.

| Threefold | $r$ | $d$ | $D$ | Losses | CSV grades | $\overline\Omega$ in grade order |
|---|---:|---:|---:|---|---|---|
| X5 | 4 | 2 | 18 | 5 | 10 | −77901814681345500 |
| X6 | 5 | 0 | 15 | 7, 8 | 7, 8 | 119413297588008, −2428093898358408 |
| X6 | 5 | 1 | 14 | 4, 5 | 7, 8 | −32701471694640, 1165740554208816 |
| X6 | 5 | 2 | 13 | 3, 4 | 8, 9 | 9144121243860, −578082116400984 |
| X8 | 6 | 1 | 11 | 4, 5 | 8, 9 | 685483294450624, −37006460812258048 |

### Additional signatures and the two inequalities

The proper signatures with $x\le1$ are excluded by the same slope inequality. The others have $x=y$. More explicitly, in a proper signature on $a=r-1$ the surface image has slope $-a/2+(y-x)/(ka)$ by subtracting the characters of the two rank-one terms of degrees $x,y$ and twists $0,-a$. Its saturation can only increase that slope. At $x=y$ it exceeds the prescribed slope because $2d<kr$.

In the twisted cases with $y>0$ the complementary degree is $D+y$. In the primitive-kernel cases with $x=0,y>0$ the degree on the hyperplane is $-(t+y)$, where $t=D-k$. The following comparisons cover both at the largest loss in use. Use the same [section test](#fixed-charge-map-test) for the unit in the hull of the quotient, after pulling back the finite correction. A pole curve on the other side does not increase the colength of that pullback beyond the finite defect. The first positive split cost is the minimum of $\eta(z)+\eta(A-z)+z(A-z)/k-\eta(A)$ for $0<z<A/2$, $A=t+y$. The rank-two bound in each case is already strict. All numbers are checked by `section_gap` and `proper_lift` in [bounds.py](bounds.py).

| $(k,D+y)$ | Largest remaining allowance | Hyperplane gap at least | $A$ | First positive split cost |
|---|---:|---:|---:|---:|
| $(3,14)$ | 3 | 5 | 11 | 5 |
| $(3,15)$ | 6 | 7 | 12 | 7 |
| $(2,12)$ | 6 | 8 | 10 | 8 |

Thus these signatures always give a section. For $y=0$ use [the residual line and the lifting argument](#the-complementary-ideal). The following are the finite checks at the largest loss in each row. The surface bound uses the original quadratic and cubic thresholds on X5 and X6 and the weaker Chern inequality on X8. The residual maximum omits just the line in a minimal quadratic equation. The last two columns test the surface extension for $x=0$. In the unstable test only $z=1$ survives, with cost $i_0$.

| $(k,D)$ | Required minimum | No cubic or lower | Semistable | Other splits | Line | Energy at most | Rank-two minimum |
|---|---:|---:|---:|---:|---:|---:|---:|
| $(5,18)$ | 34 | 27 | 33 | 33 | 35 | $1/5$ | $16/5$ |
| $(3,15)$ | 37 | 34 | 33 | 36 | 38 | $-13/4$ | $3/4$ |
| $(3,14)$ | 33 | 28 | 28 | 32 | 33 | $-8/3$ | $7/3$ |
| $(3,13)$ | 29 | 22 | 25 | 27 | 30 | $-23/12$ | $25/12$ |
| $(2,11)$ | 29 | 24 | 28 | 27 | 30 | $-23/8$ | $17/8$ |

In X6 degree one at loss four even the residual line is excluded. Equivalently the refined gap at degree fourteen is five. The earlier graph-ideal formula therefore applies at this loss with no pair, since length four is separated by the linear generators and the residual elliptic term in twist three.

### The other primitive line lifts

It remains to check $H^1(T^\dagger\otimes I')=0$ for $x=1$, in the notation of [the lifting calculation](#lifting-through-the-primitive-kernel). Use $D_R=\mathcal Hom_S(I_{R/S},\mathcal O_S)$. The primitive classification gives the following exhaustive list. The cost-one column concerns only actual CM sheaves. An additional point on $I_L$ is possible only in the cost-zero column.

| Threefold | $r,d$ | $T^\dagger$ at cost zero | $T^\dagger$ at cost one when allowed |
|---|---|---|---|
| X5 | $4,2$ | $D_C(3)$ for a conic | $D_{M\cup M'}(3)$ for skew lines or $I_{B/S}(4)$ for a twisted cubic |
| X6 | $5,0$ | $I_{M/S}(5)$ for a graph | $D_C(4)$ for a graph conic |
| X6 | $5,1$ | $D_M(4)$ for a graph | no allowance |
| X6 | $5,2$ | $\mathcal O_S(4)$ | none |
| X8 | $6,1$ | $\mathcal O_S(5)$ | none |

For the surface units use ordinary graph restriction and generation. For $D_R(b)$ the additional term is $\omega_R(b-1)$. It has degree at least zero on each rational component. The conics avoid $L$ and on a coincident line use $\mathcal O_L(1)^2$ as before. A possible extra point loses at most one value when the untwisted tensor has vanishing first cohomology and is generated. This gives the required vanishing by the same exact sequence.

For $I_{R/S}(b)$ check first $I_R(b)\otimes I_L$ on $X$. For a twisted cubic and a disjoint line the quadrics through the cubic restrict to a basepoint-free system on the line, so their multiples of degree four evaluate fully by the pencil sequence. For two sextic graphs use the tensor calculation at twist five, including coincidence. The two graph ideals have generators through degree two, hence their tensor in twist five is globally generated and separates a quotient induced by the possible one point of $I_L/I'$. The kernel from tensoring the injection of $I'$ into $I_L$ has finite support. Finally pass to $I_{R/S}(b)\otimes I'$ using $H^2(I'(b-1))=0$, since the kernel possibly lost in the map out of $I'(b-1)$ has dimension at most one. This completes the reduction to the two full cases.

### The quintic conic at length five

We supply the remaining detail of [ordinary degree two](#ordinary-degree-two-at-the-longer-length). Write the conic generators as linear forms $h,f$ and a quadratic $g$, and the quintic as $hA+fB+gC$. If the linear generator images vanish in the dual cyclic test, the residual elliptic cubic in twist two separates five values. Otherwise we have a length-five divisor on a line $T$. Use the standard pairing by the top coefficient in its polynomial algebra. The images of $h,f$ are constants $u,v$ and the image of $g$ is a linear polynomial $l$, by the annihilations in degrees three and two. Assume $u\ne0$. The Koszul relations imply
$$
 u f|_T=v h|_T,\qquad u g|_T=l h|_T .
$$
These hold on the full line, since the degrees are at most two. Likewise $uA+vB+lC$ vanishes identically there, since its degree is four. Multiplying by $h$ proves that the quintic contains $T$. This argument includes repeated points. The disjoint-line exclusion in the original proof now applies. In the skew-pair case the corresponding relations have degrees at most three, so length four already suffices. The ribbon argument only uses $r-2\ge n-1$ and the conormal relation in twist $r-5=-1$.

### The sextic conic at length three

In the [marked pencil calculation](RESIDUAL.md#ordinary-ideals-and-the-two-evaluation-jumps) at rank five a graph conic can have a quotient of length three. Use generators $h,f,q$ of weights $1,2,2$ with $h,f$ ordinary and $q=z-g$ the graph equation. In the dual cyclic test the linear image is zero by weight four. A missing value in weight three requires the basis $1,z,z^2$ on a triple fibre. In fact these are the only divisors of the only possible missing monomial by the weight bound, and the ordinary coordinates must be constants by using also their products with $z$. The two quadratic images are constant multiples of a generator of the dual. The Koszul relations force $h=f=0$ on that fibre and the image of $f$ to be zero, since $q$ is nonconstant in the fibre algebra. Writing the monic hypersurface relation with last generator $q$ gives a monic quadratic cofactor in $z$, which cannot annihilate the generator. This excludes the missing value also on a nonreduced triple fibre.

For the octic pencil the two ordinary generators have only the weight-two relation. The product generators at a contact have weights at most five. In rank six the linear coefficients separate length five in weight five, and the other generator still gives $\mathcal O_L(-4)$. Thus both [residual jumps](RESIDUAL.md) remain valid without any degree-eight conormal relation. For X6 neutral rank five the normal relation instead has twist $-1$, and the [neutral calculation](NEUTRAL.md) uses $n=8$, $n-1>6$ and $r\ge 2w$. All contact and marked signs are the ones already derived there.
