# Neutral poles through the first ribbon on X8

[Data](../../../data/X8/X8.csv) · [Pencil calculation](MARKED_POLES.md) · [Generator](marked_poles.py) · [Checks](verify.py)

We extend the neutral series to grade 17 in rank nine and grade 21 in rank ten. The calculation uses the [local projective formula](PAIR_PROJECTION.md#local-weights-at-fixed-charge) at one surface polynomial. There is no variation of stability and no input of GV or PT numbers. The geometric and local weight arguments require independent review.

| Model | $r$ | $d$ | $j$ | Power of $q$ | $\Omega=\overline\Omega$ |
|---|---:|---:|---:|---:|---:|
| X8 | 9 | 0 | 17 | $-241/4$ | 36,530,635,049,305,668,717,335,624,696 |
| X8 | 10 | 0 | 19 | $-248/3$ | 4,591,687,021,502,347,851,167,459,443,168 |
| X8 | 10 | 0 | 20 | $-245/3$ | −36,539,889,887,426,299,670,913,598,285,680 |
| X8 | 10 | 0 | 21 | $-242/3$ | 249,438,091,806,591,758,039,307,548,554,016 |

Use $n=j$, $b=n-r-2$, $c=n-2r+4$ and $V=m_r$. These terms have $3\le c\le5$ and $b\le r-1$. As in [the two-mark calculation](MARKED_POLES.md#formula-and-range), the [map test](CALCULATION.md#fixed-charge-map-test) leaves only full untwisted signatures $(0,0),(1,1),(2,2)$. With $N=29504$, $p$ the point Euler series and $A_2=p*B_2$, the sum is
$$
\begin{aligned}
(-1)^{V-1}\overline\Omega_{r,0}[n]
   &= (V-n)p_n+(V-n-r)N^2\sum_{u=0}^b\binom{u+3}3p_{b-u}\\
   &\quad +(V-n-2r)\sum_{t=0}^c A_2(c-t) B_2(t).
\end{aligned}
$$

On the ideal side use [the incidence through loss five](CALCULATION.md#degree-two-on-x8-through-loss-five-flag-q). On the pole side the non-pencil contributions are the rigid graph conics with up to two points, two disjoint graphs with up to one point, and a minimal ribbon without marks. The graph divisors use smooth symmetric powers and the minimal ribbon uses the smooth projective line of unmarked ribbons per graph, as in [the conic and ribbon count](QUINTIC_PAIRS.md#combined-formula). Thus for $C$ the graph conic multiplicity, $D=\binom N2-N/2$ and $L_t$ the Euler number of the relative length-$t$ scheme on pencils,
$$
 B_2(t)=L_t-[t\ge3](t-2)C+[t\ge4]\binom{t-1}{3}D+[t=5]2N .
$$
Conjugate graph pairs are in the pencil term, hence the subtraction in $D$. We justify the pencil factor and the matching of the auxiliary objects below.

## The pencil germ at lengths three to five

Let $P$ be a pencil over a line $l\simeq\mathbb P^1$ in the projected three-space, with sheet equation $z^2=f_8|_l$. Let $F=\mathcal Hom_P(I_{D'/P},\mathcal O_P)$ for a mark $D'$ of length $t$. Recover the section and the deformed sheaf from the complex as in [the short pencil argument](MARKED_POLES.md#the-pencil-with-a-divisor). We must show that the deformed sheaf stays on a pencil. There can now be extra sections of $\mathcal End(F)(1)$, so the ambient hypersurface equation is essential.

The pushforward of $F$ to $l$ is locally free of rank two. Its endomorphism algebra **over the pencil**, pushed to $l$, contains $\mathcal O_P$ and injects by the unit into $F$. It is a commutative algebra since it is so generically and is torsion free over the base. It splits by the trace into the unit and a line bundle $\mathcal O_l(-4+a)$, with $0\le a\le t$. Indeed the trace on the unit is twice that unit, and the quotient of the trace-free summand by $\mathcal O_l(-4)$ has length $a$. Thus $z=G w$ with $G$ a degree-$a$ binary form and $w$ the new trace-free generator. Since $w^2$ is scalar, $G^2$ divides $f_8|_l$ and $a\le4$. The identically zero restriction is excluded by the nine independent equations on a four-dimensional line family.

Project to $l$ with two ordinary coordinates restricting to a basis on $l$. This is finite on the sheaf support and remains so over an Artin deformation. The pushforward remains locally free of rank two by flatness and the fibre criterion. Suppose the two transverse linear coordinates act by scalars modulo a small extension. Their trace-free parts over the extension have coefficients in its kernel, and are endomorphisms of the special fibre commuting with the sheet. They therefore have the form $b_1 w,b_2 w$, where $b_j$ are sections of $\mathcal O_l(a-3)$ with coefficients in that kernel. For $a<3$ both vanish.

Write $Z$ for the deformed sheet endomorphism. Its trace is zero modulo the kernel since $Z^2$ was scalar and the trace-free part of $Z$ is generically a nonzero matrix even on the special fibre. This follows from the two-by-two Cayley–Hamilton identity, tested on the dense open where an entry of the trace-free part is a unit. Now take the trace-free part of $Z^2=f_8$ over the extension. The left side is $(\operatorname{tr} Z)Gw$. On the right only the linear variation in the transverse trace-free directions survives. Cancelling the generically nonzero $w$ gives
$$
 b_1\,\partial_1 f_8|_l+b_2\,\partial_2 f_8|_l=0 \pmod G .
$$
The two derivatives here are in the normal directions.

For a fixed $l,G$ the condition of divisibility by $G^2$ imposes $2a$ independent linear conditions, with $4+a$ parameters for the line and divisor. The two normal derivatives are independent arbitrary binary septics after this restriction. For $a=3$ their values modulo $G$ must have rank two, since rank drop has codimension two and the remaining parameter dimension is one. For $a=4$ no parameter dimension remains. The four products of the derivatives with linear forms generically span the degree-four quotient by $G$. In an affine coordinate avoiding the support at infinity, the derivative values $1,u^2$ already give the basis $1,u,u^2,u^3$ with linear multipliers. This includes nonreduced divisors. Thus a generic octic has no exceptional normal direction in either case.

By induction the two coordinates act by scalars and determine the unique deformed projected line. Duality on the pencil now recovers its finite subscheme, including at non-Cartier ideals. The relative Hilbert scheme of length $t\le5$ on the pencils is smooth of dimension $4+t$. To see this, on the smooth surface given by the total space of $\mathcal O_l(4)$ take the length-$t$ Hilbert scheme and impose the equation of the double cover in its rank-$t$ tautological bundle. Varying $f_8$ provides the ordinary entries of the finite algebra. Translating $z$ by quartics provides the entries $2z$ times any quartic. These span the algebra together, since it is generated over ordinary coordinates by $1,z$ and the ordinary cyclic modules have length at most five. This proves transversality in the universal family. Generic smoothness gives the assertion on the generic octic. The pole integral is therefore $(-1)^t L_t$. The code computes $L_t$ by both the [pencil integral](pencil_marks.py) and the [branch stratification](branch_lines.py).

## Unit and degree-two presentations

For a missed evaluation on points use the [ordinary projection](MARKED_POLES.md#the-point-functionals). Here $n\le2r+1$, $r+2+2(r-3)>n$ and $\lfloor n/2\rfloor\le2(r-4)+1$. If the ordinary part is nonzero its perfect quotient lies on a line and the transverse radical vanishes. Otherwise the ordinary algebra has perfect pairing after multiplication by $z$ and is again collinear. Thus all misses are accounted for by the full pencil or one graph. The [full-image correspondence](MARKED_POLES.md#from-functionals-to-full-images) uses the entire intersection, with no choice of a smaller divisor.

In degree two at least one CM curve is a pencil since two non-pencil supports cost at least six. For the unmarked tensor present the pencil ideal by its Koszul sequence. On the other curve restrictions in twists $r-1,r-2$ are onto, including the ribbon by the conormal test in [the ordinary ideal calculation](CALCULATION.md#degree-two-on-x8-through-loss-five-flag-q). For two pencils the product multipliers in degree $r-2$ separate up to five values. With a conic or disjoint graphs the generators have degrees through four, with at most two marks and $r-5\ge4$. For a minimal ribbon there are no marks. This gives vanishing of higher cohomology. The usual proper-support, section and scalar recovery arguments apply. In the uniqueness test a minimal ribbon ideal is generated through degree eight by the graph square and the lift of the conormal kernel in twist seven. On rational curves, skew pairs and ribbons the competing restriction has zero first cohomology even at the lowest twist two. For a competing pencil present that pencil instead, using the vanishing just proved. The [finite quotient triangle](SEXTIC_RIBBON.md#three-presentations) matches the finite images without a smoothness assumption on a divisor.

## Two graph ideals

Let $R,U$ be the intersection graph and pole graph, respectively. Write $S=\bar R$ for the conjugate graph and $P_R=R\cup S$. For the marked ideal $A\subset I_R$ of colength $\ell$ set
$$
 0\to A'\to A\to T=\mathcal O_S(-4-v)\to0,
 \qquad A'=A\cap I_{P_R}.
$$
Here $v$ counts the surviving values on $I_R/I_{P_R}=\mathcal O_S(-4)$, and $A'$ has $\ell-v$ pencil marks. The pole divisor has $t=b-\ell$ values.

For $v\le r-4$, $I_R(r-1)$ evaluates on its finite quotient. The linear entries have multipliers of degree $r-2$ and the last quotient on $S$ has twist $r-5$. Apply [projection against the pencil of the pole](MARKED_POLES.md#partial-images-on-a-split-pencil), $P_U=U\cup\bar U$. Besides finite-image maps we must allow every map
$$
 A\longrightarrow M=\omega_{P_U}(-r)/Q_U
$$
nonzero generically on $\bar U$, where $Q_U$ is the modified graph pole. Its kernel is a finite modification of the ideal of a degree-two CM curve. If $R=U$ this is a pencil. If $R$ is disjoint from the pencil this is a skew pair. If $R=\bar U$ the map is from a conormal modification on $R$ and requires at least $r-1$ marks by positivity of the conormal. At equality the kernel has a doubled generic line and genus deficit at least five. The total loss forces an unmarked minimal ribbon. In every case take the inverse image of the map's image in $\omega_{P_U}(-r)$ for the pole of the positive presentation. The colengths and genus deficits sum to $c$ by additivity. Conversely a partial positive image from a pencil pole has kernel on the complementary component and reconstructs just this map. The same argument includes finite marks on the two ideals.

If $v\ge r-3$, the tensor against the unmarked graph pole for $A'$ has no higher cohomology. Indeed $\ell-v\le2$, so the products of a pencil and graph generator leave twist at least $r-5$ for at most two values. As in [the elliptic calculation](SEXTIC_RIBBON.md#when-the-intersection-is-elliptic),
$$
 \operatorname{Ext}^2(A,B_U)
  =\operatorname{Hom}(I_U,\mathcal O_S(2+v-r)).
$$
Distinct projected graph lines are skew on the general octic. This leaves three cases.

* For $U=R$ the graph ideal on $S$ has image $\mathcal O_S(-4)$. The displayed Hom is the space of maps $T\to\mathcal O_S(2-r)$, by the split pencil triangle. In detail the arrow from the pencil boundary corresponds to the quotient $I_R\to\mathcal O_S(-4)$ by dualizing that inclusion. It induces this isomorphism by multiplication. To include pole marks use $M$ as above. The map $\operatorname{Hom}(A,M)\to\operatorname{Ext}^2(A,B_{U,D})$ is an isomorphism. Its finite part is the kernel of projection to the unmarked space by the divisor triangle. A generic element of that unmarked space lifts on either side exactly when its connecting class in $\operatorname{Ext}^1(A,\omega_U(-r)/Q_U)$ vanishes. The two connecting maps agree by the quotient diagram $Q_U\subset\omega_U(-r)\subset\omega_{P_U}(-r)$. This recovers all partial images even when a pole mark lies at a contact.
* For $U$ disjoint from $S$ the Hom is zero for $v=r-3$, otherwise it gives maps $T\to\mathcal O_S(-r-2)$. The pole is now the disjoint union $U\sqcup S$ with at most one mark and the intersection is a marked pencil. This is exactly [the direct-sum triangle](SEXTIC_RIBBON.md#when-the-intersection-is-elliptic). A partial image in the opposite orientation with intersection on a skew pair was covered in the preceding $v\le r-4$ case. Indeed it uses at least $r-2$ values on $\bar U$, disjoint from $S$, leaving at most one on $S$.
* For $U=S$ the positive conormal forces $v=b=r-1$. The projective line of quotients of the conormal onto $\mathcal O_S(1)$ gives the unmarked minimal ribbon pole. Its inclusion in the graph ideal dualizes to the triangle with last term $T[-1]$. This has the same boundary and partial-image identification as [the repeated graph on X6](SEXTIC_RIBBON.md#when-the-intersection-is-elliptic). In the opposite orientation a marked ideal mapping to the repeated component already needs all its values on $R$. Its quotient is on $R$, so the part surviving on $S$ has length at most four by the contact divisor. This is less than $r-3$.

All other non-pencil poles through loss five are smooth conics, which share no component with a pencil. The composition triangles therefore match every auxiliary term with the same local weight. This gives the displayed sum.

## Checks and next grades

The [verifier](verify.py) recovers $A_2$ from the ordinary degree-two coefficients of the same rank. It checks the square with one point product removed and adds the independently computed unit and graph terms. All four new rows have zero multicover contribution. The next neutral grade at rank nine allows further support signatures. At rank ten a conic can occur on both sides and a marked ribbon can occur as a pole.
