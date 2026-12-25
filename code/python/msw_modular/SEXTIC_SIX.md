# A degree-six calculation on X6 and a rank-three pencil

[Program](sextic_six.py) · [Six candidates](../../../data/X6/modular/sextic_six.csv) · [Summands](../../../data/X6/modular/sextic_six_pieces.csv) · [Rank-three formula](../../../data/X6/modular/modular_form_r3_sextic_six.csv) · [Grades 0–200](../../../data/X6/modular/X6_r3_sextic_six.csv) · [Lifted sections](LIFT.md)

These are **optional predictions**. The degree-six calculation gives one more curve coordinate. An additional hypothesis on the two orientations gives a rank-three input. Neither is used in the main polar tables. No GV/PT spectrum or change of stability condition is used.

| Rank | Degree | Grade | Power | Candidate index | Remaining at that rank |
|---:|---:|---:|---:|---:|---:|
| 3 | 3 | 6 | $-21/8$ | −608,219,820,504 | 13 |
| 6 | 6 | 14 | $-47/2$ | −6,865,881,582,504 | 233 |
| 7 | 6 | 16 | $-2143/56$ | 11,139,542,567,532 | 398 |
| 8 | 6 | 19 | $-233/4$ | 16,884,463,891,668 | 696 |
| 9 | 6 | 22 | $-2021/24$ | 24,310,825,603,356 | 1,065 |
| 10 | 6 | 25 | $-1169/10$ | −33,628,807,751,040 | 1,674 |

The indices are integral, with zero cover. The counts include the [combined conditions](RESTRICTED.md) and [lift tests](LIFT.md), holding lower ranks fixed. Together these extra assumptions leave 4,246 coordinates through rank ten. The second through sixth numerical rows reuse the same factor. In particular five numbers remove only one independent input.

## Geometric hypotheses

Use the generic triple cover $X\to\mathbb P^3$ with sheet variable $z$ of weight two, and the conventions in [the direct calculation](../fixed_msw/CALCULATION.md). We impose the following extensions of that calculation.

1. For a hyperplane incidence assume that the local signed index of each defective evaluation is the extra fibre Euler number with the primitive unit sign. Use the [marked incidence conventions](SHARED.md#hypothesis-and-scope) on singular surfaces and at embedded points as well.
2. Assume the spanning degree-six support calculation below is exhaustive **for the signed integral**. In particular the marked skew locus has the stated weight, the split line chart includes the equal-line stratum with the same sign, and any remaining repeated-pencil families have vanishing weighted Euler number. The last requirement needs a local analysis. An ordinary Euler number of zero on a family of generating pairs would not by itself prove this.
3. For rank three only, extend the [two-orientation calculation](LOW_PENCILS.md) as specified below. In particular the proper, coincident and zero-determinant charts must restore exactly the missing axes with the indicated weights. This is a separate assumption. The numerical projection test does not decide the intrinsic weight.

The arguments explain the choice of these hypotheses. The code certifies the finite inequalities and the resulting arithmetic. It does not establish a classification of the analytic germs.

## Degree-six support

Put $N=7884$ from the Grassmannian count of graph lines, $e=-204$ and $p_j=e(\operatorname{Hilb}^j X)$, so $p_2=20298$. For degree six the genus ceiling is $P_6=9$. Use the filtration by $1,z,z^2$ in [the sextic argument](../fixed_msw/CALCULATION.md#sextic-degrees-six-and-nine-flag-j). At loss four a new CM curve needs $p_a-1=5$. For layer degrees $p\ge q\ge h$ with sum six, the ordinary plane estimate $P_0(t)=t(t-3)/2$ gives
$$
 P_0(p)+P_0(q)+P_0(h)+2q+4h.
$$
When $p\ge3$ subtract $p-2$ for a spanning image, and again for the second layer if $p=q$. Indeed the second is a quotient of the first after twist and has the same pure curve in that case. The only surviving triples are $(2,2,2),(3,2,1),(6,0,0)$.

The first triple gives the skew or doubled pullback at loss three with one mark. In the other cases the bound must be attained. At $(6,0,0)$ a spanning image with constant functions has two independent quadrics by equality in the slice estimate. They have a common linear factor since the image has degree six. The residual in the two remaining linear forms is a line. At $(3,2,1)$ the first layer has genus zero, the second is a plane conic and the third a line. When the components are distinct the plane of the conic leaves a single residual line. The corresponding degree-five part on the plane is maximal. This motivates the split chart. Repeated components are covered by hypothesis 2, including the possibility of extra ribbons over the pencil. Omitting that hypothesis leaves an undetermined signed term.

## Hyperplane terms

The regular answer is $(7-i)h_{1,0}[i]$ at loss $i$. A non-unit primitive at cost three has the [elliptic ideal](../fixed_msw/CALCULATION.md#sextic-degrees-six-and-nine-flag-j) in twist three. Its ordinary cubic and its sheet equation generate after twisting, including for one extra point.

Here is a check on possible non-unit CM terms at cost four. For a neutral CM sheaf $K$ on the hyperplane $S$ with $\chi(K)=0$, assume the primitive dual and restriction description of the fixed calculation. A section of $K(1)$ gives a curve $C$ of degree three and characteristic one by dualizing. It has constant functions. A nonconstant function would force the maximal degree-one graph and an elliptic double cover, with no finite discrepancy. Distinct graph projections are skew. On the same projected line the two complementary curves form the full pencil with characteristic $-3$. Thus the sequence from $\mathcal O_S(1)$ through $K(2)$ to $\omega_C$ gives $H^1(K(2))=0$ by duality of the constants. If $K(1)$ has no section it is acyclic, by its characteristic and duality. A missed value in twist two would force $K$ to restrict trivially on a general smooth pencil, by duality there. The dual has the same restriction. Since $H^1(K^\vee)=0$, the linear sections on the pencil lift to $K^\vee(1)$. Apply the previous section argument to $K^\vee$. This contradicts the surjection of $H^1(K^\vee(2))$ onto $H^1(\omega_{\rm pencil})$.

For the unit, a missed quadratic evaluation on a length-four scheme determines a unique projected line. If the projection has length four, it must be collinear and $z$ must already be quadratic on it. At projected length three the sheet generator supplies the last value. At length two the image together with $z$ has dimension three. A fibre has length only three. In both missed cases the scheme lies in a unique canonical section of the pencil $Y$ over that line. The sections of $\omega_Y=\mathcal O_Y(2)$ are three binary quadratics and $z$.

A length-two residual is separated by these sections. Its pencil line is unique except when the pair is on one triple fibre. Those vertical pairs are parameterized by the residual point of the fibre and have three choices of line in Euler number. Thus the integral of the length-two schemes with line is $p_2+2e$. Each leaves two canonical choices. A section containing a component is a graph section on one of the $N$ exceptional pencils. There the zero scheme is the graph itself. Replace its length-two divisors by length-four divisors, a change of $5-3$. Each pencil allows two hyperplanes. With the unit sign the result is
$$
 -2\{2(p_2+2e)+2N\}.
$$
At length three the full fibre gives $-12$. In length four the subset containing that fibre has integral $4e+2e$ before choosing the hyperplane. Indeed a one-point extension on the fibre has three directions from its three base generators, compared with one away from the fibre. This separates the new perfect functionals, whose unweighted integral before the hyperplane choice is $2(p_2-e+N)$.

## Spanning terms

An unmarked skew pair of lines in the base has Euler number three. A single mark selects a pencil, with an affine choice of disjoint line. The marked integral is therefore $3e$, using the three lines in Euler number through the image of a point. This gives the normalized contributions $-3,-3e$ under hypothesis 2, with the same repeated-line qualification as in [the octic comparison](OCTIC_FOUR.md).

For the split family write $S$ for a hyperplane through a graph $R'$, $D_{R'}=I_{R'/S}^\vee$, and use the extension
$$
 0\longrightarrow I_R\longrightarrow I_C(1)\longrightarrow T=D_{R'}(-1)\longrightarrow0.
$$
The degree-five part on $S$ is residual to $R'$ in a quadratic section. Its plane is unique since two such parts of $C$ would have intersection of degree at least four inside a pencil of degree three. There are two planes through $R'$ in Euler number. As in [the split quintic calculation](QUINTIC_TEN.md#the-split-lines), $T$ has quotient $\mathcal O_{R'}(-4)$ over the twisted unit. The width is $m_2-m_1-3-1=3$.

For distinct graph lines, the restriction of the four quadrics through $R'$ on $S$ has one value to satisfy at the intersection with $R$. This leaves three directions. On the same graph, in the restriction to its conormal the multiples of the remaining linear generator give two values and $z$ minus the graph equation gives a third. Only the square of the linear generator has zero restriction. Equivalently the new reverse space has dimension three and the deleted binary quartics have dimension five. The open projective Euler number is $3+3-5=1$. With the proposed local signs the two contributions are $-6N(N-1)$ and $-2N$.

Summing gives
$$
 B_6(4)=3h_{1,0}[4]-4p_2-11e-6N^2=200221756740 .
$$
The earlier difference from the primitive at loss three is $-15$. The program checks the first four factors against the seed table and the five higher-rank answers by independent substitution into the stored equations.

## Rank three

The projection at $(r,d,i)=(3,3,4)$ has two profiles. Both force a section in at least one orientation. In the ordinary orientation the signed incidence width is $-14$, with the [degree-three factors](FACTORS.md) through loss four. In the complementary orientation the width is $11$. The only positive saturation gain allowed for a proper section is one, at equality in the characteristic estimate. For a split presentation the reducible determinants with column in $I_R(2)$ have a degree-two subsheaf with characteristic $10>2\cdot14/3$. The opposite proper presentation starts with $T$ of characteristic $4<14/3$. The two factors have identical slope, so the Euler pairing vanishes. We assume that the two projective extension calculations at this fixed polynomial match with their intrinsic signs, including where their dimensions jump. This equality of signed integrals is stronger than the vanishing pairing.

Concretely, under hypothesis 3 the net additional term is $11$ times the complementary difference after marking by the free points. Its value before the width can be calculated by two groupings,
$$
 (B_6(4)-3h_{1,0}[4])-15e
 =-30e-4(p_2-e+N)-6N(N-1)-2N
 =-373020624 .
$$
The first summand in the middle expression uses the marked pencil integral $3\binom52 e$ with negative normalized sign. The second counts perfect defects. The last two are the split charts. This decomposition reproduces the earlier loss-three correction on dropping the mark and the new charts. It gives $-604116593640-4103226864=-608219820504$. Neither this regrouping nor the agreement of the modular expansions proves the new hypothesis.

## Reproduction

Run `python sextic_six.py --dest rebuilt/X6`. The specialized rank-three formula includes the [two-mark neutral candidate](CUBIC_TWO.md) as well. Use its $A_3$ term, the usual rank-two vector and the [low-rank convention](low/README.md). Run `python low/check_sextic_six.py` to rebuild all 1,005 affine rows from the prescribed rank-three polar entries and compare the modular formula. To apply both new coordinates to the full system use `sextic_six.inputs(src,r)` and `sextic_six.apply(src,values,r)` with `src=folder("X6")` as in [the lifted-section reader](LIFT.md).
