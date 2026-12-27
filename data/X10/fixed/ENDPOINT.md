# The geometric calculation at the terminal point

[Results](RESULTS.md) · [Geometric pole table](endpoint_poles.csv) · [Changes](endpoint_shifts.csv) · [Inputs read](geometry_inputs_used.csv) · [Source and proofs](../../../code/python/x10_fixed/calculation.zip)

The new calculation has two main effects. The rank-four charged coefficient at grade five now agrees with the two period evaluations. The [fixed section calculation](SECTIONS.md) now accounts for the cubic input at loss six. The remaining differences on the common domain are reproduced by varying the cubic tail. The geometric run uses the earlier 299 polar entries, geometric low-rank expansions, incidence profiles and the modular basis. Its input file list is recorded separately. No GV table, PT table or wall-crossing formula enters this run. The model still requires the support and incidence hypotheses in [the method note](METHOD.md).

## A fixed count relating different ranks

Translate the integral centre to zero. Let $R$ be the rank in this presentation, $h$ the first degree, $z$ the second character and $N$ the Euler characteristic. At $(h,z)=(3,1/2)$ no smaller positive width has the same ratio. Taking the kernel of the maximal quotient by shifted units leaves a kernel of rank $n$ with $H$ sections. Conversely a subspace of dimension $n-R$ reconstructs the object. Under the simple-factor and compactification assumptions the ordinary Euler integral is
$$Y_R(N)=\sum_{n,H}\binom{H}{n-R}G_{n,H}.$$
The Euler characteristic of a Grassmannian supplies the multiplicity. This gives a way to use a known nonpolar surface coefficient in one presentation to obtain a needed curve count in another.

At $N=5$ the allowed pairs are $(3,5),(3,6),(2,5)$. The first two families together count $P=231200$ by the degree-one Picard calculation. The [rank-three decomposition](terminal_cubic.csv) gives $Y_0=9230900$. The [section equations](terminal_relation.csv) give
$$Y_1=Y_0/2+5P=5771450,\quad Y_{-1}=Y_0-5P=8074900,\quad Y_2=Y_0/10+4P=1847890.$$
Only two linear combinations of three families are needed. At $N=6$ the corresponding count $Y_1=18$ occurs in the [quartic ordinary integral](quartic_endpoint.csv). Solving the rank-one equation gives $P^+_{4,5}=4219359612604$, a [change of 692880](quartic_seed.csv). See the [other ordinary counts](terminal_curves.csv) and [their point corrections](terminal_kernel.csv).

## The grade-five coefficient

The auxiliary [support test](terminal_four_support.csv) rules out a terminal term of width four, second character one and Euler characteristic nine under the depth and extremal-sheaf assumptions. At rank four, charge representative one and grade five, the [four ordinary contributions](terminal_four_terms.csv) and the repeated line give
$$
\begin{aligned}
 \Omega_{4,1}[5]&=167116773960-12755841288+30309576\\
 &\quad +22947800-55\cdot229472\\
 &=154401569088 .
\end{aligned}
$$
This is the coefficient of $q^{-77/24}$ with no proper cover. The [sum](terminal_four_charge.csv) is $523474$ above the earlier prediction. It matches the [degree-23 and degree-25 results](pencil_23_25.csv) without using those results as inputs. See the [small-width counts](small_width_counts.csv) and [next curve orders](terminal_four_curves.csv). The source notes small-width.md, quartic-boundary.md, terminal-three.md and terminal-four.md give assumptions and derivations.

## What the comparison shows

The [geometric recursion](endpoint_curves.csv) and period calculation can be [compared on overlapping curve terms](endpoint_curve_check.csv). All [tested ordinary integrals](endpoint_tests.csv) agree. At degree three the [new loss-six result](cubic_six_totals.csv) accounts for the difference of $1017264840$ relative to the preceding geometry. The period series exceeds the retained cubic inputs by $1440(i-6)$ at losses $7\le i\le50$.

In a separate run, change only these later cubic inputs, then recompute all dependent curves and all evaluable poles. The last column in [the curve comparison](endpoint_curve_check.csv) and in [the pole comparison](endpoint_comparison.csv) vanishes throughout. The earlier 299 entries coincide by construction. A blank earlier value marks an additional position. The cubic substitution is diagnostic and is excluded from the endpoint files. This identifies the dependence of the differences. It gives no independent reason to choose a cubic input. The geometry was developed with access to prior comparisons. Agreement alone cannot establish the critical weights.

The [missing-input table](endpoint_missing.csv) gives the first unavailable input encountered by each attempted formula. Other requirements may appear as each gap is filled. [Rank four](BOUNDARY.md) is still the first unresolved rank.
