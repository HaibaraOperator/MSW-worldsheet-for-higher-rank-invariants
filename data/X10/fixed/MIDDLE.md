# Rank four from the middle charge

[Six middle-sector rows](equal_next_middle.csv) · [Inputs](equal_next_input.csv) · [Section multipliers](equal_next_basis.csv) · [All presentation ranks](equal_next_ranks.csv) · [Ordinary counts](equal_next_curves.csv)

The fixed calculation gives $\Omega_{4,2}[5]=700200232306$. The earlier determinant gave $700207172341$. That discrepancy of 6,940,035 matters because it changes a boundary condition in degree 26. This note gives the alternative calculation. The fixed-section and point-removal hypotheses below are essential. The exact source of the earlier determinant error remains unresolved.

## One filtered section space

Let $h$ be the translated degree, with second character $-h/2$. Write $N=3h-e$ for the Euler characteristic. The auxiliary rank $R$ indexes presentations and $Y_{h,R,e}$ denotes their terminal rational Euler contribution. This calculation uses the same fixed limiting centre for all choices. It has no input spectrum from a second stability condition.

For equal ratios, take the formal logarithm of the ordered filtration by $R/h$. Combine identical slopes before ordering. Assume the signed weight for a flag with successive characters $x=(h,R,e)$ and $x'=(k,S,f)$ uses the Euler pairing
$$
 p(x,x')=R(3k-f)-S(3h-e).
$$
Thus multiplying the two generators contributes $Q^{p/2}$. The coefficient of $(\log Q)^{-1}$ in the logarithm is $L_{h,R,e}=Y_{h,R,e}+C_{h,R,e}$. The correction $C$ only uses shorter widths. The implementation computes it both by nested commutators and by cutting ordered words into monotone subwords. In the latter computation a cut into $s$ blocks contributes $(-1)^{s-1}/s$ times the inverse factorials of equal runs in each block. For a word of length $k$, the remaining factor is $(\sum_{i<j}p_{ij}/2)^{k-1}/(k-1)!$. Both expansions agree exactly through width four and deficit five. This is an assumption about integrating flags in one space. The use of Euler brackets is shared with Hall-algebra wall crossing. No theorem transporting indices between chambers is used here.

Assume in addition that unrestricted section choices carry a virtual subspace factor
$$
 D_N(y)=\prod_{i=0}^{N-1}(1+Q^{i-(N-1)/2}y^{-1}).
$$
For two factors of dimensions $N,M$, multiplication shifts their rank variables by $Q^{M/2}$ and $Q^{-N/2}$, respectively. The shifted factors multiply to $D_{N+M}$. This proves divisibility for the formal logarithm **given the virtual factor**. A space with exactly $N$ sections has the required Grassmannian factor. With $H>N$ honest sections, ordinary Euler divisibility at $Q=1$ is insufficient to justify the prescription before taking a residue. This extension is an open geometric issue.

## A finite linear system

The support tests bound $-h\le R\le 2h$ for $h=3,4$. The negative extreme can occur only for $e=0$. At $Q=1$ solve
$$
 Y_{h,R,e}+C_{h,R,e}=\sum_{n=2h-\max(1,e)+1}^{2h} b_n \binom{3h-e}{n-R}.
$$
Each binomial vanishes outside its usual range. The input matrices have full column rank, and extra input rows are tested for consistency. All calculations use rational numbers. The table of inputs lists the rows actually used at each deficit.

* Start with widths one and two from the section calculation at cubic loss six. Write $p$ for the free point series. One twist changes the negative presentation $-k$ to width $h-k$ with Euler characteristic $N-3k$. Assuming duality after removing free points gives $Y_{h,-k}=[p^{-k}Y_{h-k,k}]$ coefficientwise in the deficit, for $1\le k<h$. In particular $Y_{4,-3}=0$ since width one has no rank-three row.
* At width three, use the known rank-three neutral surface row with the shorter presentation removed. **No rank-four index is used to determine the width-four terminal row.** For $e\le2$ the negative rows suffice there.
* At $R=2h$ the integral discriminant test excludes a curve defect of the hull. Use the ordinary slope-$1/2$ count and remove $p^{2h}$. Under the finite-point duality assumption the remaining coefficients reverse under $B\mapsto B^\vee(1)$ across degree $h$. Complete the resulting polynomial from deficits zero through two. For width three the coefficients at deficits one and two are equal.
* At $R=2h-1$ the slope is coprime. The same test excludes curve defects. The dual twisted characters $(5,2,-4)$ and $(7,3,-5)$, written with twice the second character, have upper Euler bounds 7 and 9. The shift $\chi(B(-1))-\chi(B)=-3R+h$ then ends the stripped series at deficit four. At deficit five restore the free points with zero new stripped term.

For $R=0$ the two shorter presentations at $h=4$ are calculated directly from rank-one data. Adding them to the terminal value and applying the degree-two sign gives the rational index at $j=e+2$. The primitive index subtracts all proper covers. The first two polar positions are the inherited gap and leading coefficient, $0,-204$.

| Grade | Rational index | Proper cover | Primitive index |
|---:|---:|---:|---:|
| 2 | 1324971/16 | −21/16 | 82812 |
| 3 | −22905758 | 0 | −22905758 |
| 4 | 1714226611/2 | 715/2 | 857112948 |
| 5 | 700200232306 | 0 | 700200232306 |
| 6 | −2747167739463663/16 | −4344943/16 | −171697983444920 |
| 7 | 24670784260661390 | 0 | 24670784260661390 |

## A second observable

At $R=1$, width three gives ordinary degree-six counts at losses 7 through 12. Width four gives degree-ten counts at losses 25 through 30. At width four the earlier kernel adds $(23-e)K_{e-1}$ for $e>0$. In particular $W_{10,28}=-105814602300$. The final two ordinary values $37308266700047$ and $-21616011978274720$ can be checked against period data even when the geometric curve recursion lacks the shorter degree-seven input needed to invert them. The supplied ordinary table labels the inverted positions explicitly.

This geometric recursion was developed with previous period comparisons available. Rebuilding with the data-read guard demonstrates separation of inputs. Independent geometric justification of the weighted section identity remains necessary.
