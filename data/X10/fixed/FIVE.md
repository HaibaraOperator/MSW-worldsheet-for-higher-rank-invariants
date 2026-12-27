# Rank five at higher grades

[Neutral poles](higher_five_poles.csv) · [Shorter contributions](higher_five_terms.csv) · [Charged poles](higher_charge_poles.csv) · [Charged contributions](higher_charge_terms.csv) · [Degree 15](higher_15.csv) · [Degree 23](higher_23.csv)

All results are conditional. The first calculation uses geometric curve inputs and lower fixed worldsheet coefficients. The two tests at the end use period data. Neither test is used to fill the geometric tables. Their shared inputs and the availability of previous predictions limit their independence. The scripts are higher_sections.py, higher_branch.py and higher_checks.py in the calculation archive.

## Neutral sector

Write $Y_{h,R,e}$ for the rational terminal contribution at auxiliary rank $R$, width $h$, second character $-h/2$ and Euler characteristic $N=3h-e$. We use the [ordered section hypothesis](MIDDLE.md) and its conventions for finite points. In particular the virtual Grassmannian factor is assumed even when the actual number of sections exceeds $N$. This is the main open step.

Given the lower widths, let $C$ be the contribution of the lengths at least two to the ordered logarithm for this same filtered section problem. The bracket of $x=(h,R,e)$ and $x'=(k,S,f)$ uses the signed pairing $R(3k-f)-S(3h-e)$. One computation successively adjoins factors $B$ of increasing $R/h$, solving
$$
 \frac{dZ}{dt}=\frac{\operatorname{ad}Z}{1-\exp(-\operatorname{ad}Z)}B,\qquad Z(0)=A .
$$
The width cut makes this finite. An independent expansion cuts words into monotone subwords with equal-run factorials. The two results agree exactly through width five and deficit five. These are formal identities in one flag model. There is no input spectrum from a second chamber.

### Support and interpolation

For width five the bounds are $-5\le R\le11$. A terminal negative extreme at $R=-5$ can only have deficit zero. The coupled equations for each deficit are
$$
 Y_{5,R,e}+C_{5,R,e}
 =\sum_{n=11-\max(1,e)}^{11} b_{n,e}\binom{15-e}{n-R}.
$$
The extreme is included at $e=0$ and excluded thereafter. Binomials outside their range vanish. Every input matrix has full column rank, all redundant rows agree, and the resulting Laurent polynomial has the prescribed multiplicity at $-1$. See the [actual input rows](higher_five_input.csv), [multipliers](higher_five_basis.csv) and [all ranks](higher_five_ranks.csv).

* At $R=-k$ with $1\le k\le4$, twist and remove free points. The inputs are $[x^e]p^{-k}\sum_iY_{5-k,k,i}x^i$ for $p$ the point series. These determine the unknowns through $e=3$.
* At $R=11$ the last ordinary quotient test, including strictness for rank nine and degree four, forces slope $5/11$. The integral bound prevents a curve defect. The twisted dual has triple $(11,6,-4)$ with Euler ceiling 16, while $\chi(B)-\chi(B(-1))=28$. Thus the stripped range ends at $e=3$. All four earlier values of $Y_{5,11,e}$ already vanish in the solution, so $Y_{5,11,4}=Y_{5,11,5}=0$.
* At $R=10$ the same last quotient test gives slope $1/2$. Proper positive widths below five have quotient rank at most twice their width. Nonzero negative cohomology would consume positive width, leaving a last quotient with too large a rank-to-width ratio. The integral bound again rules out a curve defect. The twist and dual give reflection across degree five in the stripped series $p^{-10}Y_{5,10}$. Check equality of the coefficients at deficits 1 and 4 and at 2 and 3 before using equality at 0 and 5. This supplies the last input at $e=5$.

For the neutral MSW component $j=5+e$, add the five shorter rank-one terms to $Y_{5,0,e}$ and remove proper covers from the rational coefficient. The first row reproduces an inherited value. The last five rows are new determinations in the model.

| $j$ | Terminal | Proper cover | Primitive index |
|---:|---:|---:|---:|
| 5 | $11628/25$ | $3/25$ | −412685722065 |
| 6 | −269787 | 0 | 17396396077140 |
| 7 | 276800563 | 0 | −611724876719626 |
| 8 | −122437875414 | 0 | 17991697902997675 |
| 9 | 46512745109875 | 0 | −427139314360213933 |
| 10 | −33606183837096994 | $-575/25$ | 1928604966179746654 |

## Charged sectors

At grade six translate by two. The two cases give $(h,z,N)=(5,-3/2,13)$ and $(5,-1/2,13)$. In each case the two rank bounds sum to 13, so a terminal term requires both extremes. For the first case the negative extreme has rank $-5$. The opposite ordinary sheaf twisted by one has trivial determinant, second Chern number one and Euler characteristic at least one. As in the degree-one exclusion, the pure quotient of the trivial hull could not receive five independent sections. For the second case the negative extreme forces an ordinary rank-six sheaf with triple $(6,1,-3)$ and Euler characteristic at least three. The rank-four auxiliary test extends through rank six. For each rank from two to six the characteristic bound is below three at the endpoint, and the only feasible equality has units opposite $(k-i,1,-3)$ at parameter two. Successive sections require five independent extensions of the final degree-two ideal, whose extension space has dimension three. Thus these terminal rows vanish under the same depth and saturation hypotheses.

For $d=1$ the shorter rank-one terms give $-25239546992076$. At squared radius $69/100$ the two auxiliary ranks $2,-2$ have translated characters $(2,2,0)$ and $(-2,3,-3)$ with Euler characteristics 4 and 9. Their contributions are 3 from the canonical pencil kernel and 1 from the negative width-three extreme. The Euler pairing is 29. This adds 87, giving **$-25239546991989$**.

For $d=2$ put $i=j-4$. The extra repeated line has squared radius $121/100$. In the finite-restriction model its weight is
$$
 -\binom{19-i}{2}[x^i]p^2(1+x).
$$
The last rank-one term uses the open degree-seven series at width $39/10$ with its free points stripped. There is no proper cover. The grade-four control agrees with the original $39624125$. The next two values are **$-1543373446$** and **$-988220708090$**. At grade five the older determinant gave $-1543373440$. Its lift of size six is a possible source of the discrepancy. The calculation here does not isolate a particular erroneous stratum.

## Degree-15 test

Use the ordinary rank-one series at width $581/100$, losses $65+e$. The translated triple is $(1,4,-14)$ with characteristic $17-e$. The unit and double-unit part is
$$
 B_n=\sum_{i=0}^{n} p_{n-i}\left((19-i)\rho_{4,1}(i)-\binom{20-i}{2}C_1(i)\right),\quad n=e+2.
$$
Here $\rho$ includes the sign, $C_D$ is the ordinary large-width degree-$D$ series and $p_i$ denotes the point coefficient. At the other two equalities use $j=e-1$. If $K$ denotes the two-generator kernel and $a$ is the point-stripped open degree-two series at width $19/8$, set
$$
 U_j=\sum_{i=0}^j(7-2i)K_{1+j-i}\rho_{1,0}(i)+[x^j]p^2Y_{3,-2}^{(+)}(x).
$$
The superscript denotes second character $+1/2$ here, starting at characteristic seven. Its coefficients are obtained from the earlier unequal-ratio section moments. Then
$$
 W=B_{e+2}+(26-j)U_j+
 \sum_{i=0}^{j}(29-j-i)K_{1+j-i}a_i+Y_{5,1,e}.
$$
Negative subscripts contribute zero. The [six residuals](higher_15.csv) vanish. This probes the **rank-one presentation** of the same terminal family. It does not independently extract the neutral rank-zero row.

## Degree-23 test

At width $36/5$ the ordinary computation uses the period curve coefficients and signed MSW terms of ranks at most four. The [support enumeration](higher_23_support.csv) uses the integral centre $-2$. At losses $168+j$ the top unit contribution has the same form as $B_j$ with 19 replaced by 28 and $(4,1)$ by $(5,2)$. In the double-unit term use 29 and degree two. For the other leading term pair the closed degree-six counts at width $25/6$ with $\rho_{3,1}(i)$, weighted by $17-i$.

The next five parameters $x$ are the squared radius minus the squared displacement from $-2$. The following are the contributions after those two leading groups.

| $x$ | Loss 171 | Loss 172 | Source |
|---:|---:|---:|---|
| $34/9$ | 2835 | 211654608 | $45U_0,44U_1$ from the degree-15 calculation |
| $3$ | 130149 | −118689786 | Degree-two and degree-four surfaces with one- and two-step flags |
| $3$ | 0 | 1716 | Two-generator kernel with the degree-three opposite term |
| $20/9$ | 7548 | −6492700 | Width-three presentation of rank two |
| $8/5$ | 8721 | −7565850 | One pencil and the shorter charge-five residual |
| $8/5$ | 38304 | −34598160 | Two pencils and degree four |
| $5/4$ | 1218 | −975240 | Width-two presentation of rank three and two shifted lines |
| Total | 188775 | 43334588 | |

For $x=3$ write $L=(660,-453360)$, $T=(13,-6310)$ for the two closed series, $a=(7,-1728)$ and $c=(1073/4,-120780)$ for the surface residuals. Set $P_i=(9-i)a_i$, $A_i=(18-i)c_i+[x^i]P(x)^2/2$. The mixed term is the coefficient of $PL+AT$. The second term on that row of the support list is $44\cdot3\cdot13$ at loss 172.

At $x=8/5$ remove the current pencil equality from the surface. Its remaining values are $153,-78200$ from the last rank-one and repeated-line terms alone. The two-pencil multiplicity for unmarked pencils is $(3m)^2/2+2m\cdot21/4$. In the mixed marked case average the two orders in the fixed flag integral. The multiplier of $3\cdot(-1150)$ is $(18(19-1)+19(18+1))/2$. The rational rank-two term adds $37(-3435)$. Together with the open degree-four series $21,-4320$ this gives the entry above.

All [five ordinary counts](higher_23.csv) agree. The coefficient of the sought rank-five index is $28-j$, so reverting the grade-five correction would spoil the comparison by 150. The agreement tests the aggregate incidence model. The rank-four input at grade six used in this comparison can itself be obtained by fixed geometry. The period data and the assumed flag weights still prevent these tests from establishing an unconditional identification with MSW invariants.
