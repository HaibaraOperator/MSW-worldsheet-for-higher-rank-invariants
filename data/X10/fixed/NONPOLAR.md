# Which nonpolar data determine the remaining poles?

[Coverage](RESULTS.md) · [Tests](nonpolar_tests.csv) · [Matrices, compressed JSON Lines](nonpolar_matrix.jsonl.gz) · [Rank-five equations](nonpolar_front5.csv) · [Rank-five predictions](nonpolar_predictions5.csv) · [Rank-nine null vector](nonpolar_null9.csv) · [Reader](../../../code/python/x10_fixed/nonpolar.py)

Fix the lower-rank spectra, the stated completion and the known polar entries at rank $r$. The remaining freedom is a weakly holomorphic modular vector. Its dimension is the number $n$ of independent unknown poles after the period relation. A nonpolar coefficient is an affine linear function of these $n$ variables, even when its full expression is nonlinear in lower ranks. The following tests determine how many independent nonpolar counts could supply the missing information. They also give constraints on any future calculation of those counts.

Sort the charge-conjugation representatives with nonnegative exponent by increasing exponent of $q$ and then by increasing representative $d$. The [tests](nonpolar_tests.csv) give the ordinal of the last observation needed in this order. Each column pair below gives the number of inputs and the last required grade. A zero in the final columns means that all free inputs at this rank would be determined **if** those nonpolar observations and the lower ranks were available.

| Rank | Geometry $n$ | Last grade | With GV $n$ | Last grade | Nonpolar positions through 64 | Unresolved after those positions, geometry | Unresolved after those positions, GV |
|---|---:|---:|---:|---:|---:|---:|---:|
| 5 | 6 | 14 | 4 | 13 | 158 | 0 | 0 |
| 6 | 31 | 25 | 29 | 24 | 189 | 0 | 0 |
| 7 | 48 | 36 | 46 | 35 | 162 | 0 | 0 |
| 8 | 81 | 49 | 68 | 46 | 160 | 0 | 0 |
| 9 | 107 | 64 | 83 | 60 | 108 | 0 | 0 |
| 10 | 184 | 86 | 119 | 75 | 54 | 130 | 65 |

## Rank five gives a finite test using only early descendants

Write $\Omega_d[j]=\Omega_{5,d}[j]$ in the representative convention. Take the [GV-assisted branch](fixedgv_poles.csv). Its four unknowns are
$$
 x=(\Omega_1[10],\Omega_1[11],\Omega_2[10],\Omega_2[11])^{\mathsf T}.
$$
The first four **primitive** nonpolar coefficients are $T=(\Omega_2[12],\Omega_1[12],\Omega_0[13],\Omega_2[13])^{\mathsf T}$. With $c$ the four constants in the fixedgv rows of [the affine table](nonpolar_front5.csv), one has
$$
 T-c=A x,\qquad
 A=\begin{pmatrix}
 -2839&-119&1844&95\\
 12094&139&-59800&-1196\\
 1348100&3400&3368350&14950\\
 -18419041&-13685&21354249&31059
 \end{pmatrix}.
$$
The determinant is $-D$ with $D=9401347683257836950$. The row
$$
 u=(294639784483636700,\ 101531165741708550,\ 1019193768134153,\ 96357461652650)
$$
satisfies $uA=-D(1,2,4,8)$ and $\gcd(D,u_1,\ldots,u_4)=1$. It follows that
$$
 \boxed{u(T-c)\equiv0\pmod D}
$$
is necessary and sufficient for integral $x$ in this system. Indeed the kernel of this congruence has index $D$ and contains the image of $A$, whose index is also $D$. Passing this test does not justify the geometric assumptions or fix $T$.

The [prediction file](nonpolar_predictions5.csv) eliminates $x$. Every row means
$$
 \mathrm{divisor}\cdot\Omega_d[j]=\mathrm{constant}+\sum_{i=1}^n t_i T_i .
$$
The 154 fixedgv rows are independent identities because each has a distinct left-hand side outside the first four positions. With geometry alone, prepend the unknowns $\Omega_0[11],\Omega_0[12]$ to $x$ and append the observations $\Omega_1[13],\Omega_0[14]$ to $T$. The first six fixedgeo rows have determinant $25896014296419117972496271865155$ and give 152 independent identities. These two sets describe different amounts of prior information. The [reader](../../../code/python/x10_fixed/REPRODUCE.md) converts actual observed integers to possible polar inputs with exact rational arithmetic.

## The exceptional prefix and the rank-ten limit

Only rank nine with GV needs more than the first $n$ positions. Its first 83 rows have rank 82. The [primitive integral null vector](nonpolar_null9.csv) changes 33 free entries while leaving all 83 observations unchanged. The dependent polar entry changes according to [the period relation](fixedgv_directions.csv). Discard row 83, $(4,59)$, and include row 84, $(0,60)$. The new square matrix has determinant $58316338$ modulo $1000000007$. This also proves independence of the first 82 rows.

At rank ten each of the six representatives has only nine nonpolar positions through grade 64. All 54 are independent. A further 65 measurements with GV, or 130 with geometry alone, would be needed for this method. The last selected positions are $(3,75)$ and $(5,86)$ respectively. For grades above 64 these are **responses to changes of polar data**, with the unknown absolute offset cancelled. No absolute high-grade values are inferred here.

## Verification

The program nonpolar_recovery.py in the [archive](../../../code/python/x10_fixed/calculation.zip) rebuilds the homogeneous basis from theta functions, their Serre derivatives, Eisenstein series and eta powers. It imposes zero variation at the forbidden powers and the known poles. A unit change of a free pole is accompanied by the required pivot response from [geometry](fixedgeo_directions.csv) or [the GV-assisted branch](fixedgv_directions.csv). The computed nonpolar responses agree with every corresponding coefficient of the published polynomials through grade 64. Rational and primitive changes are equal at fixed lower ranks because every proper cover has lower rank.

For each selected square matrix the published nonzero determinant modulo $1000000007$ proves full rational rank. All entries themselves are exact integers. The [independent checker](../../../code/python/x10_fixed/verify.py) reconstructs the ordering, checks the selected minors, verifies the exact rank-nine null vector and checks every rank-five affine identity against the coefficient files. It also tests integrality by changing one observation by a unit. The matrix weights are stored by variable name, with omitted entries zero. The field called use marks the selected independent rows. The smallest prefix here refers to the stated ordering and these two fixed data sets.
