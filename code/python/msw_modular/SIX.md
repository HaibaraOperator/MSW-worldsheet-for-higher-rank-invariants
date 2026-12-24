# The rank-six family

[Overview](README.md) · [Rank five](FIVE.md) · [Four-charge calculation](BLOCKS.md) · [Basis and periods](PERIODS.md)

Here every admissible negative power and four nonnegative powers per sector are provided as **polynomials in the unknown integer indices**. The modular expression below describes every order. The constants are conditional on the geometric inputs in the [guide](README.md), the MSW completion and the existence of an integer-index physical solution after multicover subtraction. The variation uses [the refined completion and its finite zero test](BLOCKS.md). These data use no GV or PT invariants or chamber-change formula.

| Model | Negative powers | Fixed under the assumptions | Dependent | Free at rank 6 | Free at ranks 3–6 | Series rows | Quadratic terms |
|---|---:|---:|---:|---:|---:|---:|---:|
| X5 | 923 | 340 | 4 | 579 | 1,009 | 987 | 47,803 |
| X6 | 378 | 128 | 3 | 247 | 432 | 418 | 5,158 |
| X8 | 203 | 70 | 0 | 133 | 248 | 231 | 1,848 |

The total of 1,636 series rows includes 132 nonnegative powers. No absolute value is inferred from a free coordinate being zero at the chosen origin.

## Reading and evaluating

Use the model's `data/X*/modular/` directory. The series key is `r,d,j`. The actual exponent is `q_power`. For the integer index:

1. Start with `Omega_constant` from `X*_r6_first4.csv` and add the dot product of the columns beginning with `u_` and your assignment. `u_d_j` means rank three. For higher ranks use `u_r_d_j`.
2. Add the rows for that key in `r6_products.csv`. For `product` multiply the two named inputs. For `binomial2` use $z(z-1)/2$ on the indicated input. Multiply by `coefficient` in both cases.
3. To obtain the rational index, add `multicover_constant` and the dot product from `r6_covers.csv`. The latter is necessary because charge division now reaches rank three. The constant of the final result is already shown as `bar_Omega_constant`.

The standard-library [reader](read_six.py) implements these steps. For example, from this directory the following evaluates one test assignment and marks every row that depends on an input. Unspecified coordinates are set to zero in this example.

```sh
python read_six.py X5 --set u_6_0_25=1 --output example.csv
```

The rank-six series is quadratic for a specific reason. Two rank-three changes can occur at once. No three factors of changing rank can yet fit. The independent rank-six inputs are integer indices, so their rational versions also vary with the covers. [third_response.py](third_response.py) first computes the ordinary linear, square and mixed coefficients. In the identity
$$
 a z + b z^2=(a+b)z+2b\binom z2
$$
both $a+b$ and $2b$ are integers for every output here. This includes cases on X5 where $a$ and $b$ separately are half-integers. The mixed coefficients and all the other free linear coefficients are integral. Thus, if there is an integer physical assignment, the value of the integer index at the coordinate origin must also be integral. This gives a discrete target for the period calculation without assuming that the origin has geometric meaning.

## All orders

Write $h_r$ for rational-index vectors and use $A=A_6$, $M=M_6$, $N=N_6$ from [the four-charge calculation](BLOCKS.md#changing-a-pole-three-ranks-below), with auxiliary choice (5.18b) of [Alexandrov and Bendriss](https://arxiv.org/pdf/2411.17699). Superscript zero denotes all free integer inputs set to zero. The twice-subtracted vector is $f_6=h_6-Ah_5-Mh_4$.

From [the period construction](PERIODS.md) take $V_i,J$ at rank six. For the origin use
$$
 h_6^0=A h_5^0+M h_4^0+
 \sum_i V_i\left(
 P_i^0(J)+\frac1\pi\int_0^{1728}
 \frac{\operatorname{Im}(V^{-1}\mathcal L_6^0)_i}{J-s}\,ds\right).
$$
`modular_form_r6.csv` lists the nonzero coefficients of $P_i^0$ only. `r6_reduced_moments.csv` lists the first negative $J$ moments on the common range, as an exact check. The integral defines all later ones. Neither CSV alone describes a full MSW series.

Write $x_a=h_a-h_a^0$ for $a=3,4,5$ using the lower families. For the complete answer set
$$
 B=A x_5+M x_4+N x_3+\tfrac12\mathcal J_{33}(x_3,x_3),
 \qquad
 h_6=h_6^0+B+\mathcal I_6\left((\delta b_6-B)_{\rm independent}\right).
$$
Here $\delta b_6$ on independent rows is the change in the input integer index plus the change in its cover. The operator $\mathcal I_6$ is the **homogeneous** inverse from [interpolate.py](interpolate.py) with no moments. It sets the auxiliary negative grades to zero. It gives all coefficients of the homogeneous polynomial at once. This factored form avoids storing a separate polynomial for every quadratic monomial.

`r6_operators.csv` stores the needed jets of $A,M,N$ as steps 1, 2 and 3. For each output and source degree the space-separated coefficient list starts at grade zero. Divide by `denominator` and convolve in grade with the source vector. The leading fractional powers of the target and source are understood. These matrices have the precision for the displayed variations. In particular the $N$ truncation exploits the first possible varying rank-three exponent. To continue use the formulas in [BLOCKS.md](BLOCKS.md), recomputing the necessary charge blocks. `r6_anomaly.csv` records the target functional on the origin. Its `constant` is the sum of the two product parts and the reduced period. To obtain the origin index one must also include the homogeneous interpolation of the independent poles and account for covers.
## Removing two unknown functions from the period

Keep the first three ranks fixed. Let $L_a$ denote the difference between the completed and initial functions on the path in [PERIODS.md](PERIODS.md). Put $D_{ab}=\partial L_a/\partial h_b$ for $a\le6$ and $b=4,5$. These derivatives mean varying the initial condition of the triangular integration. Dependence on these two initial conditions is affine by rank. Define
$$
 \widehat A=A+D_{65},\qquad
 \widehat M=M+D_{64}-\widehat A D_{54}.
$$
The two- and three-charge completion laws give precisely these completions. This can be seen by completing the particular change $A\,\delta h_5+M\,\delta h_4$ and expressing it in $\delta\widehat h_5=\delta h_5+D_{54}\delta h_4$ and $\delta h_4$. Both completed matrices have weight zero, with the target action on the left and the inverse source action on the right. Hence
$$
 \widehat h_6-\widehat A\widehat h_5-\widehat M\widehat h_4-f_6
$$
is independent of $h_4,h_5$. In the integral choose the artificial initial conditions $h_5=0$, $h_4=-L_4$. This makes $\widehat h_4$ vanish at the end of the path. The difference simplifies to
$$
 \mathcal L_6=L_6-\widehat A L_5-M L_4
 \quad \text{at these artificial initial conditions}.
$$
In particular the last matrix is holomorphic here. [reduce_two.py](reduce_two.py) subtracts the rank-four endpoint at every inner node before continuing. Only the first three physical series are needed along the arc. The lower rank-four and rank-five jets enter separately when adding back the **holomorphic** products. On X5 this needs part of the eleventh and twelfth nonnegative orders of rank four. [extend_four.py](extend_four.py) supplies [all 22 entries](../../../data/X5/modular/X5_r4_next2.csv) and reproduces every previous target.

## Checks on integer recovery

The two runs of [sixth.py](sixth.py) use different truncations and quadratures. The [export](sixth_export.py) checks that the integers agree and the finer finite arithmetic is within $10^{-40}$ of them. This distance alone would not suffice. The following estimates are the accompanying analytic argument under the assumptions above. [sixth_bounds.py](sixth_bounds.py) tests its numerical inequalities using Arb. As at [rank four](FOUR.md#a-bound-on-the-period-calculation) the argument is not formally verified.

For the two extra X5 rank-four orders the same proof works with finite dual sums bounded by $10^{60}$ and hence the strip norm by $10^{66}$. Use 296 outer nodes, 256 inner nodes and the same bounds on the anomaly as before. The outer error is at most $8\cdot10^{139}/2^{592}$ and the integrated inner error is below $10^{-28}$.

For rank six use 200 lower grades, matrix grade 252 and the following finer rules.

| Models | Outer nodes | Inner nodes per panel | Dyadic levels | Cutoff | Bits |
|---|---:|---:|---:|---:|---:|
| X5 | 328 | 256 | 8 | 172 | 1,010 |
| X6, X8 | 360 | 288 | 9 | 190 | 1,180 |

Use the arc and height intervals of [FOUR.md](FOUR.md#a-bound-on-the-period-calculation). The dual finite sums are below $10^{21}$ on both intervals. The omitted powers exceed 29. With $T(B,d)=e^{-2\pi d B}/(1-e^{-2\pi d})$ one has $80T(29,0.38)<10^{-26}$ and $T(29,0.03)<1$. The same inversion argument gives a dual bound of $10^{25}$ on the outer strip. The estimate for the normalized columns of $V$ on radius $1/4$ can be taken as $10^{140}$, allowing 15 scaled derivative steps of cost below $10^5$ with radial decrement $1/180$, leading exponents at most $15/4$ and absolute normalized eta exponent at most 84. Thus the series tail on the arc is below $10^{-170}$ and included in the finite matrix solve.

For the holomorphic matrices $A,M$ the finite absolute sums of individual entries are bounded as follows.

| Matrix | Heights $[0.8,4]$ | Strip $[0.63,1.4]$ | Arc heights $[0.866,1]$ |
|---|---:|---:|---:|
| $A$ | $10^{31}$ | $10^{11}$ | $10^9$ |
| $M$ | $10^{87}$ | $10^{38}$ | $10^{30}$ |

The omitted physical powers are at least 215. At height $1/4$ the inverse transformation for matrices has sup norm below 80 by the two finite Fourier transforms. The per-split absolute anomaly bound is below 100 for $D\le270$ on a real integration path. At this height and its inverted points the bounds $10^{30}$ and $10^{70}$ on the first two series give $|D_{54}|,|D_{65}|<10^{34}$ and $|D_{64}|<10^{76}$ entrywise. For the last estimate include the intermediate change at rank five. Apply the inversion argument first to $A$ and then to $M$, using the displayed completions. The feedback factor is at most $80T(215,0.55)<10^{-310}$. This gives bounds $10^{38}$ and $10^{100}$ at height $1/4$. The matrix tails are below $10^{-120}$ on the strip and $10^{-259}$ on the arc.

For $\widehat A$ the code uses the Jacobi sum and its Gaussian correction instead. The Jacobi estimate in [FIVE.md](FIVE.md#bounds-for-the-second-run) works with $m=15k$, three squares at most and shift at most 19. Use $2\cdot10^{60}\rho^{201}/(1-\rho)$ with $\rho=4e^{-2\pi y}$, below $10^{-193}$ on the arc. The finite $2G$ sums are below $10^8$. The real-arc row norm of the completed adjacent product is below $10^{20}$.

On the parameter-two ellipse of the outer rule the first three functions are bounded by $10^{12},10^{28},10^{55}$. With the temporary endpoint choice one may take $|L_4|<10^{70}$, $|\Phi_4|<2\cdot10^{70}$, $|\Phi_5|<10^{87}$ and $|L_6|<10^{114}$, where $\Phi$ denotes a value along the path. The matrix estimates give an absolute integrand below $10^{150}$ including the sector sum, arc derivative and dual factor. The outer error is below $8\cdot10^{150}/2^{656}<10^{-45}$.

For the inner rule $256^2/270>172$ and the omitted real Gaussian tails are below $4e^{-172\pi}<10^{-233}$. The per-split kernel on the panel ellipses is below $10^3$. The derivative bounds through rank six may be taken as $10^{22},10^{35},10^{54},10^{72},10^{90}$. At the fourth rank the endpoint subtraction doubles the error bound for a running value. Using $6B/4^{256}$ for each integrated derivative of bound $B$, the respective error bounds on the terminal integrals are $10^{-130},10^{-117},10^{-98},10^{-80},10^{-62}$. For instance at rank six one adds propagation terms bounded by
$$
 2\cdot10^{12}10^{-80}+10^{27}10^{-98}+10^{46}10^{-117}+10^{60}10^{-130}.
$$
Including the subtractions, the error is less than $10^{-59}$ per component. After multiplication by the dual forms and summation it is below $10^{-31}$. These estimates leave room for the Fourier and Gaussian tails, and suffice to identify the unique integer under the stated assumptions.

## Independent tests

[shift_six.py](shift_six.py) perturbs all rank-three inputs simultaneously and directly integrates the resulting reduced period, including the quadratic term. The largest discrepancies in the coarser tests were below $2\cdot10^{-31}$ on X5, $3\cdot10^{-27}$ on X6 and $2\cdot10^{-33}$ on X8. This check extends the rank-three series beyond the published grade 100 for use on the arc. [verify_six.py](verify_six.py) reads the saved series, products, covers, moments, polynomial and operators back, checks every fixed and independent entry, compares the earlier response tables and tests a further simultaneous assignment by homogeneous re-expansion. These are consistency tests of the calculation. The geometric and modular assumptions remain essential.
