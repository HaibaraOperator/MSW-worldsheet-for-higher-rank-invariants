# Rank four as an affine modular family

[Overview](README.md) · [Series convention](low/README.md) · [Cauchy representation](PERIODS.md) · [Two-charge response](RESPONSE.md)

We obtain an all-orders expression with parameters. No numerical choice of a free index is proposed. Results at this rank assume the completion and holomorphy in [the period argument](PERIODS.md), the fixed geometric inputs used through rank four and the existence of **at least one physical solution with integer indices** after the indicated multicover subtraction. On X5 this includes [the four additional rank-two counts](README.md#quintic-at-rank-two) and [the marked cubic](MARKED_CUBIC.md). All three use the [low-rank pencil inputs](LOW_PENCILS.md). The higher-rank incidence hypothesis is unnecessary for these results.

| Model | Rank 3 inputs | New rank 4 inputs | Rank 4 pivots | Rank 4 physical poles | Rows including nonpolar examples |
|---|---:|---:|---:|---:|---:|
| X5 | 37 | 122 | 3 | 241 | 351 |
| X6 | 15 | 54 | 0 | 105 | 175 |
| X8 | 11 | 33 | 1 | 65 | 115 |

## Using the expression

Let $z$ run over the rank-three coordinates `u_d_j` and $x$ over `u_4_d_j`, the independent rank-four integer indices. A row of `X*_r4_first10.csv` gives the two affine constants, their common linear coefficients and the multicover. This file contains all negative exponents followed by **the first ten nonnegative exponents in each sector**, including any exponent zero. The powers are rational. The columns give derivatives with respect to the named inputs.

Use $V_i,J$ from [the higher-rank normalization](PERIODS.md#a-basis-and-its-inverse) at $r=4$. For each label $a$ in `modular_form_r4.csv` let $P_{ia}$ be the polynomial whose `J_power` and `coefficient` occur with that `column` and `parameter`. Omitted terms vanish. Let $C_i^0(J)$ be just the integral part of the Cauchy representation at the rank-three affine origin. Use the full rank-one and rank-two functions and the rank-three constant function. For a rank-three label $z$ take its homogeneous variation from the rank-three formula CSV and form $K_z$ using [the normalized Jacobi product](RESPONSE.md#perturbation-and-contraction), with the minimal number of squares and then minimal sum returned by `jacobi.parts`. At rank four the squares come from $(5,2,1),(3,3),(2,2,2)$ for X5, X6 and X8 respectively.

The exact affine expression is
$$
 h_4=\sum_i V_i\Big(C_i^0(J)+P_{i,\mathrm{constant}}(J)
       +\sum_z z P_{iz}(J)+\sum_x x P_{ix}(J)\Big)+\sum_z z K_z .
$$
Here $z$ and $x$ in the sums denote the **values** of the respective coordinates. At the origin each independent missing integer index is set to zero as a basis convention. The corresponding rational index can have a nonzero cover. Every derivative is computed with the other independent inputs fixed.

The file `r4_moments.csv` supplies exact negative $J$ coefficients of $C_i^0$ through the shared orders available by triangular decomposition. Beyond that finite jet use the defining integral. For a target, `r4_anomaly.csv` gives the value of the annihilating functional on the anomaly, including its dependence on $z$. For the pivots this is exactly the right side to use in [the equations](PERIODS.md#finite-equations-and-arbitrary-continuation). This file does not include the remaining homogeneous interpolation of the input poles. In particular `constant` there is different from the constant of the full index. The entry `finite_sum_distance` gives an upper estimate for the finite quadrature's distance from the recovered value before accounting for the analytic bounds below.

## Why an integer can be recovered

Let the target be either a pivot or one of the displayed nonpolar coefficients. The exact adjoint interpolation gives $b_{\rm target}=U b_{\rm independent}+R$, where $R$ is a linear combination of negative moments. The variation of $R$ in each rank-three input is computed exactly by the two-charge response, independently of integration. For every requested output the coefficients of both sets of **free** parameters are integral. This is checked over the rationals. All covers at rank four depend only on ranks one and two. The actual physical integer value therefore differs from the affine constant of the integer index by an integer. This establishes integrality of that constant conditional on the assumptions above. In particular it is unnecessary to assume the affine origin is a geometric solution.

[The integration](four.py) computes the constant before rounding. [The compiler](four_export.py) subtracts the exact cover, checks the two integrations and requires the high-precision finite ball to be within $10^{-40}$ of one integer. The error estimates below leave ample room inside the rounding interval. This step is conditional integer recovery, not an identification of a parameter value by rounding. The resulting polynomial coefficients are recovered by exact triangular decomposition. Every parameter column is re-expanded at all the displayed grades.

## A bound on the period calculation

These estimates apply to the second run with 200 lower grades, 280 outer nodes, 256 nodes per inner panel, cutoff 140 and 940 bits of precision. [four_bounds.py](four_bounds.py) checks the data-dependent inequalities with Arb. The proof of the estimates and the physical assumptions are not machine formalized.

**Dual functional.** For a row of moment weights $\beta_{iu}$ put
$$
 g(\tau)=-\frac{J'(\tau)}{2\pi i}
       \left(\sum_{u\ge1}\beta_{iu}J^{u-1}\right)_{i}^{\!t}V^{-1}.
$$
Here the middle factor is a row. This is a holomorphic dual form of weight $7/2$ away from the cusp. The zeros of $J'$ remove the elliptic singularities of $V^{-1}$. Its constant pairing with any physical jet is the annihilator above, since $-dJ$ extracts the negative Laurent coefficients at infinity. Hence its Fourier coefficients at powers $-\lambda_d-j$, $j\ge0$, equal the target row minus $U$. This includes zeros at unrequested high orders. The remaining terms have exponent greater than 12 for these three models. The moment integral is the real part of $-2\int g L_4\,d\tau$ on the oriented left arc. The implementation evaluates the equivalent $V^{-1}$ expression.

**Fourier tails.** For a vector let $M(y)$ be the largest absolute component on the horizontal line of height $y$ over one period. A coefficient of exponent $a$ has modulus at most $M(y)e^{2\pi ya}$. On the line $y=1/4$, the inverted point has height in $[4/5,4]$. For $h_1,h_2,h_3$ the sums of absolute terms through grade 200 there are respectively below $10^{26},10^{66},10^{132}$. The omitted exponents exceed 189. The $S$ multiplier in the inverse direction has row norm at most 5, by the finite Fourier transform and the weight. Use the same relation for $h+L$ at the fixed anti-variable $-i$. The absolute kernel sum in the anomaly for each ordered splitting is bounded by 100 on $0\le u\le1$ and $\operatorname{Im}\tau>0$, using $\sum_{\gamma\in\mathbb Z}e^{-\pi\gamma^2/D}\le1+\sqrt D$ and $D\le80$.

More explicitly, the inequality for $M_r=M_r(1/4)$ has right side bounded by
$$
 5(A_r+T M_r+\sup |L_r(-1/\tau)|)+\sup |L_r(\tau)|,\qquad
 T=e^{-2\pi(4/5-1/4)189}/(1-e^{-2\pi(4/5-1/4)}).
$$
Here $A_r$ is the indicated finite sum bound. The anomaly suprema use only earlier ranks. Induction gives $M_1<10^{30},M_2<10^{70},M_3<10^{145}$, also bounding the values at the inverted points. Indeed $L_2$ is bounded by $100(10^{30})^2$ and $L_3$ by $200\cdot10^{30}(10^{70}+10^{62})$. Thus on the real arc, where the height is at least 0.866, the error in each lower series is less than $10^{-160}$. On the strip of heights $[0.63,1.4]$ it is less than one. The corresponding bounds for the absolute values including tails are $(10^9,10^{21},10^{41})$ on the arc and $(10^{12},10^{28},10^{55})$ on the strip. Finite absolute sums are convex in height, so both endpoints suffice.

For each $g$, take $y=0.6$. The inverted height lies between 0.98 and $5/3$, and the multiplier row norm is less than 40. The analogous finite sum is below $10^{51}$ and the factor multiplying $M_g$ is below $10^{-9}$ after including the multiplier. Hence $M_g<10^{55}$. On the strip the omitted tail costs at most $7M_g$, giving $|g_d|<10^{57}$.

**Outer integration.** Use $\tau=-x+i\sqrt{1-x^2}$ with $x$ on $[0,1/2]$ and the orientation specified in [the period argument](PERIODS.md#the-cut-in-the-j-plane). On its Bernstein ellipse of parameter 2, $|x|\le9/16$ and $|\operatorname{Im}x|\le3/16$. Thus the height stays in the specified strip and $|\tau'|<2$. The triangular anomaly bound gives $|L_4|<10^{70}$. The analytic integrand, before taking the real part, has modulus below $10^{130}$. Polynomial approximation through degree 559 and Gauss exactness bound the error by $8\cdot10^{130}/2^{560}<10^{-36}$.

**Inner integration.** [panels.py](panels.py) splits off $[0,1/128]$ and then uses seven dyadic panels $[a,2a]$ ending at one. On the first panel retain just $\gamma=0$. Elsewhere discard $\gamma^2>140D$. The implementation can suppress further terms with $\gamma^2>140Du^2$ at real nodes. In each truncation the omitted real Gaussian sum is at most $4e^{-140\pi}<10^{-189}$ by the Gaussian integral tail bound. The first panel has $\pi/(Du^2)\ge204.8\pi$.

For the fixed truncated equation on a dyadic panel, the Bernstein ellipse of parameter 4 lies within $|\arg u|<\pi/4$. Its center and radii in units of $a$ are $3/2,17/16,15/16$. Thus $\operatorname{Re}(1/u^2)>0$ and the exponential factors have modulus at most one. For real arc points, $|\arg(-i\tau)|\le\pi/6$, so $|1-i\tau u^2|\ge\sqrt3/2$. On the first small panel regularity follows directly for the zero mode. The absolute kernel sum per ordered split is below $10^3$, even when every retained exponential is bounded by one.

Continue each panel from its left endpoint along straight segments in its ellipse. The distance is less than two. The bounds on the real arc and triangular integration bound the derivatives for ranks 2, 3 and 4 on these ellipses by $10^{22},10^{35},10^{54}$. For example one can use $|\Phi_2|\le10^{22}$ and $|\Phi_3|\le2\cdot10^{41}$. Interpolation at the 256 Gauss nodes followed by integration to any point has norm at most one on a unit panel. Indeed, Gauss exactness for the squared absolute value of the interpolating polynomial gives this by Cauchy–Schwarz. Thus the error in an antiderivative is bounded by twice the best uniform approximation error times panel length. The lengths sum to one. For each derivative bound $B$ this costs at most $6B/4^{256}$ using Chebyshev truncation.

Including Fourier errors and truncated tails, the resulting errors at ranks two and three are bounded by $10^{-130}$ and $10^{-117}$. The propagated term for rank three is at most $2\cdot10^{12}\cdot10^{-130}$. At rank four the sum of the approximation error and the propagated terms $2\cdot10^{12}\cdot10^{-117}+4\cdot10^{25}\cdot10^{-130}$ is less than $10^{-98}$. These bounds leave room for the discarded Gaussian sums and their propagation. Applying the dual-form bound at the outer nodes gives an error below $10^{-38}$.

**Finite arithmetic.** The normalized column series of $V$ (with leading power removed) and $E_4,E_6$ have modulus below $10^{92}$ on $|q|=1/4$. One rough bound starts with the theta series on $|q|=1/3$ and takes at most ten Cauchy derivative steps, shrinking the radius by $1/120$ each time. Each scaled derivative costs less than $5\cdot10^4$, since $|E_2|\le28$ there. The remaining factors are bounded using $|E_4|,|E_6|<10^7$, at most three such factors and a normalized eta exponent of absolute value at most 64. The Euler product contributes at most $\exp(64(1/4)/(1-1/4)^2)$. Truncating after 200 terms beyond the leading term on the arc therefore costs less than $10^{-210}$. [check_period.py](check_period.py) adds this radius before the interval solves. Arb encloses the finite computations, including the $J$ values and the Gauss data. Combining the remaining errors gives less than $10^{-35}$, far below one half.
