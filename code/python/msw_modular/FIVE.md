# Rank five with every free input displayed

[Overview](README.md) · [Polar data through rank 10](PERIODS.md) · [Rank four](FOUR.md) · [Three-charge kernel](TRIPLE.md) · [Integral](fifth.py) · [Assembly](fifth_export.py)

The series are affine through rank five. Every varying rank is at least three, so two varying factors cannot occur in the same splitting yet. These formulas assume the lower input hypotheses, a completion as in [PERIODS.md](PERIODS.md) and existence of at least one solution with integral physical indices. They do not determine a unique index in a row with a nonzero input coefficient. The X5 series uses [the marked cubic](MARKED_CUBIC.md) at rank three and ten `IP` inputs from the [pair incidence](INCIDENCE.md).

| Model | Rank 3 inputs | Rank 4 inputs | New rank 5 inputs | Rank 5 pivots | Polar slots | Total series rows |
|---|---:|---:|---:|---:|---:|---:|
| X5 | 37 | 122 | 271 | 2 | 475 | 566 |
| X6 | 15 | 54 | 116 | 2 | 197 | 253 |
| X8 | 11 | 33 | 71 | 1 | 117 | 159 |

Each `X*_r5_first7.csv` contains the polar part and seven nonnegative exponents in each independent sector. The coefficients of `u_d_j`, `u_4_d_j` and `u_5_d_j` multiply the unknown **integer** indices at ranks 3, 4 and 5. Seven is the common precision for which the adjacent Jacobi product can be evaluated from the released rank-four tables. It is not a vanishing threshold. The expression below is defined to every order.

## Eliminating an unknown function from the integral

Write $K_{1s}(x)$ for the ordered two-charge product on $h_1,x$ in [RESPONSE.md](RESPONSE.md), with the shortest four-square decomposition chosen in the code. Put $s=4$. For this paragraph $\widehat K$ uses the second variable of the completion at $-i$. We compute the difference for the function
$$
 f_5=h_5-K_{14}(h_4), \qquad
 \widehat f_5=\Phi_5-\widehat K_{14}(\Phi_4).
$$
Since $h_4$ occurs only in the $(1,4)$ and $(4,1)$ splits and appears there linearly, its entire contribution to $L_5$ is $(\widehat K_{14}-K_{14})(h_4)$. Consequently
$$
 \widehat f_5-f_5=L_5\big|_{h_4=0}-\widehat K_{14}(L_4)=:\mathcal L_5.
$$
The notation means to set only the *initial condition* of rank four to zero in the triangular differential equation. Its integrated correction must still be included. Thus both terms on the right use only the first three holomorphic functions. This identity uses the two-charge shadow and does not require $h_4$ itself to be homogeneous.

More explicitly, the coefficient $2(-1)^\gamma G_{[\gamma]_D}$ in $K_{14}$ receives a completion term. Here $D=20k$. Sum over all $g\equiv\gamma\bmod D$, with $v=|g|\sqrt{\pi/D}$ and $A=\sqrt{1-i\tau}$. The summand is
$$
 \frac{\sqrt D}{2\pi}(-1)^g
 \left(\frac{e^{-v^2}}{A}
 -\sqrt{\pi}\,v e^{-i\tau v^2}\operatorname{erfc}(vA)\right).
$$
It follows by integrating the Gaussian kernel with variable $u/\sqrt{1-i\tau u^2}$. For $g=0$ take just the first term. The implementation in [reduced.py](reduced.py) folds the signs and counts the two endpoints of a symmetric residue just once each.

## All-order formula

Use $V_i$ and $J$ for rank five. For the coefficient labels $a$ of `modular_form_r5.csv` define $P_{ia}(J)$ by its `column`, `J_power` and `coefficient`. For the constant label use
$$
 h_5^0=K_{14}(h_4^0)+
 \sum_i V_i \left[P_{i0}(J)+
 \frac1\pi\int_0^{1728}\frac{\operatorname{Im}(V^{-1}\mathcal L_5^0)_i}{J-t}\,dt\right].
$$
The superscript zero means the affine constant of the series as supplied. It sets the remaining free inputs to zero, including their effect at lower ranks. The integral uses the upper lip of the slit as in [the period construction](PERIODS.md#the-cut-in-the-j-plane). The exact negative moments of this **reduced** integral at the available common precision are in `r5_reduced_moments.csv`.

For a rank-three input let $x_3,x_4$ denote the variations of the lower series specified by their own formulas. Its contribution to $h_5$ is the parameter times
$$
 K_{14}\big(x_4-K_{13}^{\rm lat}(x_3)\big)+
 Q_{3,1,1}(x_3)+\sum_i V_i P_{ia}(J).
$$
Here $K_{13}^{\rm lat}$ uses the lattice kernel, and $Q_{3,1,1}$ includes both the remaining two-charge and three-charge terms as specified in [TRIPLE.md](TRIPLE.md). For a rank-four input take $x_3=0$ and the corresponding homogeneous $x_4$. For a rank-five input take both zero. These choices specify every label including its representative. The constant and the parameter terms together give the rational MSW vector. Subtract the multicover to recover the integer index.

For the rows selected by the adjoint, `r5_anomaly.csv` reports the full right side before the independent rank-five poles are added. Its constant splits into `adjacent` and `reduced`. Only the total and the free-input columns enter the original period equations. The column `finite_sum_distance` refers to the higher precision finite calculation. At rank five every possible multicover uses rank one.

## Checks and recovery of the constants

1. The rational arithmetic in [next_two.py](next_two.py) computes both sets of lower-rank sensitivities. Both auxiliary choices in the three-charge construction gave identical responses. All free-input coefficients of all 978 series rows are integral. Thus existence of one integral physical solution suffices for the constant of each integer index to be an integer, as in [rank four](FOUR.md#why-an-integer-can-be-recovered).
2. The subtraction was first tested at rank four. Its four pivots and five nonnegative orders in each sector agreed with the calculation that keeps the full preceding rank in the integral. At rank five, the runs with $(112,60)$ and $(300,256)$ outer and inner nodes recover the same integers. The [compiler](fifth_export.py) verifies the finite balls, decomposes the reduced jet, re-expands every input direction and checks the anomaly on each pivot.
3. [shift_check.py](shift_check.py) changes the free parameters simultaneously and uses another Jacobi decomposition in the subtracted term. The independent numerical check includes every rank-five pivot and the first four nonnegative powers per sector. It tests the coupling to lower ranks directly. None of these artificial shifts are exported as invariant values.

## Bounds for the second run

[The finite inequalities](fifth_bounds.py) use Arb. As at rank four, these estimates are conditional on the completion and analyticity above. The geometric assumptions and analytic argument are not formally verified.

The dual form $g$ for each target is the one in [the rank-four estimate](FOUR.md#a-bound-on-the-period-calculation) with the new $V$ and adjoint. The still unlisted positive exponents exceed 19. The finite sums on both height intervals of that argument are below $10^{33}$. At height $0.6$ the multiplier norm for inversion is below 50, and $50T(19,0.38)<10^{-15}$ with $T(B,d)=e^{-2\pi dB}/(1-e^{-2\pi d})$. This gives $M_g(0.6)<10^{35}$ and hence $|g_d|<10^{36}$ on the strip of heights $[0.63,1.4]$, since $T(19,0.03)<1$. The first three series on the strip and the arc have the same bounds as in the rank-four calculation. The normalized $V$ bound at radius $1/4$ may now be taken as $10^{120}$, with at most 12 derivatives, each costing less than $10^5$, shrinking by $1/144$ per step. The leading theta exponents are at most $25/8$. The absolute normalized eta exponent is at most 64. The tail after 200 grades is below $10^{-210}$ on the arc and is included in the finite ball arithmetic.

For $K_{14}$ the Jacobi indices are $20,30,50$ and there are at most three squares. Here are details of a generous bound for the omitted Jacobi terms. On $|q|=1/4$ the three normalized theta constants in $\phi_{0,1}$, removing the common initial half-shift power in $\theta_2$, have modulus greater than $10^{-3}$ by their product expansions. The sums of absolute Fourier monomials at $|y|=1$ are below 5 for each normalized theta numerator, and below $10^3$ with a first absolute $y$-moment, also after the argument scalings by at most seven. These follow by summing the Gaussian series at $|q|=1/4$. The normalized weight-zero product has absolute sum below $10^{24}$ and first moment below $10^{30}$. The Lambert correction in [the polar subtraction](RESPONSE.md#a-small-pole-jacobi-representative) has absolute scalar sum below 10 at this radius. Even after shifting the first integer power by at most 13, a bound of $10^{50}$ suffices for each normalized $2G$ series. For height $y$ the resulting tail bound is $2\cdot10^{54}\rho^{201}/(1-\rho)$ with $\rho=4e^{-2\pi y}$, including the leading power of exponent at least $-1$ on the specified strip. The bound is below $10^{-205}$ on the real arc and $10^{-100}$ on the strip. The finite sums give $|2G|<10^8$ there.

On the outer ellipse of parameter two each absolute real-path anomaly kernel sum per ordered split is below 100 since $D\le150$. One can take $|\Phi_2|<2\cdot10^{28}$, $|\Phi_3|<2\cdot10^{55}$, $|L_4|<10^{70}$ and $|L_5|_{h_4=0}<10^{87}$. Including the at most twenty adjacent products per component gives $|\mathcal L_5|<10^{93}$. The integrand with the dual form, arc derivative and sector sum is below $10^{136}$. The 300-node outer rule has error at most $8\cdot10^{136}/2^{600}<10^{-43}$.

For the inner calculation use eight dyadic panels and the initial interval ending at $1/256$, 256 nodes each, cutoff 160. On the initial interval $256^2/D>436$ and away from it the real Gaussian tail is bounded by $4e^{-160\pi}<10^{-216}$. The per-split bound of $10^3$ on the panel ellipses still holds by the number of retained terms. Continue the truncated equations as at rank four. With zero initial rank-four function the rank-five derivative is bounded by $10^{72}$. The propagated and quadrature errors together are below
$$
 6\cdot10^{72}/4^{256}
 +2\cdot10^{12}10^{-98}
 +2\cdot10^{25}10^{-117}
 +2\cdot10^{44}10^{-130}<10^{-80}.
$$
The rank-four error in the subtracted product is amplified by less than $10^{20}$ on the real arc. Including the Gaussian and Jacobi tails leaves error below $10^{-77}$ per component, hence below $10^{-38}$ in every target. The 980-bit finite ball distance must separately pass the compiler check. These margins suffice for unique integer recovery.
