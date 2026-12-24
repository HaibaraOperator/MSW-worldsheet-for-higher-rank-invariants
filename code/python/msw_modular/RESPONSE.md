# Exact response to the preceding rank

[Guide](README.md) · [Modular periods](PERIODS.md) · [Two-charge kernel](jacobi.py) · [Adjoint calculation](transpose.py) · [Response tables](response.py)

Suppose the lower ranks up to $r-2$ have been fixed. Change any free integer polar values at $s=r-1$, with its pivot equations enforced. Keep the **independent** polar values of rank $r$ fixed. For $r\ge3$ no multicover at rank $r$ involves rank $s$. Thus integer and rational variations agree. A change at rank $s$ is homogeneous. The change at rank $r$ is affine-linear in this perturbation, since only the ordered splittings $(1,s),(s,1)$ see it. Products of two varying factors have total rank at least $2s>r$.

Each `response.csv` gives the exact coefficient of the change at `input_r,input_d,input_j` in the row `r,d,j`. These are sensitivities, so a value in this file alone gives no absolute index. The tables include all rank 4–10 pivots and the first 10, 7 and 4 nonpolar orders of each sector at ranks 4, 5 and 6 respectively. The [two-rank response](TRIPLE.md) includes the effect of changing the rank two steps below a target. Within these sets, absent free-input entries have zero coefficient. When there are no equations at a particular rank there are no pivot rows to report. Free inputs are as in `polar.csv`. A preceding free entry can have an additional effect at still higher ranks through other partitions. A chain of these adjacent tables by itself would omit those effects.

## A small-pole Jacobi representative

We use the two-charge modular anomaly as in [Alexandrov and Bendriss, Sections 4–5](https://arxiv.org/pdf/2411.17699#page=13) and the finite-part construction of [Dabholkar, Murthy and Zagier, Sections 8–9](https://arxiv.org/pdf/1208.4074#page=62). There is no need to fit a particular optimal representative. Write $m=krs/2$. Choose at most four positive squares summing to $m$, say $\sum a_i^2=m$. Put $A=\phi_{-2,1}$, $B=\phi_{0,1}$, $y=e^{2\pi i z}$, $p=y+y^{-1}-2$ and
$$
 C=\prod_i B(\tau,a_i z)/12,\qquad
 \psi_m=\frac{B(\tau,z)}{12 A(\tau,z)}\,C .
$$
In the product each factor is divided by 12. This is weight two and index $m$, with a double pole at the origin, leading coefficient one in $2\pi i z$, and no simple pole. For the symmetric representatives $0\le x\le m$, only the central term $1/p$ of the polar Appell sum needs to be removed. Indeed all remaining translates have $y$-power of magnitude at least $2m+1$ in the defining annulus. Take the theta coefficient
$$
 G_x=-\frac12q^{-x^2/(4m)}[y^x]\left(\psi_m-\frac1p\right)
$$
and extend evenly and periodically modulo $2m$. The usual $B/A$ expansion gives
$$
 -2q^{x^2/(4m)}G_x=\sum_{v>x}(v-x)C_v+\frac{C_x}{12}
 +\sum_{a,b\ge1} a q^{ab}(C_{x-a}+C_{x+a}-2C_x),\qquad C_v=[y^v]C .
$$
The implementation builds $B$ from the three theta quotients and uses the elliptic transformation law. At each index it checks that every discarded term of exponent below $-1$ vanishes. The four squares keep the calculation small. For a term $q^n y^v$ in $C$ the Cauchy–Schwarz inequality gives $v^2\le m(4n+\ell)$ with $\ell$ the number of squares. The denominator of the resulting rational kernel divides $2\cdot12^{\ell+1}$.

## Perturbation and contraction

Use the folding convention from [the period calculation](PERIODS.md). For a variation $\delta h_s$ an admissible particular solution is
$$
 P_d=2\sum_{j\bmod ks}(-1)^\gamma G_{[\gamma]_{2m}}\ h_{1,[j]_k}\,
           \delta h_{s,[ks-d-j]_{ks}},\qquad
 \gamma=rj+d-m.
$$
Here sector indices are folded. The double pole fixes the unary-theta shadow and the sign is the one in the collinear anomaly. The two orderings give the factor two. Any two choices of representative with these data differ by a homogeneous term after contraction. The grade shifts in this product are checked on the physical charge lattice.

For a requested target let $U$ be its homogeneous interpolation row on independent poles. The corresponding variation with independent rank-$r$ poles held fixed is $P_{\rm target}-U P_{\rm independent}$. Apply this functional before doing the convolution. Transfer the resulting linear functional on the preceding Fourier series back to the preceding independent poles using [the adjoint of the interpolation](transpose.py). This takes into account the preceding dependent entries and every required nonpolar term. It also avoids computing thousands of identical changes of basis. The adjoint solves the final small minor first and then propagates the coefficients backwards through the common leading blocks.

At rank three, changing the two-charge kernel to the lattice kernel in [equation (5.71)](https://arxiv.org/pdf/2411.17699#page=33) gives the same response. On X5 this agrees with the explicit `x,y,z` variation of the two- and three-charge calculation. All rank-four rows were also tested using the lattice kernel and a second decomposition of the Jacobi index into squares. Those tests use rational arithmetic. In the released tables every nonzero response coefficient is an integer. This assertion concerns the finite list of rows computed here.
