# From prescribed poles to the higher-rank series

[Data guide](README.md) · [Low ranks](low/README.md) · [Basis](principal.py) · [Continuation](interpolate.py) · [Numerical check](check_period.py)

This is a conditional construction. We assume the charge-conjugation invariant, weight $-3/2$ MSW completion and its collinear holomorphic anomaly. We also assume the listed support cutoff, holomorphy of the holomorphic part on the upper half-plane, real Fourier coefficients and analytic continuation in the independent lower-half-plane variable. The starting points are [Alexandrov and Bendriss, (2.6)–(2.8)](https://arxiv.org/pdf/2411.17699#page=8), [Alexandrov, Manschot and Pioline, (5.9)](https://arxiv.org/pdf/1910.03098#page=31) and the [theta construction](https://arxiv.org/pdf/2301.08066#page=31). The interpolation and slit-plane representation below are the approach used in this folder. They require no identity comparing stability chambers.

## A basis and its inverse

Set $k=H^3$, $c=c_2\cdot H$, $m=kr$, $n=\lfloor m/2\rfloor+1$ and $C=kr^3+cr$. We work with $0\le d<n$. Write
$$
 \lambda_d=\left\{\frac{d^2}{2m}-\frac{rd}{2}\right\}-C/24,\qquad
 h_d(\tau)=h_{r,-d}(\tau)=\sum_{j\ge0} b_{d,j}q^{\lambda_d+j},\qquad
 b_{d,j}=\overline\Omega_{r,d}[j].
$$
The polar set has $\lambda_d+j<0$. At even $r$, use $T_d=\sum_{y\equiv d\bmod m}q^{y^2/(2m)}$. At odd $r$, use
$$
 T_d=\sum_{y\equiv m+2d\bmod 2m}q^{y^2/(8m)}
 \begin{cases}
 (-1)^{y/2},&m\text{ even},\\
 y(-1)^{(y-1)/2},&m\text{ odd}.
 \end{cases}
$$
At odd $m$ this choice is **twice** the normalization in [the separate low-rank formulas](low/README.md). Let $p_d$ be the leading exponent of $T_d$, equal to $d^2/(2m)$ for even $r$ and $(m-2d)^2/(8m)$ for odd $r$. Its coefficient does not vanish. Define
$$
 w=\tfrac12+(m\bmod 2),\qquad
 N=C+\begin{cases}3m&r\text{ odd},\\24\lfloor m/8\rfloor&r\text{ even}.\end{cases}
$$
After multiplying by $\eta^N$ the homogeneous multiplier agrees with that of this theta vector. For odd $r$ the difference from the rank-one transformation with $(k',c')=(rk,rc)$ has $kr(r^2-1)\in24\mathbb Z$. For even $r$ Poisson summation gives the ordinary even theta multiplier. The sign is fixed by $(2kr^3+cr)/12$ and the eta multiplier. The shifts $o_d=p_d-N/24-\lambda_d$ are all nonpositive integers. A coefficient at common order $t$ in row $d$ has physical grade $j=t+o_d$. Every negative $j$ is an auxiliary zero.

For $D_v=q\partial_q-vE_2/12$, let $D^i$ mean iteration starting at weight $w$ and increasing it by two each time. The determinant of the $n$ columns $D^iT$ has nonzero leading term by the Vandermonde determinant in the distinct $p_d$. Its weight is $n(w+n-1)$, exactly $12\sum_d p_d$. Dividing by the matching eta power and taking a finite power to kill the character gives a holomorphic function on the compact modular curve. Hence the determinant never vanishes in the upper half-plane. The matrix after the row powers have been removed is invertible at $q=0$ too.

Choose $b_i\in\{0,1\}$ and $a_i$ with $4a_i+6b_i=(N-3)/2-w-2i$. Put $T_i^*=\lfloor a_i/3\rfloor$, $\Delta=\eta^{24}$, $J=E_4^3/\Delta$ and
$$
 V_i=\eta^{-N}(24m)^i D^i T\,E_4^{a_i-3T_i^*} E_6^{b_i}\Delta^{T_i^*}.
$$
The parameter $J$ has constant term 744. In `theta.csv` the exponents are those of $V_i$ and `Delta` is $T_i^*$. The previous determinant argument and the ring of scalar modular forms imply that the full homogeneous ambiguity is
$$
 \sum_{i=0}^{n-1} V_i \sum_{t=0}^{T_i^*} c_{it}J^{T_i^*-t},
$$
subject to the auxiliary zeros. Indeed the covariant derivative basis reduces each scalar coefficient to a level-one modular form holomorphic at the cusp. Negative weight excludes a nonzero homogeneous vector with no principal part. The rank tests below verify this conclusion independently on the finite matrices.

## Lower-rank input to the period

Continue the completion in its second variable to $\sigma=-i/u^2$, keeping $\tau$ fixed. Call its value $\Phi_{r,d}(\tau,u)$. At $u=0$ use the holomorphic limit $h_{r,-d}$. Write $[x]_m=\min(x\bmod m,-x\bmod m)$. The collinear anomaly gives
$$
 \partial_u\Phi_{r,d}=\sum_{\substack{a+b=r\\a,b>0}}\frac{\sqrt{D}}{4\pi(1-i\tau u^2)^{3/2}}
 \sum_{j\in\mathbb Z}(-1)^\gamma e^{-\pi\gamma^2/(D u^2)}
 \Phi_{a,[j]_{ka}}\,\Phi_{b,[kab-d-j]_{kb}},\qquad
 D=kabr,\qquad \gamma=rj+ad-D/2 .
$$
The sum is ordered. This uses charges $ka^2/2+j$ and $kb^2/2+kab-d-j$. The quadratic term combines with the real Gaussian into $e^{-\pi i\sigma\gamma^2/D}$. Multiplication by $d\sigma/du=2i/u^3$ gives the prefactor above. Use the continuous root with value one at zero. Terms with $\gamma=0$ remain at zero. Set
$$
 L_r(\tau)=\Phi_r(\tau,1)-h_r(\tau).
$$
Only lower ranks enter this difference. At rank one $L_1=0$.

## The cut in the J-plane

The interior of the standard fundamental domain with the vertical boundaries identified maps to the complement of $[0,1728]$. The components of $F=V^{-1}h$ are single valued there. At the endpoints the factors $E_4$ and $E_6$ in $V_i$ give singularities at worst $J^{-2/3}$ and $(J-1728)^{-1/2}$, since the derivative determinant has no zero. These are integrable.

For $0<s<1728$ use $\tau_L=-x+i\sqrt{1-x^2}$, $0<x<1/2$, $J(\tau_L)=s$, and $\tau_R=-1/\tau_L$. The left arc gives the upper lip. The second variable $-i$ is fixed by $S$. Thus $V^{-1}(h+L)$ agrees on the two lips. Reflection of Fourier coefficients and the real anomaly kernel then give
$$
 F_i(s+i0)-F_i(s-i0)=-2i\,\operatorname{Im}\big(V(\tau_L)^{-1}L_r(\tau_L)\big)_i .
$$
Applying Cauchy's formula to the negative-power part at infinity yields
$$
 F_i(J)=\sum_{t=0}^{T_i^*}c_{it}J^{T_i^*-t}+
 \frac1\pi\int_0^{1728}
 \frac{\operatorname{Im}(V^{-1}L_r)_i}{J-s}\,ds,\qquad h=VF .
$$
The polynomial degree bound follows from the row bounds at the cusp. An actual solution of the completion problem must have this form. This argument uses the existence of that solution and does not prove existence of the physical MSW theory. One solution and the homogeneous span then give all solutions with fixed lower ranks and the same pole bound.

## Finite equations and arbitrary continuation

For $u\ge1$ define
$$
 M_{iu}=\frac1\pi\int_0^{1728}s^{u-1}\operatorname{Im}(V^{-1}L_r)_i\,ds.
$$
These are the coefficients of $J^{-u}$. They first contribute to common order $T_i^*+u$. For any finite jet only finitely many are needed. Their definition uses the lower-rank functions on the whole arc. A finite lower-rank Fourier jet by itself is insufficient to compute an exact period.

Let $W_{\ell,d,j}$ be the entries of `weights.csv`. For each equation take the correspondingly numbered $\beta_{\ell,i,u}$ in `moments.csv`. Absent entries inside a valid column are zero. The equations at fixed rank are
$$
 \sum_{d,j} W_{\ell,d,j}b_{d,j}=\sum_{i,u}\beta_{\ell,i,u}M_{iu}.
$$
Each pivot has coefficient one in its equation and zero in all others. The left matrix annihilates the homogeneous columns after adjoining auxiliary zeros. Each $\beta$ is the same functional applied to the physical part of $V_iJ^{-u}$. These columns cannot meet an auxiliary negative grade in the cases used here. The `exact_rhs` column in `pivots.csv` is obtained from the exact independent low-rank reconstruction by changing bases. The [rank-four](FOUR.md), [rank-five](FIVE.md) and [rank-six](SIX.md) tables give reconstructed right sides separately, with their dependence on the lower ranks. For higher ranks a blank right side must be evaluated from the periods. Setting all periods to zero at higher rank would generally give incorrect indices.

At early orders the coefficient matrix is the same invertible Vandermonde block. [principal.py](principal.py) computes the nullspace of the small remaining block and propagates it backwards. The ranks are checked over the rationals. The free slots together with the previously fixed entries supply the independent rows. [interpolate.py](interpolate.py) first solves the square leading blocks, then the small final minor. The inverse accepts rational inputs and rational moments. For the actual series use every independent row and every moment to the desired precision. Omitted inputs in this linear algebra API are zero, which is useful to test an individual basis direction. [verify.py](verify.py) round-trips synthetic nonzero data through all 30 maps and compares selected columns with direct products. No synthetic value is copied to an index table.

[check_period.py](check_period.py) compares moments at ranks two and three from three calculations. It uses exact Fourier decomposition, a holomorphic arc integral and the integrated anomaly. For rank three this checks the affine origin. [The diagnostics](diagnostics.csv) report the maximum of $|\delta M|/(1+|M|)$, using ball arithmetic for the finite sums. The truncation and quadrature errors are not certified. No polar value is assigned by this test.
