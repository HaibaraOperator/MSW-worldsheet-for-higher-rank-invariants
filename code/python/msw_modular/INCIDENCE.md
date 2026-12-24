# Additional polar values at fixed Hilbert polynomial

[Guide](README.md) · [Curve factors](FACTORS.md) · [Calculation](incidence.py) · [Earlier two-ideal calculation](../fixed_msw/PAIR_PROJECTION.md)

The additional values are **conditional**. There are two different levels of geometric input. Flags `I3` and `I4` use a single surface ideal. Flag `IP` also assumes a cancellation for the auxiliary presentations described below. The original tables in the parent directories are unchanged. In particular the `IP` values can be dropped without changing the rank 1–4 reconstructions.

| Model | Single ideal | Additional pair hypothesis | Total | Ranks | Degrees represented |
|---|---:|---:|---:|---|---|
| [X5](../../../data/X5/modular/incidence.csv) | 15 | 221 | 236 | 5–10 | 0–4 |
| [X6](../../../data/X6/modular/incidence.csv) | 21 | 62 | 83 | 7–10 | 0–3 |
| [X8](../../../data/X8/modular/incidence.csv) | 0 | 3 | 3 | 10 | 0–1 |

The `free_without_IP` column of `summary.csv` gives the dimension left if only the single-ideal additions are accepted. The column `free_before_new_geometry` omits all the new geometric counts, including the X5 rank-two specialization. All dimensions hold earlier ranks fixed.

## Test and formula

Write $P_d=P(k,d)$, $V=m_r-rd+P_d$, $i=j-\lfloor rd/2+d^2/(2kr)-P_d\rfloor$ as in [the original conventions](../fixed_msw/geometry.py). The program requires the [fixed-charge test](../fixed_msw/bounds.py) to leave only full, untwisted signatures $(x,y)$ with $y=x+d$. The first loss is $f_x=rx+P_d-P_x-P_y$. Require $b=i-f_x\ge0$, $V-i-rx>0$ and
$$
 2\max(yr-ad,xr+ad)<kar(r-a)\quad(1\le a<r),\qquad
 2P_t<rt\quad(1\le t\le y).
$$
The former is the proper-support slope check and the latter excludes sections of the negative dualizing twist in the curve argument. We stop each run when an additional type can occur, a strict bound fails, or a curve coefficient is unavailable. The numerical tests alone do not prove completeness or uniqueness of the presentations.

Write $p$ for the MacMahon product with exponent $e(X)$ and $B$ for [the signed factors](FACTORS.md). The value used at a fixed polynomial is
$$
 \bar\Omega_{r,d}[j]=
 \sum_x (-1)^{V-rx-f_x-1}(V-i-rx)
 [t^{i-f_x}]\,p(t)B_x(t)B_{x+d}(t).
$$
Here $B_0=1$. The `pieces.csv` file records the two curve degrees, the first and remaining losses, the width and the resulting signed contribution for every summand. All new rows have zero multicover by direct charge division. The two-ideal calculation reproduces 540, 264 and 153 earlier coefficients on X5, X6 and X8 respectively, excluding rows used solely to infer the higher curve factors. These tests include the earlier local calculations. They do not validate untested singularities.

## Single-ideal ranges

The underlying geometric input is the [surface ideal presentation](../fixed_msw/CALCULATION.md#the-surface-ideal-presentation) and the marked-ideal factorization in [FACTORS.md](FACTORS.md). With only $x=0$ the equation is a section of $I_Z(r)$, for a one-dimensional scheme of degree $d$ and Euler characteristic $i-P_d$, including any finite defects. When restriction is surjective and higher cohomology vanishes, the projective dimension is $V-i-1$. Combining the smooth relative sign with the mark sign gives $(-1)^{V-1}(V-i)[t^i]pB_d$.

Here is the regularity argument used to check the new ranges. For a general hyperplane nonzerodivisor let $K$ be the kernel presenting the projected quotient, and $\Sigma$ its slice. If the restricted source surjects on sections of the slice from twist $a$ on and the restricted kernel is generated under multiplication from $a+1$ on, then $h^1K(t)$ is nonincreasing for $t\ge a$. Equality from $t$ to $t+1$ implies every kernel section on the slice at $t+1$ lifts. Multiplication propagates this lifting, so the common value is zero by Serre vanishing. Thus the decrease is strict until zero. The dimension of the image at twist $a$ is at least the sum of the slice Hilbert function through $a$, by multiplication by the nonzerodivisor. These arguments apply with finite marks present.

**X5, `I4`.** For $d=4$ and $6\le r\le10$ take $3\le i\le r-3$. A length-four slice imposes four conditions by degree three, and its ideal is 4-regular. The image at twist three has dimension at least $1+2+3+4=10$. The curve has no first cohomology in twist three, since a nonzero dual section would require a subcurve of degree $t\le4$ with $2P_t\ge3t$. Thus $h^1I_Z(3)\le (12+i-2)-10=i$. The preceding strict decrease proves the required evaluation.

**X6, `I3`.** For $d=3$ take $i=4,\ldots,6$ at $r=7$ and $4\le i\le r$ at $r=8,9,10$. Under projection to ordinary three-space the source is $\mathcal O\oplus\mathcal O(-2)\oplus\mathcal O(-4)$ with generators $1,y,y^2$. If the general length-three slice is the entire fibre, the degree-three pure curve is the full inverse image of a line. The ordinary line equations generate its ideal. It is a complete intersection, and $r-1$ separates the remaining $i$ marks by the [weighted monomial bound](../fixed_msw/coefficients.py).

Otherwise the two generators $1,y$ suffice on the general slice. Indeed the ordinary linear functions have image of dimension at least two. Their products through degree two either fill the slice or leave a single missing dimension supplied by $y$. Let $F'$ be the image of the first two summands in the projected structure sheaf $F$ of $Z$, and $s$ the length of $F/F'$. The Hilbert function of $F'$ is at least $3t$ for $t\ge2$, from the slice dimensions $1,2,3,\ldots$. Hence $s\le i-3$. No non-pencil degree-three subcurve has $2P_{\rm actual}\ge 2\cdot3$, and the strict inequality also holds for degrees one and two. Thus $H^1(F(2))=0$ and $h^1(F'(2))\le s$. For the kernel $K'$ of the first two summands, $h^1K'(2)\le 6+i-3-s+s-6=i-3$. The kernel on the slice is 3-regular, so the same strict decrease proves surjectivity onto $F'(r)$. The quotient $F/F'$ is generated by $y^2$, and $r-4\ge s-1$ separates its length. This gives surjectivity onto $F(r)$. The higher vanishing on the pure curve is immediate from the same subcurve test.

## Additional hypothesis for `IP`

For each surviving signature we use the intersection with the surface unit and the dual of the pole ideal as in [the earlier argument](../fixed_msw/PAIR_PROJECTION.md#recovering-the-presentation). On the positive side this gives an ideal $A$ of degree $y$ with extra loss $l$. On the other side the dual object $B$ comes from a degree-$x$ pure curve with a marked quotient, twisted by $-r$, with loss $t$, $l+t=b$. We assume the following statements over the entire indicated range, including common and nonreduced components.

1. The intersection and dual procedure gives precisely these presentations for stable sheaves at this polynomial, uniquely up to the stated scalars, with the same analytic germs. There are no other strata.
2. The two simple diagonal objects admit the [cyclic critical charts](../fixed_msw/PAIR_PROJECTION.md#local-weights-at-fixed-charge) with no negative or degree-zero cross maps. Their signed diagonal integrals are $(-1)^l[pB_y]_l$ and $(-1)^t[B_x]_t$ respectively. In particular the marked dual factor has the claimed weights also on singular curve families.
3. Across the included signatures the negative projective arrows and the positive arrows of zero determinant cancel with their local weights. For the earlier cases this was checked via finite images and the unique generic image supported on the missed-evaluation subscheme. The extension to all of the new collisions is a hypothesis. Uniqueness of the carrier for a general annihilating functional and the relevant tensor vanishings are important open checks.

Under these assumptions the difference of the positive and negative projective integrals is the signed dimension difference times the two diagonal integrals, by the local blowup calculation at **one** polynomial. The dimension difference is $m_r-r(x+y)+P_x+P_y-b=V-i-rx$ by the Euler pairing. The sign after the two marks is $(-1)^{V-i-rx-1+b}$. Summing over the losses gives the formula. We have used no identity for a change in the surface index between stability conditions. The 286 entries with this extra hypothesis must be treated as conditional predictions.
