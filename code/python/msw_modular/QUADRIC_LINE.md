# Quadric sections with one residual line

**Revision.** The [nested hyperplane count](QUADRIC_CUTS.md) supplies an ordered term missing at nine X5 positions and one X6 position in these curve tables. The combined reader applies the updated equations. The original files remain available for comparison.

[Combined tables](COMBINED.md) · [Support test](quadric_line_height.py) · [Section count](quadric_line.py) · [Earlier section hypotheses](QUADRIC_FRAMES.md)

**This is a conditional extension.** The support bounds and the signed count are separate steps. We test that the only extra residual degree for a quadric in the specified range is one. To turn that result into an index we extend the fixed-polynomial section and local gluing hypotheses to an ideal of a line. In particular, the bound alone does not prove the weights at coincident supports or marked lines.

| Model | Curve equations | Numerical after GV | Earlier series checks | New numerical polar entries with GV | Fewer independent inputs, geometry / with GV |
|---|---:|---|---|---:|---:|
| X5 | [32](../../../data/X5/modular/quadric_line.csv) | [Values](../../../data/X5/modular/quadric_line_gv.csv) | None in range | 27 | 12 / 17 |
| X6 | [7](../../../data/X6/modular/quadric_line.csv) | [Values](../../../data/X6/modular/quadric_line_gv.csv) | [3](../../../data/X6/modular/quadric_line_checks.csv) | 2 | 5 / 2 |
| X8 | [2](../../../data/X8/modular/quadric_line.csv) | [Values](../../../data/X8/modular/quadric_line_gv.csv) | [2](../../../data/X8/modular/quadric_line_checks.csv) | 0 | 1 / 0 |

All five comparisons give zero difference. Each comparison uses a `series` row in `dual_gv_curves.csv`, so the tested coefficient itself was not supplied by the flag formula. Lower inputs are shared. [The X6 recursion](../../../data/X6/modular/dual_gv_sources.csv) uses some higher-genus inputs inferred from earlier flags. No entry labeled `wall` and no wall-crossing identity is used. These checks do not establish the signed extension.

## Support at fixed degree

Work at curve degree $n$, loss $i$, and $v=P_n-i$. Retain the hyperplane contribution with cutoff $e=\lfloor(n-k-1)/2\rfloor$. On its complement we seek a quadric whose multiplication leaves residual degree zero or one. It is unique under the purity and residual hypotheses. Two independent quadrics without common factor cut degree $4k<n-2$. Two with a common linear factor leave at most $k+2\le e$ outside that plane.

To exclude the remaining case, assume every quadric has residual at least two. Apply the [two-plane argument](NEAR_QUADRIC.md) starting at two. For each split, the quotient inherits the plane and quadric cutoffs reduced by the degree of the kernel. If it has first equation of degree at least three, the code can repeat the test on this smaller curve. All previous semistable and Hilbert tests still apply.

Write $U(n)=n+n^2/(4k)-E_2(n)$. The rank-two section model allows an ideal residual of degree $0\le x<(n-2k)/2$ only at
$$
 i\ge f_x=P_n-U(n-x)-P_x-2x .
$$
Keep $f_1\le i<\min_{x\ge2}f_x$ in that range. The code also checks the earlier hyperplane reverse bounds below $f_0$ and stops each interval at the first failed exclusion. In particular this gives no rule at $(k,n,i)=(3,27,54)$, where $x=1,3,9$ all enter together.

### Quartic section bounds

For the extra quartic tests take the dual $D$ of the curve ideal on the first quartic and $g=n-4k$. As in the [projection test](DUAL.md#higher-curve-degrees), a full section of $D(-1)$ would leave a degree-$g$ curve at genus minus one at least $v-10k-g$ with first equation of degree at least three. For this residual we can use the estimates that exclude containment in a plane. At twist $-2$, $n-8k\le1$ in these cases. A full image would give a smaller equation and a proper image fails the slope test.

For a proper section of $D(-1)$ of surface degree $s$, let $x$ be the gain of the saturation $A$ of the image. The slope bound is
$$
 0\le x\le s(g/4-k(4-s)/2).
$$
Only $s=2,3$ occur here. At $s=2$ this forces $x\le1$. For $s=3$ use the primitive quotient $V$ with degree parameter $d=g-3k-x$. Its characteristic is at least $m_4+v-5n+10k-(m_3+P_x-3x)$. In twist two we have $H^2(D(1))=0$ by minimality, so $h^0(V(2))\ge \chi(V)+2d+k+h^2(A(2))$.

For $x=0$ the last summand is $m_1$. For $x=1$ at least $m_1-2$ linear forms vanish on the line. These lie in $\operatorname{Hom}(A,\mathcal O_{3H}(1))$. Indeed, dualizing the saturated unit leaves the ideal in the unit dual with quotient contained in the pure one-dimensional dual of its cokernel. Vanishing generically on the line thus suffices. This uses the pure saturation and Cohen–Macaulay duality hypotheses of the earlier construction.

On X5 with $d=2,3$ cut the primitive quotient by a general smooth plane quintic. The three restrictions bounding sections have degrees $d,d+5,d+10$. Earlier twists have negative degree. A line bundle of degree at most three has at most one section because canonical conics separate any subscheme of length at most three. Riemann–Roch now bounds the sum of the three section dimensions by 11 and 13, respectively. We use a slice avoiding the singularities and the nonfree points of the quotient.

If a proper unit with $x\le1$ survives, it has only one section in its saturation. At $x=1$ the pure quotient on the line has characteristic at most $P_1-s<0$. For each possible image divisor the saturation is fixed generically and hence fixed globally. The finite-union argument of [the cubic image calculation](COMMUTING.md#a-section-bound-in-degrees-38-and-39) gives $h^0(D(-1))\le1$. The profile search uses this bound only when all other images have been excluded.

## The signed extension

For $x=0,1$ put $u=n-x$, $L=m_2+U(u)-2u$. The fixed presentation is
$$
 0\longrightarrow I_Z\longrightarrow I_C(2)\longrightarrow T\longrightarrow0 ,
 \qquad \deg Z=x,\qquad \chi(T)=L-c .
$$
Assume that these presentations give the remaining signed incidence after hyperplane flags, with cancellation of discarded reverse presentations at the same polynomial and the same free point series. This includes line components lying in the quadric, finite defects and the equal-slope strata. We assume the section Euler weight extends to these loci. We do not vary a stability parameter.

For the projective part replacing the unit by $I_Z$ changes the Euler pairing by $-2x$ because the quotient has surface degree two. For each primitive factor the change is $-x$. Thus use
$$
 (-1)^{f_x+L-1}(L-c-2x)\,\bar\Omega_2(u,c)
$$
in the rank-two notation of [the earlier count](QUADRIC_FRAMES.md). When $u-k$ is even set $w=(u-k)/2$, $a=P_u-P_w-P_{u-w}-w-(P_u-U(u))$ and $A_j=(m_1+P_w-w-x-j)\Omega_1(w,j)$. Add the unordered-pair term
$$
 \frac{(-1)^{f_x+L}}{2}\sum_{j=0}^{c-a}A_j A_{c-a-j}.
$$
Fold the residues and measure $c,j$ from the respective ground grades. Multiply both terms by $B_x(i-f_x-c)$ and sum. Here $B_0(b)=\delta_{b0}$. Every $x=0$ coefficient is cross-checked against the earlier section routine, and the paired diagonal is tested for the quarter cover. The hyperplane contribution is added once.

| Model | Cutoffs | Unstable splits | Profiles | Quartic bounds | Section terms | Linear expressions |
|---|---|---|---|---|---|---|
| X5 | [limits](../../../data/X5/modular/quadric_line_limits.csv) | [splits](../../../data/X5/modular/quadric_line_splits.csv) | [profiles](../../../data/X5/modular/quadric_line_profiles.csv) | [quartics](../../../data/X5/modular/quadric_line_quartics.csv) | [sections](../../../data/X5/modular/quadric_line_sections.csv) | [terms](../../../data/X5/modular/quadric_line_terms.csv) |
| X6 | [limits](../../../data/X6/modular/quadric_line_limits.csv) | [splits](../../../data/X6/modular/quadric_line_splits.csv) | [profiles](../../../data/X6/modular/quadric_line_profiles.csv) | [quartics](../../../data/X6/modular/quadric_line_quartics.csv) | [sections](../../../data/X6/modular/quadric_line_sections.csv) | [terms](../../../data/X6/modular/quadric_line_terms.csv) |
| X8 | [limits](../../../data/X8/modular/quadric_line_limits.csv) | [splits](../../../data/X8/modular/quadric_line_splits.csv) | [profiles](../../../data/X8/modular/quadric_line_profiles.csv) | [quartics](../../../data/X8/modular/quadric_line_quartics.csv) | [sections](../../../data/X8/modular/quadric_line_sections.csv) | [terms](../../../data/X8/modular/quadric_line_terms.csv) |

In `quadric_line.csv` the column `hyperplane_constant` is only the constant part of the hyperplane expression. The two contributions `x0` and `x1` are already multiplied by the point-free factors. A blank `B` has remaining variables, listed in `quadric_line_terms.csv`. With GV, X5 gains two numerical entries at rank eight, eight at rank nine and seventeen at rank ten. X6 gains grades 65 and 66 at rank ten, degree two. Both branches preserve all previously assigned numerical values.

## Reproduce

Run from `code/python/msw_modular`. Remove `--gv` to use geometry alone. The last command omits this extension and retains the [earlier two-plane reduction](NEAR_QUADRIC.md).

```sh
python -B quadric_line.py --gv
python -B combined.py --gv --verify --without-neutral-cuts
python -B combined.py --gv --verify --without-neutral-cuts --without-quadric-line --without-forced-axes --dest before
```
