# The cubic boundary at degree $7k$

[Combined polar tables](COMBINED.md) · [Support tests](cubic_cap_height.py) · [Curve equations](mixed_cubic.py) · [Variation of each index](mixed_check.py)

This is a **conditional geometric calculation**. It extends the [short cuts](QUADRIC_CUTS.md) and [first cubic](CUBIC_CAP.md) to a collision of two short presentations. The treatment of the collision and the choice of compact signed multiplicity are additional hypotheses. The comparisons on X6 and X8 helped identify the missing contribution. They are consistency tests with partly shared inputs.

| Model | Degree, loss | Geometry | With GV | First possible uncounted quadric residual | Net term | Matrix term | Index changes |
|---|---|---|---|---:|---:|---:|---|
| X8 | 14, 20 | [Equation](../../../data/X8/modular/mixed_cubic.csv) | [Check](../../../data/X8/modular/mixed_cubic_checks.csv) | 4 | 2,320 | 104 | [42 polynomials](../../../data/X8/modular/mixed_cubic_changes.csv) |
| X6 | 21, 30 | [Equation](../../../data/X6/modular/mixed_cubic.csv) | [Check](../../../data/X6/modular/mixed_cubic_checks.csv) | 6 | −3,016 | −116 | [71 polynomials](../../../data/X6/modular/mixed_cubic_changes.csv) |
| X5 | 35, 50 | [48 lower inputs](../../../data/X5/modular/mixed_cubic_terms.csv) | [New value](../../../data/X5/modular/mixed_cubic_gv.csv) | 9 | −17,000 | −400 | [127 geometric polynomials, 15 new numbers and 130 changed polynomials with GV](../../../data/X5/modular/mixed_cubic_changes.csv) |

## First supports and ordered flags

Take $k=H^3$, $s=h^0(H)$, $t=h^0(2H)$, $n=7k$, $i=10k$ and $v=P_n-i=18k$. Include the hyperplane terms through residual $e=3k-1$. For a quadric with residual $x$, impose $3x+3k<n$ and $P_n-U_2(n-x)-P_x-2x\le i$. This admits $0,k$ on all models and also 1 on X5. The equal loss at $2k$ lies outside the chosen orientation. Use the [short quadric weights](../../../data/X5/modular/mixed_cubic_weights.csv), including residual factors. At $x=k$ the signed term is $(-1)^k\binom{s}{2}t(t+k)$. X5 also has the [ordered flag](../../../data/X5/modular/mixed_cubic_nested.csv) $(1,14,20)$ contributing $100\cdot(-129375)\cdot2875=-37\,195\,312\,500$.

Two distinct quadrics cannot cover the required degree without a common plane. The earlier uniqueness test now reaches $k+2\max x=3k=e+1$. **Assume** that the closures of the short flags, the plane over a net and the compact matrices below account for this boundary once, including their intersections and nonreduced members. There is no independent long-orientation term in this prescription. The numerical inequalities alone do not prove this gluing rule.

After the short cuts, the [support tests](../../../data/X5/modular/mixed_cubic_profiles.csv) exclude first supports of degrees four through ten and the Hilbert-function bound covers the tail. On a first cubic the only remaining [unstable split](../../../data/X5/modular/mixed_cubic_splits.csv) has degrees $(2,1)$ and kernel charge $3k$. The bounds $5k+10k+3k=18k$ force equality. The outer signed width $W(7k,3k,0)=s(s+3k)$ multiplies the [net count](SCROLL.md) $V=B_{3k}(k)-\operatorname{Hyp}_{k-1}(3k,k)$. The subtraction uses geometry alone. It gives $58,-58,-170$ on X8, X6 and X5.

For a check, enumerate triples of distinct quadratic monomials in the linear variables with no common factor and two linear syzygies. Include the $\binom{s}{2}(s-2)$ plane flags. The sum before signing is also half the number of ordered indices $(i,j,u,v)$ with $i\ne j$, $u\ne i$, $v\ne j$, plus $\binom{s}{3}$. These counts are recorded for [X8](../../../data/X8/modular/mixed_cubic_matrices.csv), [X6](../../../data/X6/modular/mixed_cubic_matrices.csv) and [X5](../../../data/X5/modular/mixed_cubic_matrices.csv).

## Semistable first cubic

Under the [filtered projection and lift assumptions](../fixed_msw/CALCULATION.md#filtered-projection-for-small-ranks), $D(-2)$ has a section at ground charge $k$. The proper-image slope bound is negative. The full section gives $I_{C/S}\simeq I_{U/S}(-2)$ on the cubic $S$, where $U$ has genus minus one $P_k=k$. Use the ground classification of $U$ as the intersection of two hyperplanes $\ell_1,\ell_2$. Then $S$ has equation $\ell_1 Q_2-\ell_2 Q_1$. Modulo quadrics the extra maps $I_{U/S}\to\mathcal O_S(2)$ form $H^0(\omega_U(-1))=H^0(\mathcal O_U(1))$. A nonzero class is represented by a third independent linear form $\ell_3$. The other images are $\ell_i Q_3-\ell_3 Q_i$, $i=1,2$. Adding quadrics varies $Q_3$.

When the three minors of $(\ell,Q)$ have no common divisor, the Hilbert–Burch resolution on $X$ is
$$
 0\longrightarrow\mathcal O_X(-4)\oplus\mathcal O_X(-5)
 \longrightarrow\mathcal O_X(-3)^3\longrightarrow I_C\longrightarrow0 .
$$
It gives Hilbert polynomial $7kz-18k$. The unique linear syzygy determines the span of $\ell$ and the quadratic column is unique up to scale and addition of $\ell L$ for a linear form $L$. A prior plane cut would have degree at least $4k+1$, exceeding the intersection with a cubic without this component. A prior quadric cut would have degree at least $6k$. Equality would make the cut a complete intersection with a cubic, forcing the net modulo the quadric to span at most one cubic. The linear syzygy with independent coefficients precludes such a net.

### The signed multiplicity

Use the full projective bundle over $\operatorname{Gr}(3,s)$ with fibre $\mathbb P(H^0(2H)^3/(\ell H^0(H)))$ in coordinates on the chosen three-space. Its dimension is $2s+3t-10$. The assumption on compact multiplicity assigns
$$
 M=(-1)^{2s+3t-10}\binom{s}{3}(3t-s).
$$
For comparison, the open subset with proper minors has Euler characteristic zero. Fix three coordinate linear forms. At these low degrees the common-factor tests lift to the ambient graded polynomial ring, with one extra weight-two generator on X6. The diagonal torus preserves the tests. There are $3(t-s)$ isolated fibre weights represented by a single nonzero $Q_i$ not divisible by $\ell_i$. They all give minors with a common quadric. Each of the remaining $s$ weights gives a projective line of $Q_i=c_i\ell_i L$ modulo simultaneous translation of the $c_i$. There is a common factor $L$, with a second factor at the three points where two coefficients agree. The common-quadric stratum therefore contributes $3t$ to the fibre Euler characteristic. The common-linear-only stratum contributes $-s$. Their sum is the full fibre Euler characteristic. The prescribed boundary restores the deleted contribution with the indicated sign. A proof of the signed local geometry there remains open.

## Effect on the indices

With the [optional curve substitution](GV_UPPER.md), the compact prescription gives
$$
 B_{35}(50)=-864779778898338938594070266609292588647953436268516761800 .
$$
Keeping only proper matrices increases this by 400. On X8 and X6 it leaves discrepancies of 104 and −116 in the sense of series minus proper count. The [X5 sensitivity file](../../../data/X5/modular/mixed_cubic_sensitivity.csv) records the derivative with respect to this curve coefficient and the exact compact-minus-proper change, including the nonconstant terms in geometry. The new numerical X5 rows in this step are $(d,j)=(5,65)$ at rank eight, charges 10 through 15 at rank nine and charges 15 through 22 at rank ten. The constant of a polynomial is not a numerical index.

### Reproduction

Run in this directory. Use the same later-stage switches in each comparison if reproducing a historical step. The first run of `mixed_cubic.py` without `--gv` needs no GV substitution. All steps omit wall-crossing formulas.

```sh
python -B mixed_cubic.py --gv
python -B gv_upper.py --k 5 --mixed-cubic
python -B combined.py --gv --verify --without-mixed-cubic --dest before
python -B combined.py --gv --verify --without-prefix-cuts --dest after
python -B mixed_check.py --before before --after after
```

The [connected curve table](../../../data/X5/modular/gv_mixed_connected.csv) retains the unresolved directions through degree 44. The mixed cubic supplies one further input to the recursion.
