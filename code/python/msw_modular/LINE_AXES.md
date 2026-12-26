# The next ordinary and complementary presentations

[Combined coverage](COMBINED.md) · [Calculation](line_axes.py) · [Map tests](dual_tests.py) · [Earlier endpoints](CHARGED.md) · [Earlier conventions](DUAL.md)

These extensions are **conditional**. In particular the degree and slope tests below do not prove that lifting through a line recovers the entire signed contribution. The files isolate the rows where this issue occurs. No wall-crossing formula enters. The optional [GV calculation](GV_RECURSION.md) supplies values only for the curve factors.

| Threefold | Earlier endpoints checked | New equations | Using the extra line lift | Numerical from geometry | Numerical with GV | With GV at rank 10 |
|---|---:|---:|---:|---:|---:|---:|
| [X5](../../../data/X5/modular/line_axes_gv_polar.csv) | 39 | 43 | 33 | 3 | 36 | 12 |
| [X6](../../../data/X6/modular/line_axes_gv_polar.csv) | 17 | 17 | 17 | 0 | 17 | 6 |
| [X8](../../../data/X8/modular/line_axes_gv_polar.csv) | 5 | 5 | 5 | 0 | 5 | 0 |

The three [X5 numbers obtained without GV](../../../data/X5/modular/line_axes_polar.csv) occur at $(r,d,j)=(9,22,57),(10,23,73),(10,24,68)$. Their proper divisor contributions vanish. The two added expressions both vanish at every previous endpoint, checked separately in both calculations. Seven X5 equations still need curve inputs with GV.

## Assigning the two additional pairs

Use $k=H_X^3$, $D=kr-d$, $H=(r-1)(kr-2d)/(2r)>0$, $x=\lceil H\rceil$, and the loss $i$ of [the two orientations](DUAL.md). Keep the old ordinary pairs $0\le t<x$ and the complementary unit with residual degrees $0,\ldots,x-1$ removed. For each of the two new triples

$$
 (q,t,a)=(d,x,0),\quad (D,1,x)
$$

put $n=q+t$, $f=rt+P_q-P_t-P_n$, $b=i-f$, $W=m_r-rq+P_q-i-rt$. Omit negative budgets. Add

$$
 (-1)^{W+b-1} W [z^b]\,p B_t
 \left(B_n-\sum_{\ell=0}^a\mathcal H_{n,\ell}\right).
$$

Here $p$ counts the free points, $B_t$ is the signed curve series of the smaller ideal and $\mathcal H$ is the signed [hyperplane flag series](BOUNDARY.md#hyperplane-flags-at-fixed-curve-polynomial). The factor $W$ is the width from [two-ideal incidence](INCIDENCE.md). Every retained width is positive. For the subtracted flags the code checks the internal widths and $2a<n-k$, which excludes two distinct cuts this large.

The assignment uses the following incidence hypothesis. An ordinary pair of smaller degree $t$ transfers to the complementary presentation of smaller degree $u$ by a hyperplane on the larger ideal with residual degree $u$. Require the inverse correspondence on the common locus with the signed weights above, including finite defects and the prescribed local restoration on singular strata. Give the complementary side precedence for $u\le t-H$ and the ordinary side for $t<u+H$. Thus ordinary $t=x$ loses the residual-zero cut. Complementary $u=1$ loses residuals up to $x$, including $x$ in the integral case. Reversing twice with a new choice strictly decreases the starting degree. Beyond these ranges require a forced cut of residual at most one on the ordinary side or at most $x$ on the complementary side, unless the [restriction test](CHARGED.md) already excludes that pair.

For a subsupport of degree $s$ bound the pole $p_s$ by $n$ and by $n-a-1$ for $s=1$ on the retained locus. The slope test is

$$
 2(rp_s-sq)<kr s(r-s),\qquad 1\le s<r .
$$

The sole permitted equality is $s=1$ on the complementary side with integral $H$, subject to the earlier equal-slope assumption. The dualizing-section test requires $2P_c<rc$ on all subcurves of degree $c$, using the improved bound when cuts up to residual $a-n+c$ are excluded. These checks are in `inspect_line`. They impose necessary numerical conditions on the proposed presentations. The gluing, recovery and signed overlap assertions remain hypotheses.

## Primitive obstruction

Retain the earlier proper-image and kernel exclusions. At a failure of the primitive section test, write $\delta=d-k(r-1)+x_0-y_0$ for the degree parameter of that signature. Set $A=\delta-k(2-r)$ for a proper image with $y_0=0$, or $A=-\delta$ for a kernel with $x_0=0$. Let $S_r$ denote the first allowed energy at the folded charge, and let $\lambda$ be the loss still available. Define $E=S_1(A\bmod k)+\lambda$.

For the nonsplit extension by the unit in the primitive lift test, `primitive_line` requires $A>2$, $\lambda\ge1$ and

$$
 E+k/4-A^2/(4k)<S_2(\operatorname{fold}_{2k}(A+k)).
$$

This excludes a semistable rank-two middle term under the input bounds. A positive quotient degree $c<A/2$ in a destabilizing filtration must satisfy

$$
 S_1(c\bmod k)+S_1((A-c)\bmod k)+c(A-c)/k\le E .
$$

Keep the new case only if the entire feasible list consists of $c=1$ with equality. This allows a ground line quotient and exhausts the loss. The additional hypothesis is that lifting along its ideal removes the obstruction away from point defects, and that the resulting presentation, or its dual, contributes with the assigned signed weight also over the defects. It is used only on rows with `line_lift=1`. A numerical bound on a quotient does not establish this local assertion.

## Additional degree-28 reduction on X5

At degree 28 the lowest genus minus one needed for losses 23–25 is 65, above the quadric threshold 64. With cutoff 11 the [height calculation](projection_height.py) gives split bounds 59 and 46 for minimal degrees four and five. The [commuting-action test](COMMUTING.md) excludes two quartic profiles. The reverse test uses the improved ideal bound. Summing flags through residual 11 reproduces the cutoff-nine series and fixes all [three curve values](../../../data/X5/modular/line_axes_height.csv). Each agrees with the separate GV series. This removes three curve coordinates. The [16 affected earlier polynomials](../../../data/X5/modular/combined_replaced.csv) are expanded once in `combined_extra_terms.csv` instead of using the original terms. The raw tables remain available.

## Reproduction

Run from `code/python/msw_modular` with the earlier tables in place.

```sh
python -B line_axes.py --gv
python -B combined.py --without-third-equal --without-quotients --without-graph-mark --without-further-axes --without-two-points --without-two-curve --gv --verify
python -B combined.py --without-third-equal --without-quotients --without-graph-mark --without-further-axes --without-two-points --without-two-curve --gv --verify --without-line --dest earlier
```

For each threefold `line_axes_sectors.csv` gives the intervals and first failed test. `line_axes_tests.csv` gives the accepted signatures. The paired files `line_axes[_gv]_pairs.csv` give both additional costs and signed widths. The polar files distinguish previous endpoints (`check`), numbers and unevaluated polynomials. The corresponding `_terms.csv` files include the full polynomial of each unresolved row. All rank counts use the combined tables, excluding the duplicate checks.
