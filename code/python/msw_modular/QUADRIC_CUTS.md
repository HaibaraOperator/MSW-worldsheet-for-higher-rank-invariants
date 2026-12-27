# Short quadric residuals and two successive hyperplane cuts

[Combined polar tables](COMBINED.md) · [Support tests](quadric_cuts_height.py) · [Equations](quadric_cuts.py) · [Series checks](quadric_check.py) · [Changes](quadric_audit.py) · [Further GV relations](GV_UPPER.md)

**These equations are conditional.** They keep the fixed Hilbert polynomial and the [signed incidence assumptions](QUADRIC_LINE.md). They require the additional treatment of short residuals and ordered flags below. We found the missing flag by investigating a discrepancy on X8. The data retain both the earlier count and the correction. No wall-crossing formula enters.

| Model | Geometry | With GV | New curve equations | Revisions | Comparisons with earlier series in these files | Changes to the polar tables |
|---|---|---|---:|---:|---:|---|
| X5 | [46 equations](../../../data/X5/modular/quadric_cuts.csv) | [Values](../../../data/X5/modular/quadric_cuts_gv.csv) | 37 | 9 | 0 | [229 changed rows per branch](../../../data/X5/modular/quadric_cuts_changes.csv) |
| X6 | [13 equations](../../../data/X6/modular/quadric_cuts.csv) | [Values](../../../data/X6/modular/quadric_cuts_gv.csv) | 10 | 1 | 2 | [36 geometric polynomials](../../../data/X6/modular/quadric_cuts_changes.csv) |
| X8 | [6 equations](../../../data/X8/modular/quadric_cuts.csv) | [Values](../../../data/X8/modular/quadric_cuts_gv.csv) | 2 | 0 | 4 | [24 geometric polynomials](../../../data/X8/modular/quadric_cuts_changes.csv) |

The 229 X5 entries in the GV branch include **30 new numerical indices**, 8 revisions and 191 changed polynomials. Of those polynomials, 21 incorporate the additional GV relations. The revision rows in the change log give both values and the signed difference. On X6 and X8 the new geometric equations reduce the number of curve inputs by one each. The corresponding GV-assisted polar indices were already determined.

| Rank | New X5 numbers with GV | Revised X5 positions $(d,j)$ |
|---:|---:|---|
| 8 | 3 | $(3,66)$ |
| 9 | 11 | $(8,82)$ |
| 10 | 16 | $(3,107),(3,108),(5,106),(5,107),(5,108),(13,99)$ |

## Which flags were missing

Set $k=H^3$, $n=\deg C$, $v=P_n-i$ and $e=\lfloor(n-k-1)/2\rfloor$. The [earlier hyperplane count](BOUNDARY.md#hyperplane-flags-at-fixed-curve-polynomial) removes residuals through $e$. On its complement take a quadric leaving degree $x$. The original [rank-two section](QUADRIC_LINE.md#the-signed-extension) uses the quotient of degree parameter $n-x$ and the primitive pair when the two slopes coincide.

An **unequal** pair of primitive quotients can still be present. Put $n=x+w+z$ in residual-first order. The condition for the second cut to be large on its own curve is $w>x+k$. The primitive quotient on the outer plane is the distinguished one when $z>w+k$. The first plane is outside the range already counted when $x+w>e$. Together these give
$$
 \max(x+k+1,e+1-x)\le w\le\lfloor(n-x-k-1)/2\rfloor.
$$
Thus $n>3x+3k$. Equality of the two outer slopes stays with the unordered-pair term. For this ordered stratum assume the signed local extension counts compose, with a single residual factor and the same free point convention through degenerations.

Write $W(N,t,a)$ for the signed coefficient of the hyperplane presentation in degree $N$ with residual $t$ and quotient loss $a$, before multiplying by its residual series. Let $F(N,t)=P_N-P_t-P_{N-t}-t$. For each admissible $(x,w,z)$ add
$$
 \sum_{a+b+l=i-f}W(n,x+w,a)\,W(x+w,x,b)\,B_x(l),
 \qquad f=F(n,x+w)+F(x+w,x).
$$
All losses are nonnegative. In particular $f=P_n-P_x-P_w-P_z-2x-w$. This uses the ordered primitive contribution once, with its actual signed widths. At X8 degree 20, loss 47, the term $(x,w,z)=(1,8,11)$ gives $1\,062\,144\cdot60\cdot29\,504=1\,880\,249\,794\,560$. The independent degree-19 example at loss 41 gives $-191\,185\,920$.

The revision replaces the complete earlier curve equation only where indicated. It affects X5 at $(37,54)$, $(45,86\text{–}89)$, $(47,92\text{–}93)$ and $(49,104\text{–}105)$, and X6 at $(29,61)$. For use in `combined.py` the new file takes precedence over the older `quadric_line` row. The changes involve free coordinates of the original modular family. The separate nine changes to fixed X5 inputs are described in [FIXED_DELTA.md](FIXED_DELTA.md).

## Scope of the short presentation

The [next calculation](CUBIC_CAP.md) treats two cases of equality. Here we stop at the semistable cubic threshold $i=P_n-3n/2-n^2/(6k)+E_3(n)$ or the first unexcluded support, whichever comes first. For the additional rank-two presentation count only $3x+3k<n$ with $f_x=P_n-U_2(n-x)-P_x-2x\le i$, where $U_2$ is the rank-two genus bound. Check every $x$ in that range, since $f_x$ can decrease. Let $t$ be the largest admitted $x$. Require $n-2t>4k$ and $k+2t\le e$. Two quadrics with no common factor cannot cover the required degree. A common plane would leave residual at most $k+2t$ there. The [two-plane exclusions](NEAR_QUADRIC.md) test the remaining possibility in which every quadric leaves degree above $t$. All the hyperplane reverse tests below $f_0$ must pass.

We assume that restoring the unique short presentation and its ordered or equal-slope strata exhausts the remaining signed contribution. The geometric tests exclude a curve without any such short cut under the stated purity and saturation hypotheses. They do not prove that every longer presentation cancels, or that extension counts multiply at singular, coincident or equal-slope supports. The short range is a restriction on the restored presentation. We do not infer vanishing from $f_x>i$ at a smaller value of $x$.

## Extra section bounds on the quintic

Let $S$ have first equation degree $a=4$ or $5$, $D=I_{C/S}^\vee$ and $q$ the first possible degree of the image of a quadric under the assumption that no short quadric exists. Use the [semistable projection](DUAL.md#higher-curve-degrees) and the Cohen–Macaulay hypotheses there.

* For a saturated unit on a divisor of degree $s$ and gain $x$, there are no extra sections in twist $j$ if $2P_u<(s-j)u$ for every $1\le u\le x$. Indeed, a section of the quotient would give an intermediate extension by $\mathcal O_Z(-j)$ of degree $u$ with characteristic at least $m_s-P_u-ju$. The dual ideal bound gives at most $m_s+P_u-su$. The same bound holds after replacing the intermediate sheaf by its double dual. Depth excludes a finite quotient of the unit inside a pure sheaf.
* A full section of $D(-1)$ would give $I_{C/S}\simeq I_{W/S}(-1)$ with $\deg W=n-ka$ and first equation at least $a-1$. If a plane $l$ on $W$ leaves residual $U$ of degree below $q$ satisfying the preceding test at $(s,j)=(a,2)$, then $l I_U\subset I_W$. Composing with $I_W\to\mathcal O_S(1)$ gives a nonzero map $I_U\to\mathcal O_S(2)$ given by a quadric. Its residual on $C$ has degree at most $\deg U$, a contradiction. This strengthens the plane cutoff for $W$ before applying its genus bound.
* For a proper section with image divisor $T$ of degree $s$, put $g=n-ka$ and $z=a-s$. The saturation has gain $0\le x\le s(g/a-kz/2)$. Its quotient has degree parameter $d=g-ksz-x$ and characteristic at least $m_a+v-(a+1)n+ka(a+1)/2-(m_s+P_x-sx)$. Use the primitive bound when $z=1$ and the semistable bound at equality of slopes.
* If $z=1$, multiply the original unit of $D$ by the equation of the complementary plane. The result lies in the saturated image twisted by two. When the unit test at $j=2$ passes, it is a quadric multiple of the chosen section on $T$. Cancelling the plane in its annihilator ideal identifies the restriction of $I_C$ to $T$ with an image contained in that quadric ideal. The quadric cannot vanish along a surface component of $T$, since $C$ is one-dimensional. Hence $C$ contains its intersection with $T$ of degree $2ks$, impossible for $n-2ks<q$.
* When all possible proper images have only the unit section, [the finite-union argument](COMMUTING.md#a-section-bound-in-degrees-38-and-39) bounds $h^0(D(-1))$ by one. In particular $H^0(D(-2))=0$ since a section would yield at least two independent linear multiples.

For degree 36, loss 52, another growth vector occurs in the [plane computation](../../../data/X5/modular/quadric_cuts_layers.csv). Over the function field of the plane its first four layer dimensions are $(2,3,3,4)$. In the associated graded module with two generators and two commuting variables there is one linear relation and one further quadratic relation. Their multiples in degree three have dimension at most four. Hence they have a syzygy, and the two entries of the linear relation have a common linear factor. After changing bases the relations are $u e=0$, $w^2e=0$ in the associated graded, with second generator $f$. In the filtered space write
$$
 ue=Ae+Bf,\qquad w^2e=Ce+Df+Ewe+Guf+Jwf .
$$
Commuting $u$ with $w^2$ in layer two gives $Bw^2 f=Gu^2f+Juwf$. The three vectors are independent, so $B=G=J=0$. Commutation in layer one now gives $D=0$. The span of $e,we$ is invariant of plane rank two, contradicting divisibility by five. The other growth vectors use the earlier [commuting-coordinate test](COMMUTING.md).

## Checks and files

| Model | First untested loss | Coefficients | Ordered flags | Comparison range |
|---|---|---|---|---|
| X5 | [limits](../../../data/X5/modular/quadric_cuts_limits.csv) | [weights](../../../data/X5/modular/quadric_cuts_weights.csv) | [flags](../../../data/X5/modular/quadric_cuts_nested.csv) | [6 rows](../../../data/X5/modular/quadric_check.csv) |
| X6 | [limits](../../../data/X6/modular/quadric_cuts_limits.csv) | [weights](../../../data/X6/modular/quadric_cuts_weights.csv) | [flags](../../../data/X6/modular/quadric_cuts_nested.csv) | [33 rows](../../../data/X6/modular/quadric_check.csv) |
| X8 | [limits](../../../data/X8/modular/quadric_cuts_limits.csv) | [weights](../../../data/X8/modular/quadric_cuts_weights.csv) | [flags](../../../data/X8/modular/quadric_cuts_nested.csv) | [32 rows](../../../data/X8/modular/quadric_check.csv) |

All 71 comparisons agree. Eight entries marked `flag_input` were used to supply missing genera. The other 63 can share lower inputs. At X6 degree 23, loss 37 the ordered term $-83\,539\,620\,864$ gives agreement but the first quartic test remains open. We retain it only as a comparison. The [degree-20 X8 file](../../../data/X8/modular/quadric_check_octic.csv) records the three inferred leading inputs and the subsequent coefficients verified by logarithmic differentiation and an Euler product.

Run these commands in `code/python/msw_modular` with the earlier tables available. The first command can run without `--gv` for the geometry branch. The last two commands reproduce the comparison with the preceding version.

```sh
python -B quadric_cuts.py --gv
python -B quadric_check.py
python -B gv_upper.py
python -B combined.py --gv --verify
python -B combined.py --gv --without-quadric-cuts --dest before
python -B quadric_audit.py --before before
```
