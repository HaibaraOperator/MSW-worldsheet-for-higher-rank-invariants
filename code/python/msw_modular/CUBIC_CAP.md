# Two boundary calculations for a first cubic

[Polar tables](COMBINED.md) · [Support tests](cubic_cap_height.py) · [Weights](cubic_cap.py) · [Polynomial checks](cubic_check.py) · [Optional GV recursion](gv_upper.py)

These are **conditional fixed-polynomial equations**. We retain the signed incidence, saturation and restoration assumptions of [the short quadric calculation](QUADRIC_CUTS.md). The extra hypotheses here concern two pencils at degree $9k$ and the treatment of a Pfaffian family on the quintic. The tables keep both branches separate. The first branch uses geometry alone. The second uses the GV exponential and omits archive entries marked `wall`. Neither branch uses the wall-crossing inversion.

| Model | Geometric curve equations | With GV | Support tests | Changes to polar equations |
|---|---|---|---|---|
| X5 | [3 used](../../../data/X5/modular/cubic_cap.csv) | [2 new numbers](../../../data/X5/modular/cubic_cap_gv.csv) | [5 trials](../../../data/X5/modular/cubic_cap_height.csv) | [356 geometric polynomials, 48 new numbers and 130 polynomials with GV](../../../data/X5/modular/cubic_cap_changes.csv) |
| X6 | [3 used](../../../data/X6/modular/cubic_cap.csv) | [1 new number](../../../data/X6/modular/cubic_cap_gv.csv) | [3 trials](../../../data/X6/modular/cubic_cap_height.csv) | [140 geometric polynomials and 3 new numbers with GV](../../../data/X6/modular/cubic_cap_changes.csv) |
| X8 | [2 used](../../../data/X8/modular/cubic_cap.csv) | [Checks](../../../data/X8/modular/cubic_cap_gv.csv) | [2 trials](../../../data/X8/modular/cubic_cap_height.csv) | [50 geometric polynomials](../../../data/X8/modular/cubic_cap_changes.csv) |

The seven comparisons with previous series agree on [X5](../../../data/X5/modular/cubic_cap_checks.csv), [X6](../../../data/X6/modular/cubic_cap_checks.csv) and [X8](../../../data/X8/modular/cubic_cap_checks.csv). Two X5 trials at degrees 32 and 33 have a surviving quartic profile in this calculation. They are comparisons here. The [whole-prefix test](PREFIX_CUTS.md) subsequently closes both cases. The checks can share earlier inputs, and X8 was used to investigate the boundary. No comparison supplies a fitted weight.

## Reduction to the first cubic

Put $k=H^3$, $P_n=P(k,n)$, $m_a=\chi(\mathcal O_X(a))$, $s=m_1$ and $v=p_a(C)-1$. The loss is
$$
 i=P_n-v=P_n-3n/2-n^2/(6k)+E_3(n).
$$
As before, count the [hyperplane flags](BOUNDARY.md#hyperplane-flags-at-fixed-curve-polynomial) through $e=\lfloor(n-k-1)/2\rfloor$, then the [short quadric residuals and ordered flags](QUADRIC_CUTS.md). On their complement use the same tests for first equations of degrees 4 through 10 and the Hilbert tail. Write $q$ for the first unexcluded quadric residual and $D=I_{C/S}^\vee$ on a minimal surface $S$. Two additional quintic exclusions are used.

* At degree 34 the possible first quartic with an initial plane term of rank seven and degree zero has growth beginning $(7,2,3)$ in every [admissible list](../../../data/X5/modular/cubic_cap_layers.csv). The [commuting-coordinate argument](COMMUTING.md#commutativity-in-degree-34) gives an invariant subspace of rank six, impossible since pure submodules have plane rank divisible by five.
* At degree 45 the first quintic admits no full section of $D(-1)$. Indeed the required residual characteristic is 40 in the genus-minus-one convention and the upper bound is 37. The only [remaining proper saturation](../../../data/X5/modular/cubic_cap_sections.csv) has divisor degree four and gain five. By the [unit test](QUADRIC_CUTS.md#extra-section-bounds-on-the-quintic) in twist one its contribution to $h^0(D)$ is at most five. The complementary primitive quotient has degree zero after twisting by one and contributes at most one. With no section of $D(-1)$ the earlier no-section test already excludes the profiles. In the remaining case the two [projection lists](../../../data/X5/modular/cubic_cap_prefix.csv) have zero slack. The nonnegative prefix gives at least ten sections of $D$, exceeding six.

The [unstable split test](near_quadric.py) for the first cubic considers a kernel of surface degree $b=1,2$ and curve degree $0<x<bn/3-kb(3-b)/2$. A quadric quotient or the composition of two planes excludes $x<q$. For a plane quotient impose the further plane cutoff $q-1$ on the kernel. The surviving possibilities are recorded on [X5](../../../data/X5/modular/cubic_cap_splits.csv), [X6](../../../data/X6/modular/cubic_cap_splits.csv) and [X8](../../../data/X8/modular/cubic_cap_splits.csv).

## Degree $6k+u$ with $0<u<k$

All unstable splits are excluded. At equality the [filtered projection and lift](../fixed_msw/CALCULATION.md#filtered-projection-for-small-ranks) applied to $D(-2)$ yield a section at the first grade of charge $u$. The proper-image slope bound is negative. The full section identifies $I_{C/S}$ with $I_{U/S}(-2)$ for a degree-$u$ curve $U$ with genus minus one $P_u$. When $2P_j<j$ for $1\le j\le u$, the unit test makes every map $I_{U/S}\to\mathcal O_S(2)$ a quadric. This gives a previously counted short residual of degree at most $u<q$.

### The exceptional degree 34 on X5

Use the maximal-curve classification in degree four on a general quintic. The plane quartic $U$ is residual to a line $L$. Its plane has equations $\ell_1,\ell_2$, and $L$ has independent linear equations $\ell=(\ell_1,\ell_2,\ell_3)$. Write the quintic equation as $F=\ell\cdot A$ with quartics $A_i$. The cubic containing $U$ contains its plane and can be written $\ell_1 Q_2-\ell_2 Q_1$.

The quotient of $\operatorname{Hom}_S(I_{U/S},\mathcal O_S(2))$ by quadrics has dimension one. Indeed the residual duality term is $H^0(\omega_U(-1))=H^0(\mathcal O_U)$ and $H^1(\mathcal O_S(2))=0$. For an extra map, after rescaling, the images of $\ell_1,\ell_2,A_3$ are
$$
 \ell_1 Q_3-\ell_3 Q_1,\quad
 \ell_2 Q_3-\ell_3 Q_2,\quad \rho=Q\cdot A.
$$
The freedom in $Q_3$ adds arbitrary quadrics to the map. The identities $\ell_i\rho-Q_iF=(A\times(\ell\times Q))_i$ give the relations. A map given by a quadric would force the cubic minors to have a common factor. For a pure curve in this case the net $f=\ell\times Q$ has no common divisor on $X$, since $\rho$ vanishes with $f$ outside $L$.

Conversely the ideal $(f,F,\rho)$ is generated by the five submaximal Pfaffians of the alternating matrix with top rows $(0,0,\ell^t)$ and $(0,0,Q^t)$ and bottom right block the alternating matrix of $A$, up to generator signs. Absence of a common divisor on $X$ gives the expected codimension three. By the [Buchsbaum–Eisenbud resolution, Theorem 4.7 here](https://www.dpmms.cam.ac.uk/~taf1000/papers/genus1pf.pdf#page=9), the generator degrees are $3,3,3,5,6$, the first relations have degrees $7,7,7,5,4$ and the final degree is ten. The curve is pure with Hilbert polynomial $34t-85$. The single linear syzygy recovers $L$ and determines $Q$ up to scaling and addition of $\ell$ times a linear form. Changing the choice of $A$ changes $\rho$ by minors. See [elementary checks](pfaffian_cap.py).

A large plane cut is impossible by intersection with a coprime cubic, since $34-14>15$. A quadric leaving at most four would cut degree at least 30. With a coprime cubic this would give the entire complete intersection of degree 30. Every cubic in the net would then be a multiple of the quadric by a linear form modulo the chosen cubic. The linear syzygy with three independent entries precludes this.

For fixed $L$ the parameter space before deleting common divisors is $\mathbb P(H^0(2)^3/\ell H^0(1))$, of Euler number 40. A common quadric gives $Q=Bc$ modulo $\ell$ for a constant vector $c$, of Euler number $15\cdot3=45$. For a common linear form $h$ alone write $Q=hV$ modulo $\ell$, with $V$ linear modulo constant multiples of $\ell$. These descriptions follow by restricting to the common divisor. The proportionality to $\ell$ extends across its common zero locus there by depth two, also for a reducible or doubled quadric. The projective space of $V$ has Euler number 14. Remove the locus $V=h'c$ with Euler number 15, since it gives a second common factor. A common cubic is incompatible with the syzygy. The open family therefore has Euler number
$$
 40-45-5(14-15)=0.
$$
We count it once per line and assume the same local signed incidence weight across this open family, including singular members. This gives zero net addition. A tangent-space check supporting this use of a constant weight follows below. It does not settle the analytic restoration of discarded presentations.

### First-order check on the exceptional family

Take a line isolated and reduced on the quintic, and a flat embedded deformation of a member of the open family over the dual numbers. The resolution gives $H^1(I_C(t))=0$ for all $t$ in the ambient projective space. Thus the graded ideal pieces and their relations lift, degree by degree. Choose lifts of the three cubics, $F$ itself, and a lift of $\rho$. The degree-four relation lifts to a vector of linear forms $\ell'$ with independent reductions. Koszul exactness presents the deformed cubics as $f'=\ell'\times Q'$.

Lift the three relations of degree seven to $r\rho'-TF\in(f')$ with $r,T$ reducing to $\ell,Q$. The minors $r\times T$ belong to $(f')$, since $F$ is regular modulo $(f')$. Indeed the original determinantal surface is Cohen–Macaulay, has no component contained in $X$, and its two-column resolution lifts. Thus $r\times T=Mf'$ for a constant invertible matrix $M$ reducing to the identity. Multiplying the relations by $M^t$ gives first column proportional to $\ell'$ by the unique linear syzygy. The second column is a unit multiple of $Q'$ plus a linear form times $\ell'$ by the degree-five syzygies of the minors. Redefine $\rho'$ by an invertible scalar and a linear multiple of $F$. We have $\ell'\rho'-Q'F\in(f')$.

Subtract the same identity for $(\ell'\cdot A,Q'\cdot A)$ and take first-order differences $(\delta F,\delta\rho)$. Flatness modulo the minors gives
$$
 \ell\,\delta\rho-Q\,\delta F=Cf.
$$
Cross with $\ell$. The syzygy module of $f$ is generated by $\ell,Q$. Consequently, modulo $(\ell)$, the matrix $\delta F\,I_3$ is an outer product with right factor $Q^t$. It has rank at most one over the function field of $L$. Thus $\delta F$ vanishes on $L$, giving $\delta F=\ell\cdot B$ for quartics $B$. Now $\ell(\delta\rho-Q\cdot B)=0$ modulo the minors. Their Cohen–Macaulay ring has no associated component supported on the line, so $\delta\rho=Q\cdot B$ modulo the minors. The moving line stays in $X$ to first order. Under the reduced-line hypothesis it is fixed. The deformations are therefore accounted for by the projective parameters above.

## Degree $9k$

Here $v=27k$, $i=18k$, $e=4k-1$ and $q=2k$. The only unstable split left is $(b,3-b,x)=(2,1,4k)$. Its two genus bounds are $8k$ and $15k$. Both are attained since $8k+4k+15k=27k$. A further unstable split of the quadric kernel would have residual below $3k/2$, excluded by the cutoff $2k$. The equality case gives a complete intersection of two quadrics by the ground-unit test. Use the restored quadric pencil of the [degree-$4k$ boundary](BOUNDARY.md#hyperplane-flags-at-fixed-curve-polynomial), multiplied by the signed outer plane width $W(9k,4k,0)=s(s+6k)$.

For a semistable first cubic the neutral ground-unit test on $D(-3)$ gives a complete intersection of two cubics. Count its pencil once. **Additional hypothesis.** Both pencil contributions restore their deleted loci with the same signs as the compact pencils, with no additional term on coincident or nonreduced supports after the earlier strata are counted. This concerns the signed multiplicities at the fixed Hilbert polynomial. The support inequalities alone do not establish it.

| Model | Cubic pencil $\binom{m_3}{2}$ | Quadric pencil $s(s+6k)\binom{m_2}{2}$ | Total |
|---|---:|---:|---:|
| X8 | 190 | 2,880 | 3,070 |
| X6 | 276 | 4,840 | 5,116 |
| X5 | 595 | 18,375 | 18,970 |

## Propagation and checks

At this step the GV branch replaces $B_{34}(46)$ on X5 and $B_{27}(54)$ on X6 throughout the earlier [affine series](GV_UPPER.md). The $B_{45}(90)$ equation on X5 lies beyond the available GV degree range and uses only lower-degree residual inputs. The X5 additions by rank are 3 at rank eight, 16 at rank nine and 29 at rank ten. The X6 additions are all in rank ten, degree three, grades 66–68. No earlier numerical index is changed.

| Model | Full series equations | Connected coefficients | Remaining curve inputs in that series | Source counts |
|---|---|---|---|---|
| X5 | [Degrees 34–44](../../../data/X5/modular/gv_cap_terms.csv) | [CSV](../../../data/X5/modular/gv_cap_connected.csv) | [246](../../../data/X5/modular/gv_cap_seeds.csv) | [CSV](../../../data/X5/modular/gv_cap_sources.csv) |
| X6 | [Degrees 27–30](../../../data/X6/modular/gv_cap_terms.csv) | [CSV](../../../data/X6/modular/gv_cap_connected.csv) | [15](../../../data/X6/modular/gv_cap_seeds.csv) | [CSV](../../../data/X6/modular/gv_cap_sources.csv) |

The remaining curve inputs in these longer series need not enter the retained polar positions. After the [mixed cubic](MIXED_CUBIC.md) 81 remain. At this stage only 82 independent curve directions enter the GV polar equations, all on X5. With all those specified, direct MSW inputs are still required at rank three and above.

The logarithmic derivative and the Euler product agree at zero and two nonzero assignments on 9,720 series coefficients for X5 and 5,177 for X6. Substitution into the preceding expressions matches 946 and 337 full curve coefficients and 957 and 267 inferred connected coefficients. The polar check compares the polynomials coefficient by coefficient.

Run in `code/python/msw_modular` with the preceding data in place. Omit `--gv` and the `gv_upper.py` command for the geometric calculation. The last two commands compare against the preceding truncation.

```sh
python -B pfaffian_cap.py
python -B cubic_cap.py --gv
python -B gv_upper.py --cubic-cap
python -B combined.py --gv --verify
python -B combined.py --gv --verify --without-mixed-cubic --without-cubic-cap --dest before
python -B combined.py --gv --verify --without-mixed-cubic --dest after
python -B cubic_check.py --before before --after after
```
