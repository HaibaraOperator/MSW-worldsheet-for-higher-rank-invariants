# What the worldsheet and the fixed geometry determine

[Results](RESULTS.md) · [Rank-four equations](CLOSURE.md) · [Reproduction guide](../../../code/python/x10_fixed/REPRODUCE.md)

## Answer about the 2301 recursion

**GV data alone do not make the recursion in arXiv:2301.08066 a higher-rank MSW solver.** The [closed-string calculation in section 3](https://arxiv.org/pdf/2301.08066#page=16) gives scalar curve data. Equations (4.12) and (4.19) in [section 4.2](https://arxiv.org/pdf/2301.08066#page=28) invert a wall-crossing identity with rank-one D4 factors. The spectral-flow parameter changes the degree and the D0 representative while leaving the D4 rank fixed. Replacing the primitive generator $H$ by $rH$ would discard the smaller effective classes.

The general-charge statement in [section 4.1](https://arxiv.org/pdf/2301.08066#page=26) also uses wall crossing. As a check of scope alone, its strict sufficient inequality on the decantic is

$$
0\le L<\frac r{12}\min\left(\frac{r^2}2-\frac18,r-\frac12\right).
$$

Only [147 of the 970 positions](scope.csv) meet it, including 48 of 336 at rank 10. All 147 are present in the initial ledger. No numerical coefficient in this extension was extracted by applying that theorem.

## What the worldsheet adds

The decomposition specifies which relative flux sectors occur and how to match them under a change of splitting. For a split $a+b=r$, adjunction gives $D=abr$ and intersection genus $1+D/2$. At rank four the splittings $1+3$ and $2+2$ have genera 7 and 9. The marked relative spectra retain information lost in an ordinary scalar index. The continuum and threshold contribution fixes the modular anomaly once the lower-rank traces and completion prescription are given. This determines how the lower ranks enter the nonholomorphic part and which homogeneous changes remain allowed.

A compact junction index still requires a ground-state count with the appropriate support and critical weights. Agreement of the two splitting descriptions cannot supply this count by itself. For instance the allowed integral rank-four deformation with the same lower ranks changes the two charged polar grades 7 and 8 by $1$ and $9$, respectively. No other rank-four pole changes. Its first nonpolar changes in the three representatives are $-94208,-224,2048$. This is a test of the ambiguity before imposing the charged pencil data. See arithmetic.md and worldsheet.md under X10-precise in the [source archive](../../../code/python/x10_fixed/calculation.zip).

## Charges and grades

The decantic has $H^3=1$, $c_2H=34$ and Euler number $-288$. Let $0\le d\le\lfloor r/2\rfloor$, with $\mu=-d\bmod r$. Set

$$
m_r=\frac{r^3+17r}{6},\qquad
u_d=\frac{(r-1)d(r-d)}{2r},\qquad f_d=\lfloor u_d\rfloor,\qquad
L=j+u_d-f_d,\qquad p=j-f_d .
$$

The exponent of $q$ is $L-(r^3+34r)/24$. It must be strictly negative for a polar position. In the table convention $q_1=r^2/2-d$ and $\chi=m_r-rd+d(d+1)/2-p$. The surface Euler bound forces a gap for $p<0$. There are 111 such positions. A free input is a primitive integer $\Omega$. The rational index $\bar\Omega$ adds $\Omega(\gamma/m)/m^2$ for each proper divisor of the full charge $\gamma$. In particular the grade of a cover is determined by the divided charge. Simply dividing the grade gives an incorrect answer.

## Inputs to the two calculations

The geometry branch uses the signed incidence counts, the low-rank geometric series and the anomaly reconstruction. The [file read audit](geometry_inputs_used.csv) records all external data files used in its separate run. The request list contains only coordinates, method and case filenames. The [curve recursion](geometric_recursion.csv) uses ordinary quotients at a fixed choice of stability. Its unit term has coefficient one, so a known value of the total incidence determines the next curve term from lower degrees and losses. The [previous extensions](geometric_additions.csv) keep the initial degree-four seed. The [endpoint calculation](ENDPOINT.md) repeats this step after adding and correcting low-degree geometric terms. The [fixed section hypotheses](SECTIONS.md) include the virtual divisibility assumption for coincident ratios and the point identity on equal factors. The [next width-three count](THIRD.md) and [middle-sector calculation](MIDDLE.md) give the current [curve table](fixedgeo_curves.csv) and [changed poles](fixedgeo_shifts.csv). A missing incidence count ends this recursion in that degree.

The second branch uses the [period data](period130.csv), with 3,406 entries through genus 130 and degree 26. It includes vanishing entries. The high-genus integration uses geometric and lower-rank worldsheet boundary conditions. In particular this is a conditional input with shared lower-rank data. It would be circular to count its boundary equations a second time as independent tests. Put $T(a)=a(a+1)/2$ and use

$$
\log Z=\sum_{a>0,\ g\ge0,\ m\ge1}
\frac{n_{g,a}}{m}Q^{ma}(-1)^{g-1}t^{m(1-g)}(1-t^m)^{2g-2}.
$$

With $Z_a=t^{T(a)}[Q^a]Z$ and $L_a=a t^{T(a)}[Q^a]\log Z$, logarithmic differentiation gives

$$
Z_0=1,\qquad dZ_d=\sum_{a=1}^d t^{a(d-a)} L_a Z_{d-a}.
$$

The signed curve series is $P_d^+=(-1)^d Z_d$. The free-point factor is $p_X=\prod_{l\ge1}(1-t^l)^{288l}$. Identifying the ordinary ideal count $C_d$ with $p_XP_d^+$ is a hypothesis of this branch. Both the recurrence and the independent product expansion are evaluated in exact arithmetic.

## Conditional higher-rank inversion

The extra equations count filtrations of a fixed object by its torsion and its maximal quotient. They use extension spaces, alternating flag sums, Serre duality and equal-slope multiplicities. The calculation does not transform an invariant from one stability condition to another. The identification of the resulting ordinary residue with the rational MSW coefficient is an additional assumption, including in nonpolar lower-rank sectors,

$$
\rho_{r,d,p}=(-1)^{m_r+3+(1-r)d}\bar\Omega_{r,-d}[f_d+p].
$$

The single-object bounds and quotient stratification are detailed in quotient-flags.md, surface-bound.md and inversion.md in the archive. The support bounds use the geometry of the [decantic](https://arxiv.org/abs/2612.41451) and the [tilt inequalities](https://arxiv.org/pdf/2007.00044#page=6). Completeness and the required signed weights on singular strata remain assumptions.

For a suitable curve degree $D$ and rational width $w$, form the fixed incidence total and remove the terms with a single surface of degree $r$. At the chosen losses a single-object upper bound forces the total to vanish. Denote the contribution computable from lower ranks by $B_{D,p}$. The equations become

$$
B_{D,p}=\sum_z\sum_{i+a=p-g_z} C_{z,i}(h_z-a)\rho_{r,d_z,a}.
$$

Here $z$ is the residual curve degree, $d_z$ represents $D-z$ up to sign, $g_z$ is the excitation shift, and $h_z$ is the Euler pairing at zero loss. The [sector data](inversion_sectors.csv) and [same-rank terms](inversion_same.csv) specify these quantities. The [per-position table](inversion.csv) records the multiplier and the support margin. Only $z=i=0$ contributes at the target excitation. Every other term has smaller excitation. This makes the system triangular in $p$, with diagonal magnitude at least 12.

There are [859 equations plus the 111 gaps](inversion_ranks.csv). The largest diagonal block has size 295. The [exact matrix](inversion_matrix.csv) needs residual degrees at most 12, so it can be evaluated now. The [inverse](inversion_inverse.jsonl.gz) acts on $B$, giving rational MSW coefficients with the above sign already included. The [matrix check](../../../code/python/x10_fixed/verify.py) multiplies the published arrays. The source calculation checks both products and the determinant independently.

Numerical evaluation of all right-hand sides is a separate problem. A sufficient pre-cancellation [curve input range](inversion_gv.csv) covers 1,212,297 degree and genus pairs, reaching degree 200 and genus 20,101. This is an upper bound for this construction. Neither minimality nor necessity is asserted. The [partial numerical results](RESULTS.md) use much smaller windows and direct geometric counts where possible. The full right-hand sides remain unknown.
