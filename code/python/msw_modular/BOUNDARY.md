# More polar data from surface restrictions

[Guide](README.md) · [Run the tests](boundary.py) · [Read the data](read_boundary.py) · [Earlier counts](COVERAGE.md) · [Presentations](INCIDENCE.md) · [Lifted sections](LIFT.md)

These are **conditional predictions** at one fixed Hilbert polynomial. The calculation extends the earlier optional layers, including [the X6 degree-six input](SEXTIC_SIX.md). It uses no GV or PT spectrum and no formula for a change in stability. The tests establish the numerical implications of the hypotheses below. They do not prove the hypotheses or determine the entire higher-rank spectrum.

| Model | Polar positions | Earlier numerical | Added nonzero | Numerical | Nonzero | Remaining coordinates | By sector |
|---|---:|---:|---:|---:|---:|---:|---|
| [X5](../../../data/X5/modular/boundary_polar.csv) | 15,811 | 4,259 | 103 | 4,362 | 1,390 | [9,886](../../../data/X5/modular/boundary_coordinates.csv) | [Tests](../../../data/X5/modular/boundary_sectors.csv) |
| [X6](../../../data/X6/modular/boundary_polar.csv) | 6,149 | 1,723 | 35 | 1,758 | 674 | [3,858](../../../data/X6/modular/boundary_coordinates.csv) | [Tests](../../../data/X6/modular/boundary_sectors.csv) |
| [X8](../../../data/X8/modular/boundary_polar.csv) | 3,182 | 932 | 62 | 994 | 484 | [2,048](../../../data/X8/modular/boundary_coordinates.csv) | [Tests](../../../data/X8/modular/boundary_sectors.csv) |

Each pair gives the new numerical entries and the independent coordinates first needed at that rank. The other columns of the linked tables give all counts. The independence statement is over the rationals for this system. Integrality can constrain the image of the parameters.

| Rank | [X5](../../../data/X5/modular/boundary_summary.csv) | [X6](../../../data/X6/modular/boundary_summary.csv) | [X8](../../../data/X8/modular/boundary_summary.csv) |
|---:|---:|---:|---:|
| 1 | 0 / 0 | 0 / 0 | 0 / 0 |
| 2 | 0 / 0 | 0 / 0 | 0 / 0 |
| 3 | 0 / 37 | 0 / 13 | 0 / 10 |
| 4 | 4 / 117 | 1 / 53 | 0 / 33 |
| 5 | 28 / 240 | 9 / 104 | 3 / 68 |
| 6 | 14 / 516 | 13 / 215 | 9 / 122 |
| 7 | 3 / 924 | 6 / 365 | 17 / 207 |
| 8 | 4 / 1,583 | 1 / 630 | 17 / 330 |
| 9 | 19 / 2,520 | 1 / 966 | 11 / 517 |
| 10 | 31 / 3,949 | 4 / 1,512 | 5 / 761 |

## Data and reproduction

Run in `code/python/msw_modular` using Python 3.11 or later. The generator and reader use the standard library and the sibling `fixed_msw` modules. Keep assertions enabled.

```sh
python boundary.py --dest output
python read_boundary.py X5 10 --numeric
python read_boundary.py X6 4 --degree 1
python read_boundary.py X8 9 --sample
```

- `boundary_polar.csv` lists each folded polar position once. A numerical zero has the same status as a nonzero number. Empty cells stay open. The integer index is `Omega` and its rational version is `bar_Omega`. The exponent is `q_power`. The `loss` column measures the grade from the geometric threshold.
- An `input` is independent. A `polynomial` has a formula in shared curve coefficients. A `dependent` position follows from the modular constraints and lower ranks. Each `boundary_witness.csv` gives a surviving same-rank input with nonzero effect on that modular pivot.
- `boundary_pairs.csv` gives the full signatures for the extended incidences, including those already shared. `boundary_factors.csv` supplies the known curve coefficients needed to evaluate them. `boundary_coordinates.csv` gives every remaining `u_` or `b_` input. `read_boundary.inputs(src, values, r)` converts a **complete** assignment through rank `r` into the original free modular coordinates. The sample command uses arbitrary test integers.
- `boundary_sectors.csv` reports the first failed test of this particular method. A blank interval has `last_j < start_j`. Other arguments may supply values beyond this interval. The signature counts are cumulative across its accepted grades. `middle` skips the equal-residue orientation. `no_map` and `other_map` indicate insufficient control of the auxiliary filtration. `negative_t_v` records the two unresolved support degrees. `proper`, `kernel`, `support_slope` and `twist` identify a failed lifting or strict-stability check.
- The generator expands two signed assignments through the previously published reader, checks all newly numerical rows by direct convolution and checks the multicover subtraction. For each new shared coordinate the coefficient of `b_d_i` in its first incidence is $(-1)^{V-1}(V-i)\ne0$. Every other active factor has smaller loss. This gives a triangular elimination. A count of substitutions alone would overstate the gain.

## Limits and sign review

We assume the fixed-charge map test, the support thresholds with all equal-slope decompositions, the [rank-zero hypothesis](RANK_ZERO.md) on X6 and X8, and the full `IP` hypotheses in [INCIDENCE.md](INCIDENCE.md). The latter include uniqueness, the local critical charts and cancellation at the same polynomial for singular, common or nonreduced components. We extend those hypotheses to the displayed widths, including the new residual and division constructions. These assumptions are stronger than the tests in the direct tables. No jump in a counting invariant is evaluated.

The new hyperplane calculation agrees with 59 of 60 earlier X5 curve inputs and every tested X6 and X8 input. At degree 17 and loss 3 it gives $4\,351\,425\,496\,412\,500$ in place of $4\,351\,424\,504\,537\,500$. The difference $991\,875\,000$ agrees with the [support-fibre sign](SUPPORT_SIGN.md). The independent test does not reach degree 13 at loss 3. The main convention is preserved throughout for compatibility. The alternative sign on both inputs affects 15 numerical positions and further polynomials.

[The X5 sign changes](../../../data/X5/modular/boundary_fibre_delta.csv) give the alternative minus stored value for the direct positions and the extended incidence equations. Sum `delta_Omega` times the indicated factors, treating an empty factor as one. The file holds the other curve inputs fixed. It covers neither the induced changes of the modular pivots nor the continuation at nonnegative exponents. The sign review remains open.

## Geometric tests

Use the notation of [the fixed calculation](../fixed_msw/CALCULATION.md). Write $k=H^3$, $s=m_1$, $P_n=P(k,n)$, $V=m_r-rd+P_d$ and $i=j-\lfloor rd/2+d^2/(2kr)-P_d\rfloor$. For a degree-$a$ surface sheaf, $E_a(n)$ is the lower energy estimate of [lift.py](lift.py), including integral equal-slope splits. All inequalities below are evaluated exactly.

### Curves meeting a hyperplane in large degree

[The minimal-equation test](minimal_surface.py) bounds $g-1$ for a pure degree-$n$ curve when every linear form has residual degree greater than $e$. A linear equation is then impossible if $e\ge0$. For a first equation of degree $a$ apply the Hilbert bound and test semistability of the surface ideal. In the unstable case the residual pieces of degrees $x,n-x$ on equations of degrees $b,v=a-b$ have
$$
 0<x<bn/a-kbv/2,\qquad g-1\le U_b(x)+vx+U_v(n-x).
$$
We assume minimality on both pieces. At a generic point the rank of multiplication by the linear form on the whole is at most the rank on a piece plus the length of the other piece. Thus the required lower bounds for the residual degrees on the pieces are respectively $e-(n-x)$ and $e-x$. The program checks first equations through degree 10 and uses the Hilbert tail thereafter. It checks the auxiliary genus range through $13k$.

On a semistable piece the first upper bound is $an/2+n^2/(2ka)-E_a(n)$. Write $D_W$ for the surface dual of the ideal of $W$. Minimality gives $H^0(I_{W/S}(a-1))=0$. Riemann–Roch and duality give
$$
 g-1\le (a-1)n-m_{a-1}-s+h^0(D_W(1)).
$$
We use the [weighted plane projection](../fixed_msw/CALCULATION.md#filtered-projection-for-small-ranks) for the last term. A plane bundle of maximal slope $v$ and rank $g$ has at most $g\sum_{i=0}^{\lfloor v\rfloor}(v+1-i)$ sections for $v\ge0$. At each twist restrict the globally generated image to a general line. Its degree is bounded by its rank times the maximal slope and its first cohomology on the line vanishes. Iterate using the kernel of restriction.

Apply this to the semistable pieces of the projection at twist one. For each summation index $i$, take the prefix of slopes at least $i-1$. If its rank and degree are $g,p$, its contribution is at most $p+(2-i)g$. For a generated support of rank $N$ after projection, use
$$
 p\le\min\{gn/(ka),\,N(n/(ka)-(a+3)/2)+M-(N-g)(i-1)\},
$$
where $M$ is the largest total degree of the $g$ generator layers of length $N$. We maximize over the possible sizes independently at each $i$. This weakens the bound safely.

In degrees two through four we also test individual projected profiles near the ceiling. The nonnegative prefix has vanishing second cohomology. Absence of sections costs at least its positive Euler surplus out of the available discriminant slack. A saturated rank-one first piece of the plane bundle is a line bundle. For the dual orientation a full section at residue $0\le u<ka/2$ gives a degree-$u$ curve. If its loss is below the hyperplane gap, the complementary ideal would have a lower equation. The two prefix costs concern disjoint ends of the profile in the tested range.

### Hyperplane flags at fixed curve polynomial

[The flag calculation](surface_flags.py) uses only earlier curve factors and rank-one coefficients. For $d>k+2a$ a hyperplane that leaves residual degree at most $a$ is unique. Two such equations would have a common cut of degree at least $d-2a>k$. Under the incidence hypotheses its residual exact sequence is
$$
 0\longrightarrow I_Z\longrightarrow I_W(1)\longrightarrow T\longrightarrow0 .
$$
Write $x=\deg Z$, $L=s+P_{d-x}-(d-x)$ and $f_x=P_d-P_x-P_{d-x}-x$. The rank-one quotient on the hyperplane has Euler characteristic $L-c$. Denote its rank-one index by $h_1(d-x,c)$ with the residue folded and the grade measured from its first allowed grade. The loss on $Z$ is $i-f_x-c$. Use the signed projective-extension identity from the [local calculation](../fixed_msw/GRAPH_POINT.md#integrating-the-hyperplane-choices) over these pairs, cancelling the two descriptions of a discarded middle object at the same charge. Removing the common free point series gives
$$
 B_d(i)=\sum_{x=0}^{a}\sum_{c=0}^{i-f_x}
 (-1)^{f_x+L-x-1}(L-c-x)\,h_1(d-x,c)B_x(i-f_x-c).
$$
The earlier factors include their original signs. The term files record all summands. See [X5](../../../data/X5/modular/hyperplane_factors.csv), [X6](../../../data/X6/modular/hyperplane_factors.csv) and [X8](../../../data/X8/modular/hyperplane_factors.csv).

Here is the reverse-extension test. For $0\to T\to A\to I_Z\to0$ remove the lower-dimensional torsion of $A|_S$ to get $K$. The removed part injects into $\mathcal O_Z(-1)$ and its quotient there has degree $b\le x$. The genus bound on that quotient gives
$$
 H\operatorname{ch}_2(K)=-d+b,\qquad
 \chi(K)\ge 2s+P_d-d-i-b-P_b.
$$
Compare with $2s+(d-b)^2/(4k)-E_2(d-b)$. If unstable, the maximal piece maps into the unit with degree $-y$ and the minimum quotient receives $T$. Thus $x\le b+y$, $y<(d-b-k)/2$ and
$$
 \chi(K)\le 2s+P_y+P_{d-b-y}-d+b+y .
$$
The test requires that every remaining case have $b+y\le a$. We assume the minimum quotient recovers the discarded forward extension uniquely, including its analytic weight. This uses the strict slope gap and the vanishing of the cross maps required for the local identity. The test of the inequalities does not establish an identification of the analytic germs.

There is a separate boundary at $d=4k$, $i=2k$. A semistable minimal quadric at equality is assumed to have the ground ideal $\mathcal O_Q(-2)$. The unmarked curves without a large hyperplane cut are complete intersections from a pencil of quadrics. The open pencil locus has Euler number $\binom{m_2}{2}-s\binom{s}{2}$. We assume that the exceptional reverse extensions with $x=k$ restore the deleted locus with the positive sign. The residual curve is a linear pencil and $T=\mathcal O_S(-2)$. Its Koszul presentation gives the one-dimensional reverse extension with a common linear factor. For $x<k$ the only remaining semistable equality has $b=0$ and would require a ground double surface killed by a single linear equation. The program retains the $x=k$ term $s\binom{s}{2}(s+2k)$ and adds $\binom{m_2}{2}$ once. The classification and local signs at this boundary are additional assumptions.

### Surface tests and negative twists

[The map test](surface_test.py) works at the same centered slope as [the earlier calculation](../fixed_msw/CALCULATION.md#fixed-charge-map-test). For the primitive torsion in the positive part use a rank-one extension $A$ of $I_x$ by the primitive sheaf. Set $D=kr-d+y$ and $H_0=(r-1)(k/2-d/r)$. The preceding restriction on the hyperplane now has $H\operatorname{ch}_2(K)=-D+b$ and $\chi(K)\ge\chi(A)+s-b-P_b$. Both $K$ and its minimum surface quotient are quotients of the positive part. Thus
$$
 b>y-d(r-2)/r,\qquad z+b>H_0+y,\qquad x-b\le z<(D-b-k)/2
$$
where the last two tests apply to an unstable restriction with maximal degree $-z$. Maximize the semistable and unstable bounds for $\chi(K)$ over these choices and compare the resulting $\chi(A)$ with the required total. A primitive image of degree $r-1$ also requires $x-y\ge H_0$.

For the degree-$(r-1)$ image we use the reflected test on the negative quotient $C$, interchanging $x,y$ and replacing $d$ by $kr-d$. The dual is $\mathrm{RHom}(C,\mathcal O_X)[1]\otimes\mathcal O_X(1-r)$. We use the following duality hypothesis. Its degree-zero cohomology has the indicated rank-one extension, the higher error has finite length, and every minimum surface quotient has slope at least the reflected bound. The reason for the weak inequality is that a quotient strictly below the bound would dualize to a positive surface mapping to $C$ after removing a finite defect. We assume this remains valid on the singular supports in the table. The original primitive lift criterion remains available.

An incoming twist $+1$ can be removed by multiplying by a linear equation whose residual degree is $z<H_0$. Missing a hyperplane would contradict the proper-image inequality. In twist $-1$ normalize by tensoring with $\mathcal O_X(1)$. If the torsion and missed degrees are $t,v$, put $c=r-t-v$, $\beta=-r/2+(d+kr)/(kr)$ and $\beta'=-c-\beta$. The two surface torsion budgets have nonnegative deficits $p-x,q-y$, with $q-p=kc(\beta+c/2)$. For the maximum Euler characteristics $A,R$ on the two normalized sides, including $P_x,P_y$, the tested upper bound is
$$
 A+R+m_c-cy+c(k\beta'v-q+y)+kc^2v/2.
$$
We enumerate all degree and deficit splits using the ordinary surface energy inequalities. The primitive restrictions strengthen this bound when $t+v=1$.

For the full negative twist, the large degree is $y=kr+d+x$. A hyperplane leaving degree $z$ gives an untwisted pole of degree at most $z-d$. We assume the usual intersection and dual construction extends across the finite defects. On a hyperplane that is a nonzerodivisor the residual ideal on the hyperplane cut has colength $kr-(y-z)$ and the original poles add at most $x$. If the hyperplane is a component, the part supported on it would have degree gain at least $y-z-x$ and stability requires $y-z-x\le k(r+1)/2+d/r$. The test imposes $z-d<H_0$, which excludes this case. The construction on repeated components, the saturation, and the cancellation of all remaining projective arrows are hypotheses.

Finally the code independently checks every integer $0\le x<H_0$ of affordable cost against the full list. It imposes the strict inequalities of [the incidence formula](INCIDENCE.md#test-and-formula) and evaluates that formula unchanged. No value is assigned on the strength of a failed test.
