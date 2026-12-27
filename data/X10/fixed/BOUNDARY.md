# Earlier degree-26 reduction with the previous middle sector

This note preserves the calculation before revising the middle sector. The [current calculation](CLOSURE.md) gives numerical values for every rank-four pole under the updated assumptions.

[Results](RESULTS.md) · [Method and assumptions](METHOD.md) · [Earlier formulas](refined_rank4.csv) · [First reduction](constrained_rank4.csv) · [Case notes and code](../../../code/python/x10_fixed/calculation.zip)

The fixed-geometric calculation supplies 19 of the 26 rank-four polar values. Including GV terms gives 22. The four unfilled positions in the second branch satisfy a modular equation and, conditionally, two distinct degree-26 equations. The first two relations leave two independent integers. The additional marked count restricts them to a single integer.

## Fixed degree counts

At curve degree $D$ and loss $v$, the lowest required genus is $1+D(D+1)/2-v$. For a rank-four target in representative $d$ write $L$ for the lower-rank contribution, $S$ for already-solved terms of the same rank, $W$ for the fixed incidence count, $k$ for the diagonal and $c$ for the proper cover. In the exported sign convention

$$
\rho=\frac{L-S-W}{k},\qquad
\bar\Omega=(-1)^{d+1}\rho,\qquad \Omega=\bar\Omega-c.
$$

The solve tables give each term, including earlier controls. The following nonempty incidence counts enter near the endpoint.

| Curve degree | Losses | Fixed counts in increasing loss | Sector |
|---:|---|---|---:|
| [23](pencil_23_solve.csv) | 168–170 | 4,536 · −3,116,124 · 1,199,386,474 | 1 |
| [24](pencil_24_solve.csv) | 184–187 | 1,395 · −902,010 · 377,905,865 · −110,323,634,574 | 0 |
| [25](pencil_25_solve.csv) | 200–204 | 595 · −332,928 · 92,296,080 · −16,899,552,480 · 2,298,769,706,877 | 1 |
| [26](pencil_26_solve.csv) | 220–222 | 3,348 · −2,171,724 · 913,969,108 | 2 |

The neutral degree-24 equation gives $\Omega_{4,0}[7]=339491525883004$. The degree-25 calculation gives the charged values $154401569088,-11606494508816,-944242946982128$ at grades 5, 6 and 7. The [degree-23 cross-check](pencil_23_25.csv) agrees through grade 6. Those calculations share lower data. Their agreement does not establish the weights of all exceptional strata. At grade 5 [the terminal calculation](ENDPOINT.md) gives the same $154401569088$. It accounts for the difference of $523474$ relative to the [earlier geometric calculation](extended_changes.csv).

## Carrying the genus-131 uncertainty

Let $X=\Omega_{4,2}[6]$ and $Y=\Omega_{4,2}[7]$. Integration reaches genus 130. The next degree-26 [boundary](degree26_boundary_affine.csv) depends on $X$ with slope $-48$. At degree 26 a degree-26 connected term can enter the exponential only linearly. Carrying the boundary through the logarithmic derivative and using the genus-130 equation gives

$$
12480X+47Y=-983275511095444505.
$$

The calculations at $X=0,1$ in [the solve table](pencil_26_solve.csv) extract the constant and slope. Neither trial value is an admissible physical solution. The [integrality constraint](pencil_26_constraint.csv) is $X\equiv31\bmod47$.

Let $A=\Omega_{4,0}[8]$ and $Z=\Omega_{4,1}[8]$. The modular relation, with the lower ranks and covers already substituted, is

$$
2A+Z+16X-4Y=-215998260217575856.
$$

At this stage the modular equation and the first degree-26 equation give the following two-parameter lattice.

| Coordinate | Primitive value |
|---|---:|
| $A$ | $A$ |
| $Z$ | $-299681282438498172-2A-50672t$ |
| $X$ | $31+47t$ |
| $Y$ | $-20920755555230455-12480t$ |

The input names are **Omega_4_0_8** and **t_4_2_6**. Both are unrestricted integers at this stage. The second parameter enters 1,008 of the 2,275 primitive formulas through grade 64. Its effect on products is represented in the integral binomial basis. Grade 64 truncates the series display and imposes no condition on the unknown poles.

## One more loss with a marked kernel

At degree 26 and loss 223 the lowest genus is 129. Use the ordinary rank-one count at width $153/20$, with the same ordered flags as at $38/5$. This calculation assumes the classification of the marked pencil and the correction for singular maps given in degree26-next.md in the [source archive](../../../code/python/x10_fixed/calculation.zip). It also uses a modular coefficient at rank four beyond the polar range.

The marked kernel has ordinary Euler number $231486-2014=229472$. Its arrow pairing is 63. The double-ideal contribution from the other support is 10692. The [fixed count](degree26_next_count.csv) is therefore $W=14467428$. The [support test](degree26_next_support.csv) and [six substitutions](degree26_next_tests.csv) can be checked separately. Before imposing this count the flag polynomial is

$$
W=-125775203997146301028-1012A+39238648t .
$$

The [second equation](degree26_next_constraint.csv) becomes $253A-9809662t=-31443800999290192114$. It follows that $t=17+253s$. All integer solutions of the three equations are parametrized by the input **s_4_2_6**.

| Coordinate | Primitive value |
|---|---:|
| $A$ | $-124283798415507620+9809662s$ |
| $Z$ | $-51113685608344356-32439340s$ |
| $X$ | $830+11891s$ |
| $Y$ | $-20920755555442615-3157440s$ |

The new integer occurs in 1,009 primitive expressions through grade 64. The [reader](../../../code/python/x10_fixed/REPRODUCE.md) uses the second reduction in branch gv. Branch gv130 gives the preceding stage. These equations reduce the number of inputs while leaving all four values numerically open. The arithmetic substitutions check consistency of the algebra. The geometric origin and signed weighting of the counts are separate assumptions.

The [higher-loss diagnostic](FRONTIER.md) records the unsuccessful trial pair and the next congruence test. Additional numerical progress requires independent geometric incidence information or curve data that do not reuse the same unknown boundary. A new period run supplied with a trial value of $X$ cannot determine $X$ by returning that boundary.
