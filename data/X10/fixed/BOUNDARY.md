# Four rank-four poles and two independent integers

[Results](RESULTS.md) · [Method and assumptions](METHOD.md) · [Integral formulas](constrained_rank4.csv) · [Case notes and code](../../../code/python/x10_fixed/calculation.zip)

The fixed-geometric calculation supplies 19 of the 26 rank-four polar values. Including GV terms gives 22. The four unfilled positions in the second branch satisfy a modular equation and a distinct degree-26 equation. Together these restrict the four primitive indices to an affine lattice of rank two.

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

The neutral degree-24 equation gives $\Omega_{4,0}[7]=339491525883004$. The degree-25 calculation gives the charged values $154401569088,-11606494508816,-944242946982128$ at grades 5, 6 and 7. The [degree-23 cross-check](pencil_23_25.csv) agrees through grade 6. Those calculations share lower data. Their agreement does not establish the weights of all exceptional strata. At grade 5 the geometric calculation gave $154401045614$, a difference of $523474$ that is retained in the [comparison](extended_changes.csv).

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

Solving over the integers gives the complete residual family under the stated assumptions.

| Coordinate | Primitive value |
|---|---:|
| $A$ | $A$ |
| $Z$ | $-299681282438498172-2A-50672t$ |
| $X$ | $31+47t$ |
| $Y$ | $-20920755555230455-12480t$ |

The input names are **Omega_4_0_8** and **t_4_2_6**. Both are unrestricted integers at this stage. The second parameter enters 1,008 of the 2,275 primitive formulas through grade 64. Its effect on products is represented in the integral binomial basis. Grade 64 truncates the series display and imposes no condition on the unknown poles.

Additional numerical progress requires independent geometric incidence information or curve data that do not reuse the same unknown boundary. A new period run supplied with a trial value of $X$ cannot determine $X$ by returning that boundary.
