# Charged polar coefficients from hyperplane restrictions

[Combined spectra](COMBINED.md) · [Two orientations](DUAL.md) · [Auxiliary tests](dual_tests.py) · [Calculator](charged.py) · [Additional X5 height tests](CHARGED_HEIGHT.md) · [Projection bounds](COMMUTING.md)

The extra equations use the fixed surface polynomial and the same signed incidence assumptions as the earlier two orientations. They are conditional predictions. The optional GV step evaluates shared curve factors using [the separate series calculation](GV_RECURSION.md). No wall-crossing formula enters either step.

| Threefold | Previous endpoints checked | New equations | New numbers with GV | Equations still symbolic with GV | Distinct factors still needed |
|---|---:|---:|---:|---:|---:|
| [X5](../../../data/X5/modular/charged_gv_polar.csv) | 50 | 165 | 123 | 42 | 29 |
| [X6](../../../data/X6/modular/charged_gv_polar.csv) | 25 | 63 | 60 | 3 | 3 |
| [X8](../../../data/X8/modular/charged_gv_polar.csv) | 14 | 23 | 23 | 0 | 0 |

| Rank | X5 equations / numbers with GV | X6 | X8 |
|---:|---:|---:|---:|
| 6 | 5 / 5 | 0 / 0 | 0 / 0 |
| 7 | 14 / 14 | 4 / 4 | 1 / 1 |
| 8 | 25 / 20 | 13 / 13 | 4 / 4 |
| 9 | 52 / 37 | 19 / 19 | 8 / 8 |
| 10 | 69 / 47 | 27 / 24 | 10 / 10 |

## Necessary slope conditions

Use the [fixed-charge map](../fixed_msw/CALCULATION.md#fixed-charge-map-test) at $\beta=d/(kr)-r/2$. In a full rank-one presentation of twist $a$, let $x,y$ be the degrees of the two ideals, with $y-x=d-kra$. Finite defects leave the slopes unchanged. The total budget after the degree cost bounds the loss of each individual curve. Apply [the residual bound](projection_height.py) separately to each.

Suppose a hyperplane cuts the degree-$x$ curve with residual degree $z$. The restriction of $I_X(a)$ to the integral hyperplane, modulo lower-dimensional torsion, is a pure quotient of slope
$$
 a-\tfrac12-(x-z)/k.
$$
Its kernel is the residual ideal twisted by $a-1$. This follows from the ideal quotient by a local equation of the hyperplane. The degree of the divisorial part on the hyperplane is $x-z$ by additivity. When $a-1>\beta$ the kernel has slope above the cut. We require that every such pure quotient on the positive side have slope strictly above $\beta$. Thus a forced cut with $x-z\ge k(a-1/2-\beta)$ rules out the presentation.

For the reflected side, take the degree-$y$ ideal twisted by $-a$ at slope $-r-\beta$. Use the [reflected quotient hypothesis](BOUNDARY.md#surface-tests-and-negative-twists), including pure quotients across finite defects. The inequality is weak. For $-a-1>-r-\beta$ a forced cut with $y-z> k(-a-1/2+r+\beta)$ is excluded. The strictness difference matters at integral thresholds. These two extra tests apply only to the full auxiliary pairs outside the summation range.

With primitive surface torsion in the positive source, that torsion injects into the surface because the ordinary kernel is torsion free. Its slope is $\delta/k-1/2$ with $\delta=d-k(r-1)+x-y$. Semistability of the target gives
$$
 x-y\le (r-1)(kr-2d)/(2r).
$$
This extends the [neutral inequality](NEUTRAL_FRAMES.md). As before the reverse inequality is needed for a proper image.

We still require the two fixed-polynomial presentations to exhaust the signed integral with the prescribed weights on their overlap, including singular and nonreduced supports, all allowed proper images and equality at a slope boundary. The inequalities alone do not establish those identifications. The equal-axis and proper-image flags in the data track where those assumptions are used.

## Reading and reproducing the result

* `charged_sectors.csv` gives the additional intervals, the former obstruction, the new stopping test and the number of exclusions or retained presentations. `charged_checks.csv` gives the full tests at each last accepted loss. `charged_pairs.csv` lists the ordinary summands.
* `charged_polar.csv` and `charged_terms.csv` store the geometry-only results. Rows labelled `check` recompute the previous endpoint, comparing every polynomial coefficient, and are excluded from the additions. Every new equation has vanishing proper multicover. For the polynomial rows the two constants are the constant terms of the two contributions. The terms file contains the full sum, including its constant.
* `charged_gv_polar.csv` specializes those polynomials. `charged_gv_terms.csv` on X5 and X6 stores the residual equations. For instance X6 still needs $B_{27}(54)$, $B_{28}(55)$ and $B_{28}(56)$. The calculator checks specialization by evaluating the complete two-sided formula a second time. An unknown factor is kept symbolic even if it is the sole missing input.

From this directory with the earlier data installed, run

```sh
python -B charged.py
python -B charged.py --gv
python -B combined.py --gv --verify
```

The second command reads the saved GV-derived curve factors. To rebuild them, follow [the earlier instructions](DUAL.md). Omit both GV options for geometry alone. The final verification recovers both coordinate systems through each rank and checks the substitution against the original free polar indices.
