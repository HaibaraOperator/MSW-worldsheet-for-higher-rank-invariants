# One point on a balanced square

[Geometric poles](square_geo_poles.csv) · [With period data](square_gv_poles.csv) · [Shorter pairs](square_gv_terms.csv) · [Support](square_gv_support.csv) · [Eight tests](square_tests.csv)

The fixed-flag model gives the following primitive indices. None of these positions has a proper cover. The first two entries reproduce earlier small-rank values. The code is marked_square_next.py. The unmarked model is in balanced-square.md in the calculation archive.

| Rank | Degree representative | Grade | Primitive index | Input used here |
|---:|---:|---:|---:|---|
| 2 | 1 | 1 | 1430 | Control |
| 4 | 0 | 3 | 71844108 | Control |
| 6 | 3 | 7 | 2865945728794 | Geometry |
| 8 | 0 | 17 | 7233845517611714336510379380 | Geometry |
| 10 | 5 | 32 | 648486094562942168269267239738919880303218 | GV curves for the earlier pairs |

## The marked presentation

Let $r=2e$, $a=\lfloor e/2\rfloor$, $A=\mathcal O(-a)$ and $B=\mathcal O(-a-e)[1]$. At the last squared radius $e^2/4$ the total character is $2A+2B$ with one unit of Euler loss. The integral support tests for $e=2,3,4,5$ admit only rank-one pairs above this radius. At the last radius $e=3$ admits two extra decompositions, discussed below. The $e=1$ value is used only as a normalization control.

Assume the filled resolutions of the unmarked incidence calculation and the one-point description by a quotient of the positive end. Assume also that reversed singular presentations have the same signed cancellation with earlier flags after marking. These are substantive geometric hypotheses. In particular the calculation has no independent virtual-cycle construction at nonreduced determinants.

Fix $p\in X$ and a one-dimensional quotient of the two-dimensional positive multiplicity space. Write $M=h^0(\mathcal O(e))$. The distinguished row of the matrix must vanish at $p$, so its two entries lie in an $I$-space with $I=M-1$ at an ordinary point. At a base point $I=M$. The marked subspace condition requires the entries of this row to be independent. Otherwise a source line maps into the unmarked target line, giving an unmarked equal-slope subobject with too high a reduced Euler characteristic, or there is a common kernel. The remaining row must be independent modulo the distinguished row to exclude a common cokernel.

Taking the source basis quotient gives a two-plane in that $I$-space. The other row is projective modulo one translation, and contributes $2M-1$. Equivalently, over a field of size $Q$ the row count divided by the change of basis and the target stabilizer is
$$
 \frac{(Q^I-1)(Q^I-Q)(Q^{2M}-Q)}
 {|\mathrm{GL}_2(Q)|\,Q(Q-1)}
 ={I\brack2}_Q[2M-1]_Q.
$$
The Euler limit is $\binom I2(2M-1)$. The code also checks the finite identity at four field sizes. The compact assumption includes the equality of this weighted presentation residue with the signed contribution of the sheaf problem.

The generic decantic has a unique common zero of the three weight-one coordinates. Both remaining coordinates are nonzero there. In degrees 1 and 3 every monomial needs a linear variable. In degrees 2, 4 and 5 a pure power of a remaining coordinate is available. Thus $b_e=1$ for $e=1,3$ and zero otherwise. With $\chi(X)=-288$ the unsigned formula in the Euler convention is
$$
 (2M-1)\left((-288-b_e)\binom{M-1}2+b_e\binom M2\right).
$$
The MSW sign for the displayed rows is minus. In the rank-two control the base point changes 1440 to 1430.

## Extra degree-three flags

At $e=3$ pure groups of degrees one and two at the same ratio can occur between the lines. Their signed weights are 3 and $21/4$. In degree three remove the marked one-line incidence $(-289)\,12+13=-3455$ from $-10313/3$. This leaves $52/3$. Pairing a line with a surface of degree $l$ gives $4l$.

Assume the rational subspace weights for the unordered surface groups at this fixed ratio. Their degree-three contribution is
$$
 12\cdot52/3+12\cdot42+12^3/6=1000 .
$$
The first summand comes from a single degree-three group, the second from degrees one and two and the third from three degree-one groups. The last pairing with the other line is $13+12=25$. In particular this term changes the rank-six answer by $-25000$. This part is sensitive to both marked incidence and repeated-group assumptions.

## Test using a single negative line

The positive factor $2A+B$ also appears independently in the open ordinary series at degree $e^2$ and width $3e/2$. The unmarked flag count is $\binom M2$. With the mark the row argument gives $(-288-b_e)(M-1)^2+b_eM(M-1)$ before the extra cubic flags. At $e=3$ the value $-41460+1000=-40460$ checks that correction. All eight entries for $e=2,3,4,5$ agree with the corresponding ordinary series evaluated using period data. These tests do not directly determine the two-by-two indices.
