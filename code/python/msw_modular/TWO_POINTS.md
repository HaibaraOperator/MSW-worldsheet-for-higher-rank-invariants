# Two points on the exceptional pencil

[Generator](two_points.py) · [Incidence data](../../../data/X5/modular/two_points_incidence.csv) · [One point](PENCIL_POINT.md) · [Degree-two frames](TWO_CURVE_FRAMES.md) · [Combined spectra](COMBINED.md)

For $(r,d,j)=(3,1,8)$ on X5 the power is $q^{-401/120}$ and the proper-divisor contribution is zero. This is an additional **conditional prediction**. The local weights and restoration on the excluded loci are assumptions, especially at a split length-two quotient.

| Inputs | Two orientations before corrections | Including the open corrections | Including the proposed restorations |
|---|---:|---:|---:|
| [Geometric constant](../../../data/X5/modular/two_points.csv) | 1,028,397,284,941,605,253,125 | 1,028,397,284,954,239,463,625 | 1,028,397,284,923,889,986,125 |
| [Optional GV](../../../data/X5/modular/two_points_gv.csv) | 3,183,774,849,028,125 | 3,183,787,483,238,625 | 3,183,757,133,761,125 |

Add $2400B_{14}(5)-12B_{14}(6)$ throughout the first row. In the second row the [GV series](GV_RECURSION.md) supplies $-578\,165\,036\,512\,719\,750$ and $-29\,933\,498\,871\,980\,931\,250$ respectively. The [geometric modular family](../../../data/X5/modular/modular_form_r3_two_points.csv) has 25 independent index directions and six curve directions. The [GV family](../../../data/X5/modular/modular_form_r3_two_points_gv.csv) has 25 directions. The calculation uses one Hilbert polynomial at a time with no wall-crossing formula.

## Section loci and matrix contribution

Use the scope of [the two orientations](CUBIC_LIFTS.md#geometric-scope). At loss six the ordinary summands $x=0,\ldots,4$ have costs $0,4,6,6,4$. The complementary curve degree is 14 with cutoff four and signed width $-12$. The program checks the [geometric](../../../data/X5/modular/two_points_incidence_terms.csv) and [GV](../../../data/X5/modular/two_points_gv_incidence_terms.csv) equations against all six preceding grades in the allowed range. This includes the unmarked and one-point corrections. We assume the only excess in the complementary incidence comes from the loss-four pencil with two points, as suggested by the strict dualizing bound on every proper subcurve and the equality on the full curve only at loss four.

Write $F$ for the CM hull, $J=F(1)$ and $G=\mathcal Ext^1_X(J,\mathcal O_X(-1))$. In the absence of a section of $F$ or $G$, just one [projected list](../../../data/X5/modular/two_points_profiles.csv) survives out of 54. The opposite section, forward and reverse commutation, and gap tests remove 46, 3, 3 and 1, respectively. The remaining list is
$$
 (3,-3),(3,-6),(3,-9),(3,-12),(3,-14)
$$
with zero slack. The first two terms give three sections of $J$ and at least three linear relations. The [same square argument](TWO_CURVE_FRAMES.md#the-missing-presentation) leaves a Koszul presentation through the line ideal or a nonzero determinant. The former is included at $x=1$, and at $x=2,3,4$ the costs plus the section gaps exceed six. The quotient of the section image in $J$ has degree one and characteristic $-5$ before twisting by one. The transposed square thus maps onto $\mathcal O_R(2)$ for an isolated line $R$. The kernel is stable by the [degree-one test](FRAMED_THREE.md#stability-and-the-open-locus). An equal-slope subobject of the square loses at least one unit of degree, and the strict gaps already exceed the possible loss for a proper term.

The relation space has nine monomial columns from the three equations of $R$ and two binary syzygies. Its diagonal torus has distinct weights. Of [165 coordinate triples](../../../data/X5/modular/two_points_columns.csv), 72 have nonzero cubic determinant. We use the positive sign of the dimension-24 open subset of $\mathrm{Gr}(3,11)$. The proposed restoration adds the remaining 93 weights per line.

## Two-point pencil

For each of the $N=2875$ rigid lines $M$, use $W=W_M=\ker(\mathcal O_X^3\to I_M(1))$ and $V=H^0(W(2))$ of dimension 14. Let $Y$ be the space of length-two quotients of $W$. The evaluation of $V$ on such a quotient has rank $h=0,1,2$. The incidence $I_j$ of a $j$-plane of sections killed by the quotient has fibre $\mathrm{Gr}(j,14-h)$. The strata have the following Euler numbers.

| Quotient | Rank 0 | Rank 1 | Rank 2 |
|---|---:|---:|---:|
| Distinct points | 1 | −806 | 81,205 |
| Cyclic at one point | 2 | 4 | −1,206 |
| Split at one point | 0 | 2 | −202 |
| Total | 3 | −800 | 79,797 |

Indeed the [one-point exceptional locus](PENCIL_POINT.md) is one quotient at each point of $M$. Linear multiples of the Koszul sections span $V$, so nonzero evaluations at different points are independent. Put $e=e(X)=-200$. The total on distinct points is $4\binom e2$ and rank one has Euler number $2(2e-3)$. A cyclic quotient with fixed support is a tangent direction in a plane, a leading quotient in a projective line and an affine lift. Its rank drops only over the exceptional leading quotient, since ordinary linear forms separate every tangent direction. The local base ideal on the space of one-point quotients is generated by the two equations normal to $M$ and the quotient coordinate. Rank zero therefore requires the direction tangent to $M$ and its unique exceptional lift. Equivalently the cokernel of evaluation is invertible on the line, giving $e(\operatorname{Sym}^2 M)=3$ including distinct points. A split quotient sees both fibre coordinates and loses one precisely on $M$. The sum is $79\,000$, also the second coefficient of the MacMahon product with exponent $2e$.

For the signed comparison assume the dimension signs of $8+j(14-j-2)$, odd for one column and even for two, also on evaluation jumps and at the punctual split. The diagonal sign of the curve factor at loss six is positive. Multiplying the one-column sign by the signed width $-12$ therefore gives $+12$. Replace it by the two-column term. The resulting full correction per rigid line is
$$
 e(I_2)-12e(I_1)=5\,204\,475-12\cdot947\,206
 =-78e(Y)+3=-6\,161\,997.
$$
The last equality follows rank by rank. In particular the split between ranks one and two drops out.

## Separating open and deleted contributions

The deleted columns are $s$ times linear forms for $[s]\in\mathbf P H^0(W(1))=\mathbf P^2$. The zero curve $R_s$ is the residual plane quartic in a plane through $M$. Write $v=e(R_s)$, $a$ for the number of singular points and $u=2v-a$. Assume the usual generic nodal and cuspidal strata of this net, with derivative rank one at each singular point and two at each smooth one. Then $u$ is the Euler integral of that rank. The deleted incidence uses a five-space of multiples in place of $V$.

For distinct supports the rank-zero and rank-one Euler terms are $\binom{e+v}{2}-v$ and $(e+v-1)(e-v)$ by choosing the vanishing one-point quotients and removing equal supports. For a cyclic quotient they are $3e+3v-u$ and $u$. Indeed, off the zero curve there is a unique leading quotient and a unique lift that kill the section for each direction. On the curve, the first derivative must vanish after applying the leading quotient. A direction in its kernel permits both choices in Euler number, and each other direction permits one. For the split quotient the two terms are $v$ and $e-v$. Rank two is the complement.

For clarity, the [quartic calculation](../../../data/X5/modular/two_points_quartic.csv) uses the projective bundle of planes through the fixed line with hyperplane classes $H,h$ from the threefold and parameter plane. The residual divisor has class $4H+h$ in $\mathbf P(\mathcal O^2\oplus\mathcal O(-1))$. The relative first jet has top class $(3H+h)^2(3H+2h)$ by the relative Euler sequence. On the critical curve the degrees of $H,h$ are 78 and 63. Adjunction with $6H+2h$ gives genus 298 and the relative Hessian with $2H+4h$ gives 408 cusps. The genus drop of a plane curve of degree 63 then leaves 1,185 nodes. These give $\int v=-198$, $\int v^2=4536$ and $\int u=198$. This refinement is used only to split the full Euler count into open and deleted pieces.

| Columns | Total | Open | Deleted |
|---|---:|---:|---:|
| One | 947,206 | −78,806 | 1,026,012 |
| Two | 5,204,475 | 3,448,764 | 1,755,711 |

The [signed corrections](../../../data/X5/modular/two_points_signed.csv) are $-17\,715\,741\,375$ from the pencil and $474\,375$ from the matrix. Together they consist of $12\,634\,210\,500$ from the open terms and $-30\,349\,477\,500$ from the proposed signed restoration. We assume the deleted contributions are recovered by the reverse and common incidences with those weights. The Euler calculations by themselves do not establish this. Keeping only the open assumptions leaves the GV answer $3\,183\,787\,483\,238\,625+R$ with $R$ undetermined.

## Reproduction

Run in `code/python/msw_modular` with the earlier files installed.

```sh
python -B two_points.py --gv
python -B read_cubic_lifts.py X5 --mode two_points --check-and-export-form rebuilt/X5
python -B read_cubic_lifts.py X5 --mode two_points_gv --check-and-export-form rebuilt/X5
python -B low/check_lifts.py --grade 44
python -B combined.py --without-third-equal --without-further-axes --k 5 --gv --verify
python -B combined.py --without-third-equal --without-further-axes --k 5 --gv --verify --without-two-points --dest earlier
```

Use `two_curve` and `two_curve_gv` for the preceding families. The rank-three readers check all 8,008 positions through grade 1,000. The modular solver also checks each of the six shared curve directions separately.
