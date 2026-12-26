# Degree three at equal widths on X5

[Calculation](third_equal.py) · [Plane lists](../../../data/X5/modular/third_equal_profiles.csv) · [Two orientations](CUBIC_LIFTS.md) · [Coverage](COMBINED.md)

On the quintic, $(r,d,j)=(3,3,8)$ gives $q^{-123/40}$ with no multicover. The prediction is **conditional on the equal-width and signed-incidence hypotheses**. The two cutoffs give an independent arithmetic check of the transfer. They do not determine the local weights on proper or coincident loci.

| Input | Predicted index | Rank-three family |
|---|---:|---|
| [Geometric](../../../data/X5/modular/third_equal.csv) | $13 B_{12}(4)-2\,036\,156\,721\,961\,446\,750$ | [24 indices and 7 curve factors](../../../data/X5/modular/modular_form_r3_third_equal.csv) |
| [With GV](../../../data/X5/modular/third_equal_gv.csv) | −9,631,059,806,144,000 | [24 indices](../../../data/X5/modular/modular_form_r3_third_equal_gv.csv) |

The [optional recursion](GV_RECURSION.md) supplies $B_{12}(4)=155\,886\,589\,396\,561\,750$. Without GV that curve factor was already needed in rank five. The rank-three dimension stays 31 in the geometric calculation and the cumulative dimension drops by one at rank five. No wall-crossing formula enters.

## The remaining plane profile

Use the [section and projection tests](CUBIC_LIFTS.md#forcing-a-section) on a generic smooth quintic. Write $F$ for the CM hull, $J=F(1)$ and $G=\mathcal Ext^1_X(J,\mathcal O_X(-1))$. Of 59 projected lists, 44 fail the opposite no-section test, 11 the forward and two the reverse commutation test, and one the rank-two gap test. If $F$ and $G$ both have no sections, the remaining list is
$$
 (3,-3),(4,-8),(2,-6),(4,-16),(2,-9).
$$
There is no unused allowance for a point defect. Thus $\chi(F)=22$ and $\chi(J)=10$. The initial terms on the plane give three sections of $J$ and at most 13 in the next twist, hence at least two linear relations.

Let $K$ be the kernel of evaluation $\mathcal O_X^3\to J$, with cokernel $Q$. The [Chern inequalities](../fixed_msw/two_end.py) exclude image degrees $s=1,2$ since the corresponding upper bounds $-3/2,2$ are strictly below $3s/2$. Hence the image has full degree. The reflexive kernel is semistable by the [three-generator test](QUINTIC_TWO.md#three-generators). In detail a destabilizing first slope greater than $-1$ would give a constant relation or a rank-two linear Plücker row. Three independent entries yield a section by depth unless the common line lies on the quintic. In the line case the proper-image bound is negative, and the full-image cost plus section gap is $2+3>4$.

The normalized bundle or reflexive sheaf $E=K(1)$ has $c_1=0$, $Hc_2=3-\deg Q$ and two independent sections. They span a saturated trivial pair by semistability, trivial determinant and depth. Its quotient is $I_C$ of degree $3-\deg Q$, without isolated or embedded points. Use the [ideal extension argument](CUBIC_DEGREE_TWO.md#x6).

* In degrees one and two a canonical section on $C$ is impossible by the genus bound on every subcurve. Thus $\operatorname{Ext}^1(I_C,\mathcal O_X)=0$, contradicting reflexivity of a split extension with this ideal.
* In degree three the cokernel $Q$ is finite and the image has characteristic $15+\chi(\mathcal O_C(-1))\ge12$, exceeding 10.
* In degree zero $E$ is trivial and the evaluation image is a linear square. Before twisting by one, the pure curve quotient has degree three and characteristic $22-3(15-5)=-8$. Duality gives a quotient $T$ of the transposed square with degree three and characteristic $8-6=2$. Three sections are independent because the kernel is $G$. Thus $H^1(T)\ne0$. A dual section yields a generically onto map to $\omega_Z$ on a subcurve. Degrees one and two are excluded as before. In degree three the map is injective by purity, yet $\chi(\omega_Z)\le0<2$.

This excludes the final list under the stated hypotheses.

## Moving the boundary term

For loss four, $D=12$ and $H=3$. Ordinary pairs have $y=x+3$ with costs $0,2,2,4$ and widths $22,19,16,13$ at $x=0,1,2,3$. Both proper-support tests become equalities at the last pair. The complementary width is also 13. For $x\le2$ all inequalities are strict. On the complementary side the pole estimates are strict after the large hyperplane cuts are removed, with the same estimates already at cutoff two.

At cutoff two include the equality locus on the complementary side. At cutoff three transfer the full ordinary pair with degrees three and six. The hyperplane sums change by
$$
 155\,886\,586\,224\,498\,000-155\,886\,607\,243\,623\,000
 =-21\,019\,125\,000=B_3(0)B_6(0).
$$
The [calculation before substitution](../../../data/X5/modular/third_equal_checks.csv) checks the coefficient of the unresolved curve and the constant separately. The [GV calculation](../../../data/X5/modular/third_equal_gv_checks.csv) gives the following split.

| Cutoff | Ordinary | Complementary |
|---:|---:|---:|
| 2 | −9,630,827,794,347,750 | −232,011,796,250 |
| 3 | −9,631,101,042,972,750 | 41,236,828,750 |

The transfer to the ordinary side is $-273\,248\,625\,000$. It vanishes at each of the four earlier losses and their original indices are recovered. We require the [equal-axis assumption](DUAL.md) at this polynomial. In particular the proper images and the common degenerate presentations must have the same signed integral in the two charts. Omitting this assumption leaves the earlier rank-three parameter free.

## Checks

Run in `code/python/msw_modular`. The two families also include the earlier [two-point calculation](TWO_POINTS.md). The reader checked all 8,008 coefficients through grade 1,000 in each family. The second solver reconstructs the homogeneous modular coefficients after specialization and varies the curve factors separately.

```sh
python -B third_equal.py --gv
python -B read_cubic_lifts.py X5 --mode third_equal --degree 3 --grade 8
python -B read_cubic_lifts.py X5 --mode third_equal_gv --degree 3 --grade 8
python -B low/check_lifts.py
python -B combined.py --k 5 --gv --verify
python -B combined.py --k 5 --without-third-equal --gv --verify --dest earlier
```
