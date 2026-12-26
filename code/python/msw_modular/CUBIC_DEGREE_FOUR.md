# Degree four on X5 in rank three

[Generator](cubic_degree_four.py) · [Two orientations](CUBIC_LIFTS.md) · [Combined tables](COMBINED.md) · [Modular reader](read_cubic_lifts.py)

At $d=4$, loss $i=4$, grade $j=8$, the additional conditional equation at $q^{-401/120}$ is

$$
 \Omega_{3,4}[8]=\bar\Omega_{3,4}[8]
 =-45\,944\,119\,762\,204\,875-14 B_{11}(4).
$$

There is no cover. The [geometric equation](../../../data/X5/modular/degree_four.csv) introduces the same curve variable that would have appeared at rank five. This reduces the cumulative dimension through rank five by one. The [optional GV value](../../../data/X5/modular/degree_four_gv.csv) is **2,586,035,428,627,125**. All calculations keep the Hilbert polynomial fixed. This prediction requires the signed restoration of proper images and common flags on singular supports, including evaluation jumps, as in [the preceding section tests](CUBIC_LIFTS.md#geometric-scope).

## Absence of a new section-free contribution

The [plane test](../../../data/X5/modular/degree_four_profiles.csv) has 60 lists after imposing the first no-section condition on the CM hull $F$. Of these, 44 force a complementary section by the opposite Euler or line test, and nine are excluded by the [rank-two gap](CUBIC_LIFTS.md#forcing-a-section). Of the remaining seven, five force at least four sections of $F(1)$. The [evaluation test](../fixed_msw/two_end.py) excludes these at $d=i=4$.

The other two lists both start with $(4,-4),(3,-6)$ and have exactly one unused unit. The three-section argument in the same note applies. In detail, after twisting, the first term has $c_1=0$ and must spend that unit on $c_2=1$ to avoid a fourth section. Its three sections leave a point ideal as quotient, and the next term is $\mathcal O(-1)^3$. Thus the multiplication argument forces three independent linear relations and rules out a generically invertible triple. For a span of three sections with image degree one or two, the respective kernel bounds $-3/2,2$ are strictly below $7/6,7/3$. For two sections with image degree one the bound is $-1/2<7/6$. The remaining Koszul alternative fails the line test in the program. This excludes the two lists. A potential finite quotient of a lower-cost hull uses an earlier list, already excluded from the section-free case.

## Fixed contributions

The [ordinary terms](../../../data/X5/modular/degree_four_pairs.csv) have degrees $(0,4),(1,5),(2,6)$, costs $0,1,4$ and widths $21,18,15$. Their sum is $2\,586\,035\,508\,322\,125$. The complementary sector has $D=11$, residual cutoff two and signed width $-14$. The [overlaps](../../../data/X5/modular/degree_four_overlap.csv) cancel at every earlier loss. Here $2\cdot 2 < D-5$, so two different hyperplanes cannot each leave a residual of degree at most two. The strict pole check holds on every subcurve outside that range. At the final loss the residual is
$$
 B_{11}(4)+3\,466\,439\,662\,180\,500 .
$$
The [optional GV specialization](../../../data/X5/modular/degree_four_gv_overlap.csv) makes this $5\,692\,500$, adding $-79\,695\,000$ to the ordinary sum.

Including the [additional degree-two equation](CUBIC_COMMUTING.md), the [extended geometric family](../../../data/X5/modular/modular_form_r3_extended.csv) has 29 free indices and two curve variables. The [GV family](../../../data/X5/modular/modular_form_r3_extended_gv.csv) has 29 free indices. The exporter checks all 8,008 folded positions through grade 1,000, and the independent solver checks the modular expression with the two curve variables varied separately. These are tests of algebraic consistency. They do not prove the local weight assumptions.

```sh
python -B cubic_degree_four.py
python -B cubic_degree_four.py --gv
python -B read_cubic_lifts.py X5 --mode extended_gv --degree 4 --grade 8
python -B low/check_lifts.py
```
