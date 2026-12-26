# Conditional rank-three inputs from sections in two orientations

[Later geometric resolution of both curve variables](DUAL.md#two-rank-three-curve-inputs) · [Next degree-one candidates on X6 and X8](FRAMED_THREE.md)

[Program](cubic_lifts.py) · [Series reader](read_cubic_lifts.py) · [Independent modular solve](low/check_lifts.py) · [Original conventions](low/README.md) · [Geometric inputs](BOUNDARY.md) · [Optional GV inputs](GV_RECURSION.md)

These are research predictions under the additional geometric hypotheses below. They leave the earlier data unchanged. The new section tests, the projective weights and the modular fit play different roles. Only the last step follows from a specified polar vector and the chosen modular completion alone.

| Model | $d$ | $j$ | Exponent | Geometry with stored signs | Optional GV curve factors |
|---|---:|---:|---:|---:|---:|
| X5 | 1 | 6 | $-641/120$ | 4,189,585,774,750 | 4,189,585,774,750 |
| X5 | 2 | 7 | $-569/120$ | 21,085,700,791,250 | 20,104,211,226,250 |
| X5 | 3 | 7 | $-163/40$ | $14B_{12}(3)-24\,203\,116\,775\,048\,500$ | 164,552,275,834,000 |
| X5 | 4 | 7 | $-521/120$ | −22,203,816,169,750 | −22,203,816,169,750 |
| X5 | 5 | 7 | $-109/24$ | 1,588,660,233,225 | 1,588,660,233,225 |
| X6 | 1 | 5 | $-221/72$ | $10B_8(3)-107\,485\,001\,240\,760$ | 170,115,579,000 |

All six have zero cover. In the X5 degree-two row the [alternative fibre convention](SUPPORT_SIGN.md) gives 20,104,211,226,250 using geometry alone. The difference is $14\cdot70\,106\,397\,500$ from the sign of $B_{13}(3)$. Keep the two versions separate pending review. The degree-five row also assumes the [degree-ten calculation](QUINTIC_TEN.md). The two symbolic inputs are already curve coordinates in the independent calculation through rank ten. They first occurred there at rank six on X5 and rank seven on X6.

| Model | Before | Fixed geometry | Alternative sign | With GV | Fully numerical after GV |
|---|---:|---|---|---|---:|
| X5 | 37 | [33 directions](../../../data/X5/modular/modular_form_r3_fixed.csv) · [Rows](../../../data/X5/modular/cubic_fixed.csv) | [33](../../../data/X5/modular/modular_form_r3_fibre.csv) · [Rows](../../../data/X5/modular/cubic_fibre.csv) | [32](../../../data/X5/modular/modular_form_r3_gv.csv) · [Rows](../../../data/X5/modular/cubic_gv.csv) | 63/96 |
| X6 | 13 | [13 directions](../../../data/X6/modular/modular_form_r3_fixed.csv) · [Row](../../../data/X6/modular/cubic_fixed.csv) | — | [12](../../../data/X6/modular/modular_form_r3_gv.csv) · [Row](../../../data/X6/modular/cubic_gv.csv) | 31/44 |
| X8 | 10 | [10 directions](../../../data/X8/modular/modular_form_r3_fixed.csv) | — | unchanged | 21/32 |

The last column counts numerical polar positions including zeros. There is one further dependent position in each model. The directions include any free curve variable at this rank. X8 retains its previous [two-mark specialization](CUBIC_TWO.md). Each expression gives the exact **family** at all orders with the same $A_3$ term as in the low-rank construction. In particular the constant in the dependent row has no independent physical meaning.

## Geometric scope

Take a generic smooth hypersurface, the projection hypotheses of the [fixed calculation](../fixed_msw/CALCULATION.md#filtered-projection-for-small-ranks) and its Chern bounds. Write $F$ for the CM hull and $G=F^\vee(1)$ for its twisted surface dual. As in [the sextic example](SEXTIC_SIX.md) we assume the following.

* The full and proper images in the two orientations exhaust the signed count, with the residual pole construction on singular and multiple components. A proper section on the complementary side has image degree two and saturation gain at most $\lfloor(3k-2d)/3\rfloor$. The slope bound excludes smaller degree. Lifts, finite modifications and jumps of evaluation carry the local critical weights of [the incidence calculation](INCIDENCE.md). We require the same signed cancellation after removing common zero-determinant presentations at each fixed polynomial.
* In particular the part common to both descriptions is the residual hyperplane sum specified below, including its point corrections. The equality of the weighted integrals on proper images, nonreduced loci and colliding defects is an extra hypothesis. The finite tests do **not** establish it. For the exceptional quintic pencil the reverse axis and its sign must be counted as described below.
* The GV option replaces the indicated curve factors by the output of the [positive-degree recursion](GV_RECURSION.md). The same local hypotheses are required. No jump between stability conditions or tabulated PT or MSW value is used to perform these substitutions.

## Forcing a section

The [X5 profiles](../../../data/X5/modular/cubic_lift_profiles.csv) and [X6 profiles](../../../data/X6/modular/cubic_lift_profiles.csv) use the [plane filtration](../fixed_msw/projection.py) assuming $H^0(F)=0$. Each fraction in `slopes` is degree over rank before reduction. Of 112 lists on X5, 91 force a dual section by the ordinary Euler test, 10 are eliminated by the following gap test, 8 by the evaluation kernel and 3 by the linear relations. All three X6 lists force a dual section.

**Gap test.** Suppose also $H^0(G)=0$. In the indicated X5 lists the first plane term of $G$ is a slope-zero rank-two bundle $A$ with trivial determinant. The saturated first term is locally free since the ambient plane bundle has torsion-free quotient. Thus $A^\vee\simeq A$, and both have no sections. Riemann–Roch costs at least two units of the total allowance of at most three. The next term has slope $-1$. After twisting to slope zero its second Chern class is at most one. Every stable factor of this normalized term has rank one, since a slope-zero stable factor of rank at least two has vanishing zeroth and second cohomology and hence second Chern class at least its rank. Therefore it admits no maps from $A$. Both omitted linear coordinates preserve the first term by the slope gaps. That would give a degree-two plane projection rank for a subsheaf on the threefold, impossible since such ranks are multiples of five.

**Kernel test.** Subtract the allowance spent on $H^0(G)=0$ before using the Euler lower estimate for $F(1)$. The positive prefixes in these opposite estimates are disjoint. On X5 use four independent sections for degrees 1–4, or five at degree 5. The [Chern calculation](../fixed_msw/two_end.py) checks each decreasing negative slope decomposition. We use the linear Plücker and opposite-ideal arguments of [the earlier kernel test](../fixed_msw/CALCULATION.md#forcing-a-section) at these costs. The bound on a primitive section image in $F(1)$ is now degree at most $\lfloor d/3\rfloor\le1$, so a constant span of dimension two is still excluded. The full degree-one ideal either gives a section after taking the hyperplane in the other orientation or fails the loss bound. The program tests the proper-image and lift alternatives too.

**Three exceptional lists at degrees 2 and 3.** If there are only three sections of $F(1)$, the first projected term $E$ after twisting has rank four, slope zero and $c_2\le1$. All later slopes are negative. Riemann–Roch forces $c_2=1$. The three independent sections generate a saturated copy of $\mathcal O^3$ in $E$. Indeed its saturation is generically generated with nonpositive determinant. An independent maximal subset then gives a trivial reflexive hull, so the generic rank is three and the generated bundle is already saturated. Its quotient is $I_p$ for a point of the plane. Some nonzero section $s$ vanishes in $E|_p$.

The next term is $\mathcal O(-1)^3$. The first block and the dual no-section condition use up the allowance, so this next block is slope semistable with zero discriminant. Multiplication by either extra linear variable sends $s$ into the second prefix twisted by one. Projection onto the next block gives a constant vanishing at $p$, hence zero. Since the second prefix is locally split over the first, the product vanishes in $E(1)|_p$. Its image in $H^0(I_p(1))$ is zero because evaluation into the fibre $I_p(1)\otimes k(p)$ is injective. Both products are thus plane-linear combinations of the three sections.

Let $S=H^0(F(1))$, $W=H^0(\mathcal O_X(1))$ and $R\subset S\otimes W$ be the linear relations. For a general three-space $V\subset W$ the projection of $R$ contains $s\otimes(W/V)$, with $s$ possibly depending on $V$. If $R$ had dimension two, every tensor in it would have rank at most one, since a fixed tensor of higher rank still has rank at least two after a general projection to $W/V$. The common first factor would give a section killed by two independent forms, violating purity.

If some triple of relations has nonzero determinant, the evaluation kernel equals $\mathcal O(-1)^3$. Indeed the image degree must be three by the Chern test. The determinant is then a nonzero constant in the determinant line of the kernel, and one can take the reflexive hull. Hence these are all the relations. On a general projection line the matrix is invertible at a general point. Its restricted column span cannot contain $s\otimes(W/V)$, since one of those two independent columns can be chosen to vanish at that point.

For generic rank two take the primitive normal row of the relations. A constant row would give three relations on two sections. Their image degree is at least two by the same test, so two generically independent relations already generate their kernel. A degree-two normal row leaves only two independent columns by the proportionality of all wedges. In degree one the entries must be independent, since two independent entries would give one Koszul relation and at most one independent linear annihilator of the remaining section. The three Koszul columns therefore give an ideal map into $F$ with finite base or a single quintic line, as in [the cubic argument](../fixed_msw/CUBIC.md#the-three-linear-relations). Depth and the line test finish the exclusion. These arguments concern existence of sections, independently of the weights assigned to them.

## Overlap and the exceptional pencil

Write $D=3k-d$, $h=\lceil(3k-2d)/3\rceil-1$ and $U=m_3-3D+P_D$. For the ordinary side use the [two-ideal formula](INCIDENCE.md#test-and-formula) over $0\le x\le h$. The pieces are listed for [X5](../../../data/X5/modular/cubic_pairs.csv) and [X6](../../../data/X6/modular/cubic_pairs.csv). At integral threshold the first equality costs more than the row uses. We assign the following additional contribution except in the pencil case,
$$
 (-1)^{U-1}(U-i)\sum_{l=0}^i p_{i-l}
  \left(B_D(l)-\sum_{x=0}^{h}\mathcal H_{D,x}(l)\right).
$$
Here $\mathcal H$ is the [residual hyperplane summand](BOUNDARY.md#hyperplane-flags-at-fixed-curve-polynomial), $p$ the free point series, and $i$ the loss. A hyperplane leaving residual at most $h$ is unique since $2h<D-k$. If a complementary curve avoids all these cuts, a degree-$b$ subcurve avoids cuts with residual at most $h-D+b$. The program checks the resulting genus upper bound is strictly below $3b/2$ for every possibly problematic subcurve, except for the following degree-14 equality. The strict bound excludes a second independent complementary section using the dualizing sheaf test. It compares all earlier grades in these sectors with the stored numbers.

**X5 at degree 1.** The remaining difference in the above sum is $-14N$, $N=2\,875$. The [nonsplit quartic family](../fixed_msw/QUINTIC_FLAGS.md#the-nonsplit-quartic-term) has a bundle $W_M$ for each line $M$, with $14$ sections in twist two. Here the two columns have the same twist. We assume the residual signed difference is exhausted by the resulting pencils with the reverse axes below. The actual parameter after basis change is a two-plane in $H^0(W_M(2))$. A product of two independent projective choices would overcount this locus.

For a nonzero determinant the resolution is $\mathcal O_X(-2)^2\to W_M\to F$. The lifted inverse image of a possible destabilizer of surface degree $s=1,2$ has rank two, first Chern class $(s-4)H$ and $H\mathrm{ch}_2\ge20-43s/6$. Its slope factors have strictly negative integral first Chern classes by the inclusion in $\mathcal O_X^3$ and $H^0(W_M)=0$. The semistable and split bounds in the program are both strictly smaller. For the sign, the evaluation kernel for $I_M(1)$ is rigid under the usual spherical twist identification with the rigid line ideal. The column space has only degree-zero cohomology by linear generation of $I_M$. The expected smooth pencil dimension is $2(14-2)=24$. We require the corresponding positive weight also for the auxiliary pencils.

A zero determinant forces a common rank-one image. Since $H^0(W_M)=0$, this means two linear multiples of a common section of $W_M(1)$, with $3\binom52=30$ Euler choices. This gives the open count $61=\binom{14}2-30$. For the inverse description, the pencil cuts a plane quintic $C$, and the common section identifies the quotient of $W_M$ by $\mathcal O(-1)$ with the residual quartic ideal $I_R$. The zero-determinant complex is the reverse axis of the $x=4$ pair. Indeed the quotient by $[\mathcal O(-2)^2\to\mathcal O(-1)]$ is $I_R$, and the reverse class comes from $\operatorname{Ext}^1(I_R,\mathcal O(-1))$. This class survives since $H^1(\mathcal O_R(2))=0$. Assuming the stated local weight agreement including intersections, it restores the 30 deleted pencils. The additional term is therefore $91N=261\,625$. The numerical calculation checks this replacement separately.

## Reproduction and scope of the files

```sh
python cubic_lifts.py --dest rebuilt
python cubic_lifts.py --dest rebuilt --gv
python read_cubic_lifts.py X5 --mode fibre --degree 2 --grade 7
python read_cubic_lifts.py X6 --mode gv --grade 1000
python read_cubic_lifts.py X5 --mode fixed --check-and-export-form rebuilt/X5
python low/check_lifts.py
```

The first command reads only geometric inputs. The second uses `gv_factors.csv` for a separate comparison. The reader uses the published files and accepts `fixed` on all three models, `fibre` on X5 and `gv` on X5 or X6. In a `cubic_*.csv` row take `constant + multiplier × curve`, with the second term zero if the curve column is blank. The overlap files treat a missing top factor as a variable with zero constant. The two pencil columns split the exceptional contribution only. The default export of [read_thousand.py](read_thousand.py) is unchanged.

The expression exporter checks the affine directions, powers, cover corrections and polar rows through grade 1,000. The separate solver reconstructs the homogeneous modular coefficients from the specialized polar data. For an unassigned curve it uses two distinct values and checks the whole affine dependence. These tests cannot decide the local weight hypotheses or the contested X5 sign. Higher-rank tables in the earlier basis have not silently substituted these conditions.
