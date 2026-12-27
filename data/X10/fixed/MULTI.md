# Multiple points on a square and the sixth width

[Geometric results](multi_geo_poles.csv) · [With GV](multi_gv_poles.csv) · [Shorter pairs](multi_gv_terms.csv) · [Residues](multi_gv_flags.csv) · [Ranks](multi_gv_ranks.csv) · [Multipliers](multi_gv_basis.csv) · [Lower traces](multi_gv_demand.csv) · [Curve depth](multi_gv_curves.csv)

These are conditional primitive indices in the same conventions as the [one-point computation](SQUARE.md). The new calculation gives grades 8–12 in the middle sector of rank six with fixed geometric inputs. Using GV curves extends that sector through grade 14 and gives two more positions at rank eight and five at rank ten. The initial unmarked and one-point rows are repeated as controls. The shorter rank-one terms use the full ordinary count at the stated width. A separate calculation supplies the correction for the unique repeated square.

| $(r,d)$ | Additional grades in geometry | Additional grades with GV, including shared values |
|---|---|---|
| $(6,3)$ | 8–12 | 8–14 |
| $(8,0)$ | — | 18–19 |
| $(10,5)$ | — | 33–37 |

At rank ten the five new primitive predictions are

| Grade | $\Omega_{10,5}$ |
|---:|---:|
| 33 | −17549510091980926473594477819207788470098090 |
| 34 | 420824288899963160426003999573086502821813532 |
| 35 | −9003608696682554506695120216311347434127184628 |
| 36 | 172809666369400522930517357411851537225561792760 |
| 37 | −2988077998377860818956733481914976346593498178654 |

The two charged rank-five series continue in [the next calculation](NEXT.md). The neutral rank-five extension is described [below](#the-two-deeper-rank-five-positions). The programs quartic_seven.py, fold_sections.py, fold_five.py and multi_square.py are included in the [archive](../../../code/python/x10_fixed/calculation.zip).

## One incidence space for the repeated terms

Write $r=2e$, $M=(e^3+17e)/6$. In the chosen conventions the starting grade is 2, 6, 16 or 31 at $e=2,3,4,5$ respectively. Let $v$ be the difference between the grade and this starting grade. The distinguished radius has square $e^2/4$. For each rank-one pair include the full ordinary positive term with its equality included and the point-stripped opposite term with the equality omitted. Denote the sum at the radius by $S$, and the sum at larger radii by $E$. These terms already include both ways of grouping the two-by-two diagram.

Here are the extra assumptions specifying the square correction. Consider two copies of the positive line with a point quotient of total length $v$. A distinguished line captures length $i$, leaving $j=v-i$. Use the point Euler product $p_i p_j$ with virtual lift $Q^i$ on this flag. In particular, the formula extends the dimension of lifts on two disjoint sets of points to the compact stratum, including intersecting support. Use virtual section dimensions $a=M-i$, $b=M-j$, $H=a+b$ and the logarithmic half weight for a balanced flag. All rows use $v<M$.

For $k=1,2$ selected sections put
$$
 F_k(i,j;Q)=\frac{Q^{i-1}}{(Q-1)^2}
 \left(
 \frac{{H\brack k}_Q}{1+Q}-{a\brack k}_Q
 -\mathbf1_{k=2}\frac{Q^{a-1}[a]_Q[b]_Q}{2}
 \right).
$$
The first summand divides the unrestricted choice by the two-dimensional change of basis. The second removes the case in which the entire chosen space lands in one row. When $k=2$, a one-dimensional intersection is balanced, and lifting the projected line modulo the intersection contributes $Q^{a-1}$. This last subtraction is half of the flag integral. The double pole cancels on summing $p_i p_j F_k$ over $i+j=v$.

Use the simple residues $X_v$ and $Z_v$ for $k=1,2$. The implementation calculates the Laurent coefficients both with the derivative $\partial_Q{n\brack k}_Q|_{Q=1}=k(n-k)\binom nk/2$ and, at small sizes, with Gaussian polynomials. At zero marks $X_0=\binom M2$ and $Z_0=M(2M^2-4M+1)/4$. At one mark $Z_1=p_1(2M-1)\binom{M-1}2$. The latter is the regular point contribution of the earlier computation.

Assume that all terms with an additional ordinary surface or a different residual object are already in the rank-one flags. The remaining correction then concerns two pure line factors per side. The two one-column groupings each have residue $X_v$. One uses the closed equality with the single surface incidence removed, of weight $D_v=\sum_{i+j=v}(M-i)^2p_i p_j$. There are two choices of section of the same marked line in that product. The pairing with the remaining line is $H=2M-v$. Replace the two already counted contributions by their single two-column residue. This adds
$$
 C_v=Z_v-(2M-v)(2X_v-D_v)
$$
to the signed incidence before the final MSW sign. We verify the [rank-four controls](fold_marks.csv) and the original [one-point weights](square_gv_poles.csv), including the base-point correction in the cubic. At $(6,3,7)$ the full rank-one counts leave the additional $25300$ relative to the regular square. This is the sum of the vertex adjustment $300$ and the proper surface term $25000$. The correction formula retains these effects by using $S$ from the actual rank-one inputs. The equality of this subtraction with the signed compact stratification at higher mark length is an additional hypothesis. Integrality and the controls alone cannot establish it.

## Lower radii

The enumeration at the nearest integral centre uses exact rational support bounds. At rank eight through grade 19 and rank ten through grade 35 there is no smaller pair and the terminal bound is strict. At rank ten through grade 37 the terminal still vanishes. The [smaller pencil square](NEXT.md) contributes at grade 37 in the kernel column. The rank-one parameters satisfy $\max(w_1,w_2)^2\le 9q$ at squared radius $q$. Equality occurs at the two outer groupings of the square. Their overlap is the correction above. The smaller square uses its own finite flag calculation.

At rank six a smaller pair appears at $v=5$ with squared radius $5/4$. Its triples are $(2,-2,0),(-2,8,-30)$ with upper characteristics $-6,39$. After dualizing the second and twisting, both give the two-generator degree-one kernel. The shorter support test gives no further pair on these factors. Let $K=p^2\widehat K$ with $\widehat K_0=3$ and $\widehat K_i=\binom{i+1}2 P$ for $i\ge1$. At $s=v-5$ this pair contributes $(36-2s)[x^s]K\widehat K$. This uses the assumed finite restriction on the dual as in the [width-three test](THIRD.md).

## Sixth-width terminal

The rank-six surface reaches width six, second character $-3$, at $v=2$. Put $f=v-2$, $N=18-f$. Before $v=2$ the terminal is zero by the characteristic bound. Use the [same ordered flags](FIVE.md) with the virtual Grassmannian divisibility, now to width six. The rank bounds are $-6$ and $13$. The extreme $-6$ is present only at deficit zero, with logarithmic value $-1/36$. Thus the allowed exponents in the quotient by $(1+y^{-1})^N$ run from $13-\max(1,f)$ to 13. The negative inputs at ranks $-1,\dots,-5$ come from stripping the positive rows of smaller widths.

At $R=13$ the ordinary last-quotient test forces the full width. The second character bound excludes a curve defect. The twisted dual $(13,7,-5)$ has ceiling 19, with shift $-33$, so the stripped row vanishes from deficit five. All earlier entries vanish as an output. At $R=12$ apply the same finite-point reflection on the slope-half factors as at lower widths. The stripped row reverses across degree six. Check the pairs $(1,5)$ and $(2,4)$ and use the leading term for deficit six. All linear systems are solved exactly. The [rank table](multi_gv_ranks.csv) checks the required order of vanishing at $-1$.

The rational surface value is $-(E+S+C_v+\text{kernel}+Y_{6,0,f})$. Remove the primitive proper covers with their inverse square weights. For example at grade 8 the terminal is $33649/12$ and the proper cover is $-10321/12$. The primitive value is $-330599027963406$. Omitting the terminal would leave a nonintegral answer in this example. Repeated-point, virtual section and point-reflection assumptions all enter this prediction.

## The two deeper rank-five positions

[Rank-five results](fold_five_poles.csv) · [Five shorter terms per row](fold_five_terms.csv) · [Degree 15](fold_five_15.csv) · [Reflection](fold_five_m4.csv) · [Stripped checks](fold_five_tests.csv) · [Inputs and reconstructed rows](fold_five_ranks.csv)

After the [rank-four geometric closure](FOLD.md), repeat the fifth-width equations at deficits six and seven. The degree-15 rank-one row now comes from the GV-assisted ordinary curve counts at losses 71 and 72. Subtract the three groups of [the lower-degree check](FIVE.md) with the negative rank-two terms continued by reflection. At the last loss, the extra negative term is obtained from $M_3(-3)$ reflected against $M_3(6)$. At deficit seven the fourth second Chern number calculation uses $M_4(-1)$ opposite $M_4(3)$. It requires the degree-four curve coefficient at loss ten. The [rank-two equation](fold_five_m4.csv) records each subtraction.

Use the width-three and width-four rank-one values at degrees six and ten as additional inputs at deficit seven. At width four, also use the already fixed next middle trace. The two stripped terms at $R=4,6$ are $39P,14P$. These are the degree-one quotient weights $3(4(6-2)-3)P$ and $(6(8-5)-4)P$ with the reflected ordinary part beyond the respective dual ceilings. They enter overdetermined tests at lower widths.

At width five the last input for deficit seven uses $R=9$. The strengthened rank-nine second character bound excludes a curve defect and the dual $(9,4,-6)$ has Euler ceiling 13. The shift is $-22$, so the stripped term is zero. The two logarithm expansions agree through deficit seven at width five. Adding the shorter terms gives $\Omega_{5,0}[11]=322086530613138932603$ and $\Omega_{5,0}[12]=992601886845714812446666$. There are no proper covers at either position. These are GV-assisted predictions. The rank-one checks at earlier losses share lower inputs and do not supply an independent measurement of either final coefficient.
