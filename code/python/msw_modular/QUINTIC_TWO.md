# Two marks on the linear cubic on X5

[Calculation](quintic_two.py) · [Five-arrow flags](cubic_pair.py) · [Terms](../../../data/X5/modular/frame_pieces.csv) · [Profiles](../../../data/X5/modular/frame_profiles.csv) · [Exact family](../../../data/X5/modular/modular_form_r3_frame.csv) · [Reader](read_cubic_lifts.py)

The additional geometric prediction is
$$
 \Omega_{3,0}[7]=\overline\Omega_{3,0}[7]=-35\,487\,119\,802\,250,
 \qquad q^{\,7-95/8}=q^{-39/8}.
$$
It removes `u_0_7` from the [two-orientation family](DUAL.md). There remain 31 independent integer indices and one dependent position. The new family has 64 numerical polar positions out of 96. The calculation does not use GV coefficients or a wall-crossing formula.

This is a **conditional input**. The argument below reduces the possible hulls. The signed local comparison for length-two quotients on the exceptional matrix locus, including collisions, is an additional hypothesis. The program checks arithmetic, projection bounds and finite flag integrals. It does not prove the geometric hypotheses.

## The count

Let $V=m_3=35$, $N=2875$ be the [Grassmann count](../fixed_msw/geometry.py), $e=-200$ and $p_n$ the ordinary point Euler number. The formula is
$$
  (V-7)p_7+(V-10)N^2(p_2+4e+10)
  +2340\binom e2+832(3e)+754e.
$$

| Part | Fibre factor | Base weight | Contribution |
|---|---:|---:|---:|
| Point ideals | 28 | −1405479010000 | −39353412280000 |
| Ordered lines, including coincidences | 25 | 154649843750 | 3866246093750 |
| Two different points | 2340 | 20100 | 47034000 |
| Length-two jet | 832 | −600 | −499200 |
| Split quotient at one point | 754 | −200 | −150800 |

## Hull test

Use the [unmarked calculation](../fixed_msw/CUBIC.md), the [one-mark calculation](MARKED_CUBIC.md) and their genericity, purity and support hypotheses. A hull of lower cost is already classified there. In particular a finite defect on the unmarked linear square gives two marks. A unit in either orientation gives the ordinary unit case. It remains to analyze a Cohen–Macaulay hull $F$ at cost seven with no unit in either orientation. In this case there is no point defect and $\chi(F)=28$ is coprime to three.

Set $G=F(1)$ and $G'=\mathcal Ext^1_X(G,\mathcal O_X(-1))$. Both have surface degree three, slope $-1/2$ and Euler characteristic 13. We use slope semistability of both, with Gieseker stability of $G$. The latter is not assumed for the dual. In each of the 23 plane lists the two nonnegative prefixes after twist by one occur at disjoint ends. Charge their combined Euler lower estimate with the entire unused allowance. This gives
$$
 h^0(G)+h^0(G')\ge4.
$$

A useful exclusion is that **no pure degree-five curve has genus minus one equal to three or four**. The [surface bound](minimal_surface.py) away from hyperplanes is at most one. On an integral hyperplane its CM ideal twisted by one has neutral degree and loss at most two. The primitive no-section lists through this cost are empty. A section in either orientation forces the unit by slope and depth. The curve is a linear pencil and has genus minus one equal to five. This uses the [primitive CM argument](../fixed_msw/CALCULATION.md).

### Three generators

Suppose one orientation has three independent sections. Their image $J$ has surface degree three by the [span bound](../fixed_msw/CUBIC.md#the-three-linear-relations). Let $K$ be the kernel from $\mathcal O_X^3$ and $z$ the degree of the quotient of the chosen orientation by $J$. The depth lemma gives a reflexive $K$ with $c_1(K)=-3H$ and $H\operatorname{ch}_2(K(1))=z\ge0$. Semistability would force $z=0$ by Bogomolov. The normalized Hilbert polynomial of $K(1)$ would equal that of the unit by [Fulger and Langer, Theorem 4.8](https://arxiv.org/pdf/2112.14929#page=14), since the base field has characteristic zero. Then $\chi(J)=15$ with finite remaining quotient, contradicting 13.

An unstable kernel has a first factor of slope greater than $-1$. Degree zero gives a constant relation by saturation. In rank two with determinant $-H$, the linear Plücker row either has a constant kernel vector or consists of three independent forms. In the latter case the sections factor through the ideal of their common line twisted by one. A finite intersection gives a unit by depth. A line contained in $X$ gives the ordered-line presentation, as in [the earlier argument](MARKED_CUBIC.md#exhausting-the-hulls).

### Two generators on each side

It remains to consider $h^0(G)=h^0(G')=2$. A section supported on a single hyperplane in $G$ is excluded by the reduced constant $5>13/3$. A hyperplane unit in $G'$ would give $G\to\mathcal O_H$. Slope forces the image to miss at most finitely many points. A loss of even one point gives a kernel of characteristic at least nine, which destabilizes. With no loss the CM kernel has degree two and characteristic eight. It has a section since only one independent section can map to the unit. The section is full on that degree-two support $Y$ by the same primitive exclusion. Dualizing into $\mathcal O_Y(1)$ gives an ideal of a pure degree-five curve of genus minus one three, which was excluded above.

In either orientation the two sections generate in degree three. In fact a degree-two span gives the equality case of the span bound, two units or the dual pencil on a quadric, after CM saturation. Both have characteristic ten and slope $-1/2$. For $G$ this destabilizes. In $G'$ the remaining primitive quotient has characteristic three and neutral degree. Its hull is the unit by the primitive bound, so duality gives a hyperplane unit in $G$.
A general section is full if the hull is generically cyclic on every component, since the sections generate there. Otherwise a repeated primitive component $H$ has a noncyclic module. Purity then makes the entire sheaf a module on a quadric $Y=HH'$ with $H'=H$ allowed. A triple component killed by its single equation is already excluded. The pairing between the two spaces of sections now takes values in $\mathcal O_Y(1)$. Its two-by-two matrix of linear forms has rank at most one on $H'$. For the double equation this follows by reducing the generic length-two plus length-one module modulo the equation of $H$. A quadratic relation on $H'$ is a multiple of its equation, as the quintic contributes no quadric. Thus the restricted matrix of linear polynomials has determinant identically zero. Factoring a rank-one linear matrix gives a constant row or column dependence. Since the sections on the other side generate generically, the corresponding nonzero section is annihilated by $H$ at generic points and hence everywhere by purity. This is the excluded primitive case.

Take a full section on the opposite side. It embeds $G$ as a surface ideal in $\mathcal O_S(2)$ on the cubic $S$. The curve $C$ is pure by depth, of degree 15 and genus minus one 23 by the Hilbert polynomial. Its two quadrics must have a common linear factor. Otherwise their $(2,2)$ complete intersection in the quintic has degree 20 and dualizing twist four. Linkage gives a pure residual curve of degree five with genus minus one $23-2(15-5)=3$, impossible.

The common factor gives a linear relation on the two generators and hence a map from a pencil ideal to the untwisted hull. Intersect with the unit and take the CM hull of the sum as in [the two-ideal argument](../fixed_msw/CALCULATION.md#separating-the-two-cases). The two curve degrees agree and satisfy $b\le5$, $3b-2P_b\le7$. The only options are zero, one and five. The first two give the unit or the ordered lines. At five the entire first pencil occurs. The opposite curve also has loss at most two, so it too is a pencil $U$. The quotient by the first pencil ideal in the untwisted hull must be $I_{Z/U}(-1)$ for $\ell(Z)=2$.

Now $h^0(F(2))\ge13-h^0(G')=11$. The first pencil contributes nine quadrics. The quotient contributes at most one section since linear forms on the plane quintic separate a length-two scheme. This contradicts the lower bound. Thus the two-generator analysis adds no new term.

## Weights and remaining assumptions

For the two marked square matrices use [the two-mark flag calculation](CUBIC_TWO.md#flag-calculation) with five arrows. The two-point or jet evaluation on ordinary linear forms is surjective on X5. Thus there is no vertical correction. In each step of the flag enumeration use $q^{h(5b-\delta)}$ for $h$ added columns. The code checks the flag sums against direct subspace enumeration over the fields of sizes 2, 3 and 5, and checks the one-point result 1204 by a second polynomial calculation. We use the regular sign on the two-point and jet strata, and the corresponding split critical weight of [the earlier local test](CUBIC_CHARTS.md#a-dependent-vertical-quotient-of-a-square). The matrix dimension $45-17=28$ has even parity.

For the unit and ordered-line terms apply the [incidence identity](../fixed_msw/PAIR_PROJECTION.md) with the extra repeated-line contribution of [the one-point analysis](MARKED_CUBIC.md#accounting-for-zero-equations). The widths are 28 and 25. In the latter term distribute two marks between free points and the two line factors. This gives $p_2+4e+10$.

More explicitly, on a contained line the skew complex has the triangle $B_0[1]\to C_0\to I_L$ from the one-mark analysis. For a length-two quotient $T$ of $C_0$, take the image of $B_0[1]$ in $T$ and then the residual quotient of $I_L$. The successive lengths are $t$ and $2-t$. The first quotient comes from the line and the second from the ideal. Products of two linear ideal generators and one free linear form still span the tensor evaluations at length at most two. Thus the exceptional one-dimensional tensor cohomology survives the ideal marks. For the ambient line outside $X$, the five-point intersection and the residual length-two quotient give the corresponding skew fibre. We assume these correspondences identify the remaining projectivized extensions, with matching local weights, including the split and coincident quotients. They restore exactly the skew matrices removed from the positive count. This is a hypothesis about local charts at a single Hilbert polynomial and is the principal uncertainty in the number.

## Reproduction

From `code/python/msw_modular` run

```sh
python -B quintic_two.py
python -B read_cubic_lifts.py X5 --mode frame --grade 7 --degree 0
python -B low/check_lifts.py
```

The [frame file](../../../data/X5/modular/frame.csv) is an additional constraint. The base tables remain available. The reader substitutes it into the family through grade 1,000. The independent solver reconstructs the exact homogeneous modular coefficients from the reduced linear system. These checks establish consistency of the substitution without testing the geometric weights.
