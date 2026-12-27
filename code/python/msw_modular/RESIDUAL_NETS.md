# Residual sheaves for a net of quadrics

[Combined data](COMBINED.md) · [Calculator](residual_nets.py) · [Fibre and transition checks](net_check.py) · [Rank-three reader](read_cubic_lifts.py) · [Modular solve](low/check_combined.py)

The geometric branch gains 27 numerical polar positions. Four of them are at rank three. These four conditional numbers agree with the earlier GV specializations. The formulas below use the primitive MSW series, lower geometric counts and fixed-polynomial presentations. The optional series were used in exploring the boundary weights and testing the results. The comparisons are not independent confirmations of those weights.

| Model | $(r,d,j)$ | $q$ power | Curve input | Value of $B$ | Integer MSW index |
|---|---|---|---|---:|---:|
| X5 | (3,2,8) | −449/120 | $B_{13}(4)$ | 200,339,595,396,135,375 | −885,494,741,698,750 |
| X5 | (3,3,8) | −123/40 | $B_{12}(4)$ | 155,886,589,396,561,750 | −9,631,059,806,144,000 |
| X5 | (3,4,8) | −401/120 | $B_{11}(4)$ | −3,466,439,656,488,000 | 2,586,035,428,627,125 |
| X6 | (3,2,6) | −173/72 | $B_7(3)$ | 7,176,085,493,940 | 2,021,319,780,444 |

All four covers vanish. The [earlier X5](CUBIC_COMMUTING.md) and [X6](CUBIC_DEGREE_TWO.md) calculations leave curve variables on these loci. The new equations fix three of seven curve directions on X5 and one of two on X6. The 24 and ten independent rank-three index inputs remain. The octic uses its previous [graph line](GRAPH_NETS.md) as a control.

| Model | Plane terms | Net terms | Series checks | Change log | Rank-three inputs, geometry / GV |
|---|---|---|---|---|---|
| X5 | [CSV](../../../data/X5/modular/residual_nets_plane.csv) | [CSV](../../../data/X5/modular/residual_nets_pieces.csv) | [3](../../../data/X5/modular/residual_nets_checks.csv) | [20 new indices](../../../data/X5/modular/residual_nets_changes.csv) | [28](../../../data/X5/modular/modular_form_r3_combined.csv) / [24](../../../data/X5/modular/modular_form_r3_combined_gv.csv) |
| X6 | [CSV](../../../data/X6/modular/residual_nets_plane.csv) | [CSV](../../../data/X6/modular/residual_nets_pieces.csv) | [1](../../../data/X6/modular/residual_nets_checks.csv) | [7 new indices](../../../data/X6/modular/residual_nets_changes.csv) | [11](../../../data/X6/modular/modular_form_r3_combined.csv) / [10](../../../data/X6/modular/modular_form_r3_combined_gv.csv) |
| X8 | [CSV](../../../data/X8/modular/residual_nets_plane.csv) | [Control](../../../data/X8/modular/residual_nets_pieces.csv) | Shared input | Unchanged | [9](../../../data/X8/modular/modular_form_r3_combined.csv) / [5](../../../data/X8/modular/modular_form_r3_combined_gv.csv) |

## Scope of the calculation

Keep the [fixed-polynomial hypotheses](BOUNDARY.md), including the local signed weights on hyperplanes, and the [projection and saturation assumptions](../fixed_msw/CALCULATION.md#filtered-projection-for-small-ranks). The additional geometric hypotheses are as follows.

* Off the counted plane flags the proper nets are exhausted by the indicated residual presentations with their usual multiplicities. We use the compact signed fibre on their boundaries. This assumes that common factors, lost evaluations, unstable presentations and double or reducible supports are restored with the same total weights as on the listed parameter spaces. In particular the [X5](../../../data/X5/modular/residual_nets_reverse.csv) and [X6](../../../data/X6/modular/residual_nets_reverse.csv) reverse cases at the upper bound need this assumption.
* For residual degree two use the conic and line classifications as in the [degree-seven calculation](../fixed_msw/CALCULATION.md#degree-seven-on-the-quintic), together with the elliptic case on X6. For degree three and four use the separate strata below. We assume any other strata have zero net contribution after the plane flags. These two cases have less geometric support than the conic and line calculations.
* Use the parameter-space dimension sign on the indicated smooth strata and its stated extensions across intersections. This includes the two elliptic fibres and the diagonal quotient on a repeated line.

The tests below constrain the supports and verify the arithmetic. They give neither a proof of these boundary identities nor a uniqueness theorem for the specialization. The preceding calculation is reproducible with `--without-residual-nets`.

## Why a net appears

Let $k=H^3$, $m_a=h^0(X,aH)$, $s=m_1$, $z=s-2$. Set $n=3k-t$, $v=P_n-i$ and $e=\lfloor(n-k-1)/2\rfloor$. First sum the [hyperplane contributions](surface_flags.py) through residual degree $e$. The bound for a first surface above degree two is strictly below $v$ on both [X5](../../../data/X5/modular/residual_nets_height.csv) and [X6](../../../data/X6/modular/residual_nets_height.csv). At $t=2$ the equal slope split with smaller degree $k-1$ attains equality. It is retained.

On a first quadric put $F=I_{C/Q}(1)$. It has no section. A section of its surface dual has full support by the proper-image slope bound since $d=n-2k<k$. In that case the section gives a residual ideal of degree $d$. The inequalities $2P_b<b$ through $d$ give only ordinary linear multiples, hence a plane cut of residual at most $d\le e$. For the section-free alternative, projection in both orientations gives [three lists on X5](../../../data/X5/modular/residual_nets_profiles.csv) and [two on X6](../../../data/X6/modular/residual_nets_profiles.csv) with zero slack. There is no unspent point defect or earlier section-free loss.

The first block of $F$ has rank two and slope $-1$. Equality gives two sections of $F(1)$, hence a net through $C$ including the first quadric. In twist two the recorded bounds on $h^0(F(2))$ give at least two linear relations on the net except for degree eleven where they give at least one. The three quadrics have no common plane off the counted flags. If two independent linear relations are present their minors recover the net. A single relation with three independent entries gives another by Koszul exactness. For a relation on two generators write the quadrics as $al,am,B$. A nonzero restriction of $B$ to $l=m=0$ leaves residual degree at most two off $a=0$, already counted in degree eleven. Otherwise $B=ul+wm$ gives another relation. These arguments use the usual saturation and residual cutoffs even on nonreduced curves.

For a proper two-by-three matrix of linear forms let $D$ be its maximal-minor curve. It has degree $3k$ and genus minus one $2m_3-3m_2$. The resolution presents $\omega_D(-3)$ by the two rows. If $C\subset D$ is the required curve, residual duality gives a quotient $E$ of $\omega_D(-3)$ with
$$
 \deg E=t,\qquad \chi(E)=2m_3-3m_2-3t-v .
$$
Conversely, given its two generators, the columns lie in
$$
 W=\ker\left(H^0(\mathcal O_X(1))^2\longrightarrow H^0(E(1))\right).
$$
Use three columns up to change of basis, modulo the residual automorphisms. The local count on the compact charts is multiplied by the loss sign $(-1)^i$.

## Degree two

Here $\chi(E)=2$. Write $N$ for the line count, $C_2$ for the conic count.

* On a smooth conic the pair generates the intrinsic degree-one bundle. Thus $\dim W=2s-4$. Its Grassmannian has odd dimension on both threefolds and contributes $-C_2\binom{2s-4}{3}$ before the loss sign.
* For an unordered pair of distinct lines take the two unit sheaves. A three-space in the sum of two $z$-spaces projects in rank at least two to both rows. If the graph relating the two projections has rank above one, its isomorphism choices modulo scalars have Euler number zero. For graph rank one each row selects a line inside a two-space. The count is $\binom N2 [z(z-1)]^2$.
* For two units on the same line, require the rank condition for every row combination. The quotient by the projective row group has Euler number $z(z-1)(3z^2-5z+1)/6$. To check this, write $G(a,b)$ for the cell polynomial of the Grassmannian of $b$-spaces in dimension $a$. There is at most one bad row, since two intersections of dimension two in a three-space meet. The open polynomial is
$$
 G(2z,3)-(1+q)\left(G(z,3)+q^{z-2}G(z,2)G(z,1)\right).
$$
Divide by $q^3-q$ and take the limit at one. The [verifier](net_check.py) differentiates the cell sums. This gives 13 on X5 and one on X6, each multiplied by $N$. The stable quotient uses the same projective linear group convention as the [fixed matrix count](../fixed_msw/CUBIC.md).
* On X6, include the elliptic residual of a graph line. In its degree-two Picard curve the complement of the projection bundle has Euler number $-1$. The two sections times linear forms have rank four there by the pencil relation. At the projection bundle the rank drops to three. This gives $N(\binom53-\binom43)=6N$ before the loss sign.

The resulting corrections are $136\,581\,875$ and $-100\,240\,524$, respectively. In particular, omitting the elliptic term would change the sextic answer by $47\,304$.

## Higher residual degree on X5

At $t=3$ use the intrinsic degree-one bundle on a twisted cubic. The two generators times linear forms span all five quartics on the rational curve, giving $\dim W=5$. The degree-two pencils on a smooth plane cubic have constant multiplication rank and the Picard integral vanishes. In the separate line and conic case the conic row has rank at most two. Two such independent linear equations leave the complementary cubic in the plane of the conic, within the plane cutoff. We assume the stated cancellation also on the degenerations. Use the earlier geometric number $-B_3(1)=317\,206\,375$.

At $t=4$ take the plane quartic residual to a line. A degree-three pencil on a smooth quartic is canonical minus a point. Multiplication by the plane linear forms spans the five conics through that point. The earlier one-mark weight is $B_4(1)=-569\,250$. The residual marked family has odd dimension and the fibre has even dimension. Thus in both cases the correction is $-10B_t(1)$. Extending these pencil arguments through exceptional quartics and imprimitive supports is an extra hypothesis.

## Checks

Run from `code/python/msw_modular`. Only the comparison run of `residual_nets.py` uses the optional series. The combined reader checks all 17,017 folded rank-three slots through grade 1,000 per branch. The independent modular solve varies every remaining rank-three curve parameter.

```sh
python -B residual_nets.py
python -B residual_nets.py --gv
python -B combined.py --gv --verify --without-residual-nets --dest before
python -B combined.py --gv --verify --dest after
python -B net_check.py --before before --after after
python -B read_cubic_lifts.py X5 --mode combined --check-and-export-form rebuilt/X5
python -B read_cubic_lifts.py X5 --mode combined_gv --check-and-export-form rebuilt/X5
python -B low/check_combined.py --grade 42
```

Repeat the reader commands for X6 and X8. The last command checks all six files in the data tree. Hold subsequent extensions fixed when reproducing the two sides of this transition.
