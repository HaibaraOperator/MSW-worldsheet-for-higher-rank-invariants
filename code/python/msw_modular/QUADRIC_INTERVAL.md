# Marked pencils and unique quadric equations

[Combined data](COMBINED.md) · [Calculator](quadric_interval.py) · [Verifier](interval_check.py) · [Unmarked pencils](RESIDUAL_PENCILS.md) · [Signed weights](QUADRIC_FRAMES.md)

This calculation replaces 44 curve inputs in the geometric branch. The data give 26 numbers and 18 linear equations before substitution of any series. Across ranks five through ten the equations determine 44 more polar positions, including 19 at rank ten. The optional GV branch already had numerical values for these curve factors. The calculation of the equations uses no GV data or wall-crossing identities.

| Variety | Curve equations | Numerical / linear | Additional numerical polar entries | Of which at rank 10 | Checks against earlier series including controls |
|---|---|---:|---|---:|---|
| X5 | [CSV](../../../data/X5/modular/quadric_interval.csv) | 15 / 16 | [23](../../../data/X5/modular/quadric_interval_changes.csv) | 12 | [32](../../../data/X5/modular/quadric_interval_checks.csv) |
| X6 | [CSV](../../../data/X6/modular/quadric_interval.csv) | 8 / 2 | [15](../../../data/X6/modular/quadric_interval_changes.csv) | 5 | [11](../../../data/X6/modular/quadric_interval_checks.csv) |
| X8 | [CSV](../../../data/X8/modular/quadric_interval.csv) | 3 / 0 | [6](../../../data/X8/modular/quadric_interval_changes.csv) | 2 | [4](../../../data/X8/modular/quadric_interval_checks.csv) |

**Status.** The support tests use the earlier purity, rank-one saturation, residual and [projection assumptions](../fixed_msw/CALCULATION.md#filtered-projection-for-small-ranks). For the index use the [fixed-polynomial incidence hypothesis](BOUNDARY.md#hyperplane-flags-at-fixed-curve-polynomial), with the indicated restoration of discarded strata. In particular the sign and multiplicity at singular or shared components remain assumptions. The comparison series were used to investigate where the proposed weights apply. Agreement is a consistency check and shares inputs with the calculation.

## Two quadrics with marks

Let $k=H^3$, $m_a=h^0(X,aH)$, $n=4k-u$, $f=n-2k$ and $h=m_2-2u+P_u$. At extra loss $j$ beyond $f$, the contribution in addition to the hyperplane sum at $i=f+j$ is
$$
(-1)^f\binom{h-j}{2}\sum_{z=0}^j B_u(z)\,p_{j-z},\qquad
\sum p_j q^j=\prod_{a\ge1}(1-q^a)^{-a\,e(X)}.
$$

| Variety | Degrees and losses | Marked contributions |
|---|---|---|
| X5 | 18 (9), 19 (10–11), 20 (11–13) | [Summands](../../../data/X5/modular/quadric_interval_marks.csv) |
| X6 | 11 (6), 12 (7–8) | [Summands](../../../data/X6/modular/quadric_interval_marks.csv) |
| X8 | 8 (5) | [Summands](../../../data/X8/modular/quadric_interval_marks.csv) |

To see the parameter space, take a proper complete intersection $Y$ of the two quadrics with linked curves $C,U$. Duality on $Y$ gives $\omega_C=I_{U/Y}(4)$. A finite quotient of this dualizing module is therefore described, up to twist, by $I_Y\subset I_Z\subset I_U$ with $I_U/I_Z$ of the required length. Conversely the pair of quadrics is a pencil through $Z$. In the fixed calculation the curve factor with the point series restored counts these choices of $Z$. For example, if $u=0$ the pencil passes through an ordinary finite scheme, so the point factor must remain.

Assume the same finite-modification weights on this incidence, with the open pencil count restored over its compact boundary. Use $h^0(I_Z(2))=h-j$ throughout that signed integral. At $u=0$ we need at most three ordinary quintic points, two on the sextic or one on the octic. At $u=1$ use the linear ideal of the line on X5 or its graph ideal on X6, and at $u=2$ use one evaluation on a quintic conic. The incidence description does not by itself give the local critical signs. The sign here uses the loss normalization of [the support fibre](SUPPORT_SIGN.md). The Euler number of the Grassmannian counts complex cells of even real dimension.

In this range a section of the residual quadric object is forced by the two-sided [plane search](hyperplane_rank2.py). The bound $2P_b<b$ through $u$ and the proper-image slope test give the short residual description. An unstable first quadric is covered by the plane flags. In degrees 18–20 on X5 and 11 on X6 a first cubic sometimes needs a separate test. A full section in twist $-1$ would give a large plane cut by the [unit argument](RESIDUAL_PENCILS.md). At degree 20 the only borderline gain is five. Its residual genus minus one is at most two, strictly below the five needed for an additional unit multiple. The remaining [degree-19 list](../../../data/X5/modular/quadric_interval_exception.csv) has dual prefix $(2,-4),(3,-9)$. After twist two the first bundle is self-dual of trivial determinant with no sections and the next block is a sum of three copies of $\mathcal O(-1)$. There are no linear maps across this gap. An invariant plane rank two is impossible.

## Above degree $4k$

Write $U_2=n+n^2/(4k)-E_2(n)$ and $f=P_n-U_2$. Each number in the next table is the last included extra loss $j$ for successive degrees $4k+1,\ldots,6k-1$. The checks include earlier rows at $j=0$.

| Variety | Degrees | Extra losses | Split tests | Weights |
|---|---|---|---|---|
| X5 | [21–29](../../../data/X5/modular/quadric_interval_height.csv) | 0, 0, 1, 2, 3, 3, 3, 3, 3 | [CSV](../../../data/X5/modular/quadric_interval_splits.csv) | [CSV](../../../data/X5/modular/quadric_interval_weights.csv) |
| X6 | [13–17](../../../data/X6/modular/quadric_interval_height.csv) | 0, 1, 2, 2, 1 | [CSV](../../../data/X6/modular/quadric_interval_splits.csv) | [CSV](../../../data/X6/modular/quadric_interval_weights.csv) |
| X8 | [9–11](../../../data/X8/modular/quadric_interval_height.csv) | 0, 1, 1 | [CSV](../../../data/X8/modular/quadric_interval_splits.csv) | [CSV](../../../data/X8/modular/quadric_interval_weights.csv) |

Use the [short quadric hypothesis](QUADRIC_CUTS.md) with maximum short residual $t$ and first possible omitted residual $q$. The inequalities $n-2t>4k$ and $k+2t\le\lfloor(n-k-1)/2\rfloor$ give uniqueness outside the plane flags. At $n=4k+1,4k+2$ and $j=0$ count just the ordinary quadric.

* In an unstable cubic with plane quotient, a remaining kernel of degree $g=2k+z$ on the quadric must have all plane residuals at least $q$. The two-sided section test forces a plane leaving at most $z<q$ instead.
* In the opposite orientation, a plane kernel of degree $x=1,2$ can attain equality over a curve of degree $4k$ and genus minus one $8k$. That curve is the intersection of two quadrics by the ground test. Its ideal surjects onto the kernel $\mathcal O_R(-2)$ of the restriction to that curve. Since $R$ is a line or a maximal conic and has only constant functions, a linear combination of the two quadrics vanishes on the entire curve. This contradicts a first cubic.

For a semistable first cubic in the [lift cases](../../../data/X5/modular/quadric_interval_lifts.csv), write $D=I_{C/S}^\vee$. A full section of $D(-1)$ gives a residual curve $W$ of degree $n-3k$. The small quadric test forces a plane on $W$ with residual $h'\le h=\lfloor(\deg W-k-1)/2\rfloor<q$. The unit inequalities $2P_b<b$ through $h$ lift this plane to a quadric on $C$, which is impossible. A proper image has degree two and only its unit section. This gives at most one section by the finite-union argument. The same tests apply on [X6](../../../data/X6/modular/quadric_interval_lifts.csv) and [X8](../../../data/X8/modular/quadric_interval_lifts.csv).
## Remaining projection cases

The checks below use the [whole-prefix inequalities](PREFIX_CUTS.md) and the [section on a proper support](RESIDUAL_PENCILS.md#the-last-quartic-profiles). In the rank-two leading case on X5, twist by $-1$ to obtain a determinant-zero bundle $E$ with its unique section $s$. The combined map from two copies to the next block has rank at most three. Indeed the second block has slope zero, and no later block receives such maps. The two images cannot both vanish, since otherwise the leading rank is invariant. The kernel has degree zero by semistability. In rank one the kernel is generated by $(\alpha s,\beta s)$ for constants, and in higher rank one can argue as follows.

If the restriction to the two unit lines were injective over the generic point, the two images of $s$ would be independent. Each map from $E$ would then be injective. A proper kernel would be a saturated line of degree zero generated by $s$. The images would have nonzero intersection of rank one or two by the combined rank bound. Saturating the intersection on each copy preserves degree zero, since the image sum and each summand have slope zero. A rank-one intersection therefore identifies the two unit lines generically, which is impossible. In rank two the isomorphism off a finite set extends over the plane by reflexivity, so it also identifies the two unit lines. Thus some constant linear combination of the coordinate images of $s$ stays in $E$ after the twist. Here the dependence has constant coefficients since the map out of the two trivial lines has semistable degree-zero target.

Its determinant with $s$ is linear. On the generic fibre over a line of vanishing the unit map on the quadric loses at most three dimensions out of ten. A nonzero affine linear form in the two fibre coordinates cannot kill the image, since the zero scheme on that fibre has length at most five. This is the same determinant obstruction as for a section on a cubic. On X6 in degree 16 the remaining allowance is one. The section vanishes at a point, so its image in the next trivial block is zero. The section and its other linear multiple span the first term. Its generated module would have rank six, while the only admissible growth vector sums to nine.

### Three linear relations on the first cubic

In X5 degree 27 at loss 27 the other prefix begins $(1,1),(5,0),(2,-2)$. The Euler bound gives $h^0(D)\ge8$. Write $0\to A\to D(-1)\to Q\to0$ for the saturated unit on a quadric $T$ and its quotient on the complementary plane $H$. The gain $x$ on $T$ is at most two. Indeed the dual image of the ideal on $T$ contains a cut of degree at least $20+x$ in $C$ by the saturated restriction identity, while the quadric residual must be at least five. Here the restriction is taken up to a finite quotient. The unit bound gives $H^0(A(j))=H^0(\mathcal O_T(j))$ at $j=1,2$. At least three independent sections of $Q(1)$ therefore lift to $D$.

Project to the plane as before. The space of sections of $D$ generates the rank-six nonnegative prefix over the generic point. After one degree of growth its rank is at most eight. Its intersection with the part on $T$ has rank at least five, from the unit and its linear and quadratic multiples. The sections on $Q(1)$ must therefore have starting rank at most two, since one fibre coordinate on $H$ grows any proper subspace by at least one. The extension of function fields has degree five.

Write $\widehat Q$ for the CM hull on $H$. If $\widehat Q$ has no section, every rank-one subsheaf of the plane pushforward of $\widehat Q(1)$ has degree at most zero by double duality. The saturated span of the three independent sections has rank two, of positive degree. In fact rank one or a determinant of degree zero would give too few sections. It is semistable, since a destabilizing line would have positive degree. The remaining three ranks, generated successively by the single coordinate, have degrees at least $0,-1,-2$. This gives degree at least $-1$ for the whole pushforward. Its actual degree is $7-x-10=-3-x$, a contradiction.

Thus the hull has a section. All its sections in twist one are multiples by linear forms on $H$, since the [primitive bound](section_axes.py) there is four. Take three independent lifts $f_i$ and corresponding linear forms $l_i$. Extend the forms to the threefold so that their common line is contained in neither $T$ nor $X$. Their two-term relations lift to quadrics $a_{ij}=l_i f_j-l_j f_i$ in $A(2)$. The alternating sum of their linear multiples is zero on $T$ and hence equals its equation times a linear form. The latter belongs to the ideal of the three $l_i$, since $T$ does not contain their common line. After changing representatives by multiples of the equation of $T$, the sum vanishes as a polynomial. Koszul exactness gives $a_{ij}=l_i b_j-l_j b_i$ with $b_i$ linear. Subtraction of the corresponding unit multiples makes the lifts proportional off a finite set. The resulting section of $D(-1)$ extends by depth and maps nontrivially to $Q$, contradicting uniqueness.

### Four sections on the first quartic

At X5 degrees $n=27,28$ the short-unit bounds give $H^0(D(-1))=0$. In each remaining case four independent sections of $D$ include the original unit. The kernel of evaluation has rank four, determinant $-4H$ and $H\operatorname{ch}_2\ge40-n$. A semistable kernel has this number at most ten. If unstable, a first factor of slope greater than $-1$ has determinant degree zero, minus one or minus two. A degree-zero factor would give a constant relation. At degree minus two it has rank three. [Li's Theorem 1.1](https://arxiv.org/pdf/1810.03434#page=2) and the integral lattice give at most one for this factor and at most ten for the rank-one remainder. Their sum is too small.

Use the [linear Plücker argument](ALTERNATING.md) at degree minus one. A constant span would give a nonzero section supported in degree at most one, contrary to slope semistability of $D$. A fixed vector in the moving family gives a constant relation. Otherwise the sections factor through the ideal of at least three independent linear forms twisted by one. This gives a section of $D(-1)$ off a finite set or off one line on the quintic.

Depth removes a finite set. In the line case adjoin this rational section to $D(-1)$ inside the total quotient module and take the CM hull. The gain is at most one, since the added cyclic quotient is killed by the line ideal. A proper image of degree $s<4$ in the original bundle would require $-1\le s((n-20)/4-5(4-s)/2)$, impossible at these degrees. With full image the enlarged unit has gain at most $n-19\le9$. As $2P_j<3j$ through nine, the original section is a linear multiple. Dualizing, the resulting plane has residual at most $n-19$, already excluded. This uses the same saturation and restriction hypotheses on nonreduced surfaces as the earlier tests.

## Checks

The verifier enumerates the 538 recorded X5 prefix tests and 863 vectors from independent ranges. It expands the point Euler product and every old polar polynomial after substitution. Four additional cover contributions are fixed, three on X6 and one on X8. No higher primitive index is inferred solely from a cover. The two assignments for each rank-ten comparison are checked separately with `ten_check.py`.

```sh
python -B quadric_interval.py
python -B quadric_interval.py --gv
python -B combined.py --gv --verify --without-quadric-interval --dest before
python -B combined.py --gv --verify --dest after
python -B interval_check.py --before before --after after
```

The first command alone generates the geometric equations. The second adds comparisons. Keep later options fixed when repeating the comparison against this step.
