# The next two curve coefficients in degree fourteen on X5

[Unmarked case](../fixed_msw/QUINTIC_FLAGS.md#the-nonsplit-quartic-term) · [One point](PENCIL_POINT.md) · [Two points](TWO_POINTS.md) · [Calculator](quintic_fourteen.py) · [Verifier](fourteen_check.py) · [Polar tables](COMBINED.md)

| Loss | [Curve coefficient](../../../data/X5/modular/quintic_fourteen.csv) | Rank-three entry | Integer MSW index |
|---|---:|---|---:|
| 5 | −578,165,036,512,719,750 | $(3,1,7)$ | −135,916,900,706,500 |
| 6 | −29,933,498,871,980,931,250 | $(3,1,8)$ | 3,183,757,133,761,125 |

The [polar substitution](../../../data/X5/modular/quintic_fourteen_changes.csv) gives two further entries in each rank from six through ten. Four more cover contributions are fixed. The [geometry family](../../../data/X5/modular/modular_form_r3_combined.csv) at rank three loses two curve directions. The [GV family](../../../data/X5/modular/modular_form_r3_combined_gv.csv) is unchanged. The six and eight in the second row are the curve loss and the MSW grade, respectively.

**Status.** Use the signed incidence and saturation assumptions of the [plane flags](BOUNDARY.md#hyperplane-flags-at-fixed-curve-polynomial), [quartic](../fixed_msw/QUINTIC_FLAGS.md#the-nonsplit-quartic-term) and [residual net](RESIDUAL_NETS.md) calculations. We assume the sheaves described below exhaust the additional signed integral and retain the compact signs on defective and nonproper presentations. For the quartic we use the *difference* of the two projectivizations of evaluation, including the reverse space even at a point on the line. This identification of the signed contributions is the main extra assumption. For the net we use the usual signed count of the finite quotients of the dualizing module. The two [optional series values](../../../data/X5/modular/quintic_fourteen_checks.csv) helped test the choice of boundary model. Neither value enters the geometric sum.

## Reduction

Write $N=2\,875$, $e=-200$, $i=4+j$ and $0\le j\le2$. At genus minus one $21-j$ the [support tests](../../../data/X5/modular/quintic_fourteen_support.csv) rule out a first equation of degree at least three away from the ordinary flags. For $j=1,2$ the [commuting-operator test](COMMUTING.md) eliminates four and ten candidate lists. On the first quadric the small residual has degree four. The inequality $2P_b<b$ is strict for $1\le b<4$ and becomes equality at four, allowing the residual quartic. In the section-free calculation there is no list at $j=0$. At $j=1,2$ the same list
$$
 (2,-1),(2,-2),(2,-4),(2,-6),(2,-8)
$$
has allowance zero and one respectively. We take a line quotient of the three-minor presentation as in the [graph calculation](GRAPH_NETS.md). These tests alone do not classify every degeneration.

## Quartic contribution

For a fixed line $R$, let $W_R$ be the kernel of the three equations mapping onto $I_R(1)$. This rank-two bundle has 14 sections in twist two. A length-$j$ quotient gives an evaluation of these sections with rank $a$. The two projective Euler numbers are $14-a$ and $j-a$. Their difference is always $14-j$.

| $j$ | Euler number of quotients | Direct space | Reverse space | Difference |
|---:|---:|---:|---:|---:|
| 0 | 1 | 14 | 0 | 14 |
| 1 | −400 | −5,198 | 2 | −5,200 |
| 2 | 79,000 | 947,206 | −794 | 948,000 |

For one point the exceptional quotient is unique over each point of $R$. For two points the [rank strata](../../../data/X5/modular/two_points_evaluation.csv) give $3,-800,79\,797$ at ranks zero, one and two. The reverse integral is $2\cdot3-800$. The verifier computes both differences from these incidences. The one-column incidence alone is still used in the earlier [pencil comparison](PENCIL_POINT.md) for a different fixed polynomial.

Write $P_e(q)=\prod_{a\ge1}(1-q^a)^{-ae}=\sum p_j(e)q^j$. With the point factor restored the signed quartic contribution per line is $-(14-j)p_j(2e)$. Since $P_{2e}=P_e^2$, removing the free point factor gives
$$
 -P_e^{-1}(14-q\partial_q)P_{2e}
 =-(14-2q\partial_q)P_e.
$$

## Net contribution

The quotient of the twisted dualizing module has degree one and characteristic $1+j$. At $j=1$ use $\mathcal O_R(1)$ with its two generators. In twist one the space of relations has dimension $2\cdot5-3=7$. The choices of three columns contribute $-\binom73=-35$ at loss five.

At $j=2$ there are two terms.

* For a mark on that net let $A=\ker(\mathcal O_X^2\to\mathcal O_R(1))$. The seven relations generate $A(1)$, by the three linear generators of $I_R$ in each row and one binary relation. At a point the kernel of a scalar quotient on the space of relations has dimension six. Off the line the target fibre of $A$ has dimension two. On the line the local description $\mathcal O\oplus I_R$ gives dimension three. The mark therefore contributes $-\binom63(2(e-2)+3\cdot2)$.
* For an unmarked $\mathcal O_R(2)$ the generating pencils have Euler number $\binom32-2=1$. Indeed the pencils with a base point form a conic. Multiplication by the two linear forms on $R$ has full rank four, leaving six relations. The Grassmannian has dimension nine, and including the pencil parameters still gives odd dimension. This adds $-\binom63$.

Together the [net terms](../../../data/X5/modular/quintic_fourteen_nets.csv) at $j=0,1,2$ after point removal are $0,-35,7\,940$ per line. The [direct convolution](../../../data/X5/modular/quintic_fourteen_frames.csv) and the differentiated expression give total corrections per line $-14,2\,365,-187\,060$. Add $N$ times these numbers to the [ordinary plane integral](../../../data/X5/modular/quintic_fourteen_plane.csv) at residual cutoff four. The calculation recovers all five earlier coefficients.

## Reproduction

```sh
python -B quintic_fourteen.py
python -B quintic_fourteen.py --gv
python -B combined.py --k 5 --gv --verify --without-quintic-fourteen --dest before
python -B combined.py --k 5 --gv --verify --dest after
python -B fourteen_check.py --before before --after after
python -B read_cubic_lifts.py X5 --mode combined --check-and-export-form rebuilt/X5
python -B low/check_combined.py --grade 42
```

Run the polynomial comparison with any subsequent steps disabled. The verifier also substitutes the two coefficients into the earlier rank-three equations and checks the optional series specializations. No wall-crossing identity is used.
