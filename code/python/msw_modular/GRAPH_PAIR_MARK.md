# One more loss in the graph net on X6 and X8

[Unmarked graph](GRAPH_NETS.md) · [Rank-three equation](FRAMED_THREE.md) · [Vertical incidence](MARKED_NETS.md#vertical-double-points) · [Calculator](graph_pair_mark.py) · [Verifier](graph_pair_check.py)

| Model | Curve | Before the reverse term | With the proposed term | Rank-three entry | Integer index |
|---|---|---:|---:|---|---:|
| X6 | [$B_8(4)$](../../../data/X6/modular/graph_pair_mark.csv) | 673,397,732,940,876 | 673,397,742,496,284 | $(3,1,6)$ | −6,826,019,625,144 |
| X8 | [$B_5(3)$](../../../data/X8/modular/graph_pair_mark.csv) | −11,203,584,831,488 | −11,203,584,477,440 | $(3,1,5)$ | 1,377,997,419,776 |

Each equation determines a further five entries, one at every rank from six through ten. See the changes on [X6](../../../data/X6/modular/graph_pair_mark_changes.csv) and [X8](../../../data/X8/modular/graph_pair_mark_changes.csv). On X6 the [geometry](../../../data/X6/modular/modular_form_r3_combined.csv) and [GV](../../../data/X6/modular/modular_form_r3_combined_gv.csv) rank-three formulas agree in all 425 terms and 5,005 folded coefficients through grade 1,000. They have ten free indices.

**Status and limitations.** Assume the [fixed-polynomial convention](BOUNDARY.md#hyperplane-flags-at-fixed-curve-polynomial) and compact continuation of the [graph contribution](GRAPH_NETS.md) on reducible and defective presentations. We use the marked quotient of the dualizing module, a quadratic line quotient and the additional reverse term below. Completeness of these charts, cancellation over the projected graph line itself and the sign and multiplicity of the reverse term are hypotheses. The ordinary calculation alone does not reproduce the series. The optional series was used in exploring the discrepancy. The numerical agreement with [X6](../../../data/X6/modular/graph_pair_mark_checks.csv) and [X8](../../../data/X8/modular/graph_pair_mark_checks.csv) is a check under these assumptions. No comparison value is used as an input in the geometric program. Omit the specialization with `--without-graph-pair-mark`.

## The net with a mark

Let $k=H^3$, $d=3k-1$, $i=k+1$, and $N$ be the number of graph lines. The first-equation bound excludes degree above two after the large plane cuts. The [X6](../../../data/X6/modular/graph_pair_mark_support.csv) and [X8](../../../data/X8/modular/graph_pair_mark_support.csv) lists retain the earlier quadric case with one unit of slack. The sextic also has a zero-slack list. The matrix quotient of degree one now has characteristic three, by the linear resolution. We assume these possibilities are exhausted by the compact counts below and the regular planes.

Fix a graph $R$ over $L\subset\mathbb P^3$. Let $e=e(X)$ and $h=e(\pi^{-1}L)$. On X6 the residual curve is elliptic and on X8 it is rational. In either case it meets the graph in four points. Hence $h=-2,0$ respectively.

For the earlier line quotient put $A=\ker(\mathcal O_X^2\to\mathcal O_R(1))$. Its five linear relations consist of the two equations of $L$ in each row and one binary relation. A mark is a scalar quotient of $A$ killing the three columns. At target dimension $r$ and evaluation rank $a$ the Euler number of the flags is $(r-a)\binom53+a\binom43$. Indeed the annihilator of all evaluated relations has projective Euler number $r-a$. On $R$ the local kernel is one free summand plus the ideal of $R$. At an intersection the conormals from the base lose one rank.

| Mark | Euler number | $r$ | $a$ | Flags |
|---|---:|---:|---:|---:|
| Off the preimage | $e-h$ | 2 | 2 | 8 |
| Other sheets off $R$ | $h-2$ | 2 | 1 | 14 |
| On $R$ off the four contacts | $2-4$ | 3 | 3 | 12 |
| At a contact | 4 | 3 | 2 | 18 |

This gives $8e+6h+20$. For the new unmarked quotient $\mathcal O_R(2)$ a generating pencil supplies all four cubics after multiplication by linear forms. The pencils have Euler number $3-2=1$ and the remaining four relations give $\binom43=4$ choices. The sign for both terms after loss normalization is $(-1)^k$.

## Transverse reverse contribution

Consider a vertical length-two scheme over $p\notin L$. Its parameter space has Euler number $v=4-2$ on X8. On X6, taking the residual point in the length-three fibre identifies it with the complement of the preimage of $L$, giving $v=e-h$. This includes ramification. For the extra term take a trivial graph quotient and a vertical pair with common quotient row independent of the graph row. Write $U$ for the two-space of linear forms through $L$ and $H_p$ for the three-space through $p$.

Normalize the two rows by their two distinct quotient directions. The possible columns lie in $U\oplus H_p$. Require both projections of the three-space of columns to have rank two. In the vertical incidence the loss of evaluation gives a multiplier direction in the kernel of the second row. Pairing with differences of the projected points requires the second row to vanish identically on that direction. Pairing with the infinitesimal difference of the quotient rows requires the first entry to vanish at $p$. The direction is therefore the line $U\cap H_p$ in the first summand.

Choose the two-plane $B\subset H_p$ of the second projection. Then the lift to $U/(U\cap H_p)$ must be nonzero for the first projection to have rank two. It is projective after removing the relative row scalar. Thus the flag count is
$$
 e(\operatorname{Gr}(2,3))e(\mathbb P^1)=3\cdot2=6 .
$$
Over fields of orders $2,3,5,7$ the verifier obtains $21,52,186,456$ respectively after the relative scalar, agreeing with $(1+t+t^2)(1+t)$. This proves the flag count in this model. We assume one reverse contribution per such projective direction with the opposite sign to the six-dimensional incidence before loss normalization. For $p\in L$ the intersection is no longer a line. We assume these cases are absorbed by the ordinary and marked strata. Establishing these last two assertions for the actual critical chart remains open.

The correction to the [X6](../../../data/X6/modular/graph_pair_mark_plane.csv) or [X8](../../../data/X8/modular/graph_pair_mark_plane.csv) plane sum is consequently
$$
 (-1)^kN\big(8e+6h+24+6v\big).
$$
The separate signed terms are recorded on [X6](../../../data/X6/modular/graph_pair_mark_pieces.csv) and [X8](../../../data/X8/modular/graph_pair_mark_pieces.csv).

## Reproduction

```sh
python -B graph_pair_mark.py
python -B graph_pair_mark.py --gv
python -B combined.py --gv --verify --without-graph-pair-mark --dest before
python -B combined.py --gv --verify --dest after
python -B graph_pair_check.py --before before --after after
python -B read_cubic_lifts.py X6 --mode combined --check-and-export-form rebuilt/X6
python -B read_cubic_lifts.py X8 --mode combined --check-and-export-form rebuilt/X8
python -B equal_cubic.py X6
python -B low/check_combined.py --grade 42
```

The polynomial comparison assumes later stages are disabled. The equality check uses the installed rank-three files.
