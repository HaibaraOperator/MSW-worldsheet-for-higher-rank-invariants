# Optional stronger support test on X6 and X8

[Guide](README.md) · [Original map test](../fixed_msw/CALCULATION.md#fixed-charge-map-test) · [Shared-factor equations](SHARED.md) · [Calculation and checks](rank_zero.py)

These are **conditional predictions**, with two geometric assumptions. The first strengthens a Chern bound for particular rank-zero objects. The second is the [extended signed incidence hypothesis](SHARED.md#hypothesis-and-scope) including the local ideal factors. Neither an index from a curve spectrum nor a change of stability chamber has been used. We keep these predictions separate from the main modular inputs.

| Model | Numerical predictions | Remaining polynomial substitutions | Independent curve coordinates | Eliminated in all | Files |
|---|---:|---:|---:|---:|---|
| X6 | 46 | 193 | 58 | 181 | [Candidates](../../../data/X6/modular/bmt_candidates.csv) · [Summands](../../../data/X6/modular/bmt_pieces.csv) · [Tests](../../../data/X6/modular/bmt_test.csv) · [Counts](../../../data/X6/modular/bmt_counts.csv) |
| X8 | 39 | 50 | 20 | 69 | [Candidates](../../../data/X8/modular/bmt_candidates.csv) · [Summands](../../../data/X8/modular/bmt_pieces.csv) · [Tests](../../../data/X8/modular/bmt_test.csv) · [Counts](../../../data/X8/modular/bmt_counts.csv) |

This system includes the previous [shared equations](SHARED.md) for these models, so the reductions overlap. The extra eliminations over that system are 139 and 69 respectively.

| Rank | X6 numerical | X6 remaining inputs | X8 numerical | X8 remaining inputs |
|---:|---:|---:|---:|---:|
| 3 | 0 | 15 | 0 | 11 |
| 4 | 0 | 54 | 0 | 33 |
| 5 | 1 | 115 | 0 | 71 |
| 6 | 12 | 235 | 1 | 132 |
| 7 | 18 | 403 | 5 | 227 |
| 8 | 12 | 703 | 12 | 367 |
| 9 | 3 | 1,075 | 13 | 565 |
| 10 | 0 | 1,684 | 8 | 838 |

The remaining counts hold earlier ranks fixed and include both numerical and polynomial substitutions. For example, the integer indices at $(r,d,j)=(5,0,9)$ on X6 and $(6,0,9)$ on X8 would be $42049783953191848$ and $2075020210591537984$. Their powers are respectively $-123/8$ and $-20$. All 85 numerical cases have zero multicover.

## What must be assumed

For a pure surface sheaf $E$ of slope $\beta=-r/2+d/(kr)$ we have $H\operatorname{ch}^{\beta}_2(E)=0$. Put $q=2\alpha-\beta^2$. At the single auxiliary point used in the map test, require that if $E$ is tilt semistable then
$$
 \operatorname{ch}^{\beta}_3(E)
 \le \big(q/6+\gamma\big)H^2\operatorname{ch}^{\beta}_1(E).
$$
Here rank zero means $\operatorname{ch}_0(E)=0$ on the threefold. Its surface charge $r$ is positive. The [Koseki bound, Theorem 1.2](https://arxiv.org/pdf/2007.00044#page=3) gives $\gamma=2/9$ on X6 and $1/3$ on X8 in the region used in the original test. We investigate the **stronger** zero-correction hypothesis suggested by [Bayer, Macrì and Toda, Conjecture 1.3.1](https://arxiv.org/pdf/1103.5010#page=4) in the corresponding normalization. We do not claim a proof on either threefold. Only the objects at the listed charges and auxiliary points need this input. We never apply a conjectural inequality to arbitrary positive-rank factors.

Writing $E_0$ for the starting energy and $i$ for the loss, let
$$
 q_0=r^2/4-6(E_0+i)/(kr),\qquad q_\ast=q_0-6\gamma .
$$
At $q$ immediately below $q_\ast$ tilt semistability would contradict the displayed inequality. The calculation demands $q_\ast>\{\beta\}(1-\{\beta\})$ and keeps **only** cases where the unreduced list of auxiliary maps consists of $(n,a,t,s)=(1,0,0,r)$. No refinement by a Chern bound on subsequent filtration factors is needed. For this map the two bounds differ by $d$. The code enumerates every allowed $x$ with $y=x+d$, discards costs exceeding the loss, and tests the strict slope, duality and width conditions. It stops each sector at its first failure.

Each `tested_gamma` is the largest of the 17 evenly spaced values from zero to Koseki's coefficient that yields the **same** admissible signatures for that row. The weaker local assumption at this value suffices for the map test on the row. This is a grid check and gives no general improvement of the theorem. When factors are inferred from other charges their own assumptions must also hold. For the 85 numerical rows, the charge degrees are at most three on X6 and two on X8. The computation checks the full summands in `bmt_pieces.csv`. The extra high-degree seeds beyond the original incidence range are unnecessary for these 85 values.

## Reproduction

Run `python rank_zero.py` after the main polar data and `shared.py`. The code compares all 402 earlier non-seed X6 cases and 214 X8 cases admitted by this test. It also checks the complete previous range, exact reconstruction from two assignments of the unknown factors, and inversion at each successive rank. Some earlier cases share the same underlying incidence assumptions.

Use `read_shared.py --bmt` with the same input format as [the shared reader](SHARED.md#use-with-the-modular-files). The `bmt_substitutions.csv`, `bmt_coordinates.csv`, `bmt_terms.csv` and `bmt_constants.csv` files follow the shared convention. `variables=0` gives a numerical prediction. The selected rank-ten seeds are in `bmt_seeds.csv`. All other input columns in the modular families retain their earlier meaning.
