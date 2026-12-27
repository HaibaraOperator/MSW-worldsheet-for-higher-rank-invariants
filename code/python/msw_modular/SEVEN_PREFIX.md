# A saturated plane filtration at degree seven on X5

[Program](seven_prefix.py) · [Filtration test](saturated_prefix.py) · [Independent checks](index_check.py) · [Combined results](COMBINED.md) · [Degree six](SIX_PREFIX.md)

The folded position is $(r,d,j)=(3,7,9)$ at $q^{-329/120}$. There is no cover correction. We assume the generic quintic, the [finite projection argument](PREFIX_CUTS.md) and the [two fixed-polynomial incidences](CUBIC_LIFTS.md#geometric-scope) with their signed local weights. No wall-crossing formula is used.

| Branch | Index | Independent inputs through rank three |
|---|---|---:|
| [Geometric](../../../data/X5/modular/seven_prefix.csv) | $-12\,856\,960\,219\,385\,000-17 B_7(3)+16 B_8(3)$ | 23 |
| [With GV](../../../data/X5/modular/seven_prefix_gv.csv) | −1,944,186,880,561,125 | 22 |

In the geometric system the two coefficients already occur at rank five. Through rank three only their linear combination matters, so the [reduced basis](../../../data/X5/modular/combined_basis.csv) retains `u_7_9` for that combination. From rank five on the new equation saves one input. The [GV branch](../../../data/X5/modular/combined_gv_basis.csv) saves one input starting at rank three. Its [changes](../../../data/X5/modular/seven_prefix_changes.csv) include two known multicover contributions at ranks six and nine.

## Restarting the degree bound

There are 69 [plane lists](../../../data/X5/modular/seven_prefix_profiles.csv) at loss three. The opposite section test excludes 39 from the section-free calculation. The [initial-block argument](../../../data/X5/modular/seven_prefix_prefix.csv) handles another 29 using [35 growth vectors](../../../data/X5/modular/seven_prefix_growth.csv). For the remaining list the blocks in the dual twisted by minus six are
$$
 (2,-3),(2,-4),(3,-9),(4,-16),(4,-20).
$$

Work over the generic plane point and let $E_j$ be generated from the first block by the two linear coordinates up to degree $j$. Give $E_j$ its saturation on the plane. The old bound permits two sequences of increments. The sequence beginning $2,2,3$ forces a common invariant line by [commutativity](SIX_PREFIX.md#a-two-block-exclusion). The other sequence is $2,2,2,2,2,0$.

At step one the slope bound places $E_1$ in the first two blocks. Since both have rank four, saturation gives the full two-block subsheaf. Its actual degree is $-7$ and its minimum slope is $-2$. As both omitted coordinates have weight one, growth from $E_1$ for $j$ further steps has exactly the generic span $E_{j+1}$. Each of the remaining three positive layers has rank two. The [new lower bound](../../../data/X5/modular/seven_prefix_saturated.csv) on the degree of the generated invariant ten-space is
$$
 -7-2(3+4+5)=-31.
$$
Its degree is at most $10(-52/15)=-104/3$ by the slope test, a contradiction. The restart in the code is restricted to ordinary linear coordinates. A weighted generator may cross the chosen step without factoring through it.

## Section terms and modular check

The ordinary cutoff is zero and both proper-support inequalities are strict. The complementary degree is eight. Every subcurve passes $2P_b<3b$. The [two expressions](../../../data/X5/modular/seven_prefix_checks.csv) have widths $-17$ and $16$. Grades six through eight are recovered before imposing the new expression. The optional series supplies $B_7(3)=-230\,184\,283\,873\,875$ and $B_8(3)=437\,477\,532\,060\,500$. The [specialized ordinary and opposite terms](../../../data/X5/modular/seven_prefix_gv_checks.csv) are $-2\,010\,102\,690\,769\,125$ and $65\,915\,810\,208\,000$.

At this step assigning the index above to the 23-parameter geometric family gives all 2,462 terms of the [22-parameter family](../../../data/X5/modular/modular_form_r3_combined_gv.csv). The series agree as affine functions through grade 1,000, covering 8,008 folded coefficients. The low-rank verifier separately solves the modular problem at zero and with each of the two raw curve parameters varied.

```sh
python -B seven_prefix.py
python -B seven_prefix.py --gv
python -B combined.py --k 5 --gv --verify --without-seven-prefix --dest before
python -B combined.py --k 5 --gv --verify --dest after
python -B index_check.py seven_prefix --before before --after after
python -B read_cubic_lifts.py X5 --mode combined --check-and-export-form rebuilt/X5
python -B read_cubic_lifts.py X5 --mode combined_gv --check-and-export-form rebuilt/X5
python -B equal_cubic.py X5 --specialize
python -B low/check_combined.py --grade 42
```

Disable subsequent specializations in both table runs. Add `--forms` to the index check when both sets of rank-three expressions are saved alongside the old and new tables.
