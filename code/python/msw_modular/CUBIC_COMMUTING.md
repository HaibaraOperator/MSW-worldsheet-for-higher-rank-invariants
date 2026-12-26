# Quintic rank three at degree two and loss four

[Section test](cubic_commuting.py) · [Commutativity argument](COMMUTING.md#commutativity-in-degree-34) · [Two orientations](CUBIC_LIFTS.md) · [Combined data](COMBINED.md)

At $(r,d,j)=(3,2,8)$ the power is $q^{-449/120}$. There is no multicover. The new equation uses the same fixed-polynomial signed incidence and restoration hypotheses as [the lower losses](CUBIC_LIFTS.md#geometric-scope), including proper images, singular supports and coincident finite defects. No wall-crossing formula is used.

| Inputs | Integer index $\Omega$ | Rank-three family before the [marked pencil](PENCIL_POINT.md) |
|---|---|---|
| Geometry | [$13B_{13}(4)-2\,605\,300\,234\,891\,458\,625$](../../../data/X5/modular/commuting_cubic.csv) | [29 index directions and two shared curve factors](../../../data/X5/modular/modular_form_r3_extended.csv) |
| Optional GV | [−885,494,741,698,750](../../../data/X5/modular/commuting_cubic_gv.csv) | [29 index directions](../../../data/X5/modular/modular_form_r3_extended_gv.csv) |

## Why the two section counts suffice

Project the CM hull to a plane. Apply the no-section test on the initial side, with the plane slope $2/15-3$. The opposite plane list uses slope $-2/15-3$. The surface dual has the corresponding inverse twist, and the two omitted linear coordinate actions commute on either side.

Of the [32 surviving lists](../../../data/X5/modular/commuting_cubic_profiles.csv), 24 force a section on the dual side by the line or Euler test. Five fail the unpruned first-layer test on the initial side and two more on the reverse side. In each of the latter seven cases the first two increments in the generated module must be 2 and 3. The [commuting coordinate argument](COMMUTING.md#commutativity-in-degree-34) then gives an invariant subspace whose rank is strictly between zero and five. The last list is excluded by the [rank-two gap test](CUBIC_LIFTS.md#forcing-a-section). The unused allowance in the lists includes any possible finite defect.

## Contributions

The [ordinary terms](../../../data/X5/modular/commuting_cubic_pairs.csv) have pairs of degrees $(0,2),(1,3),(2,4),(3,5)$ and widths $24,21,18,15$. Their sum is $-885\,496\,517\,263\,125$. For the complementary degree 13 the uniqueness cutoff is three. The strict pole test on the complement and the inequality $2\cdot 3<13-5$ pass. The [overlap calculation](../../../data/X5/modular/commuting_cubic_overlap.csv) leaves the difference $B_{13}(4)-200\,339\,595\,259\,553\,500$ with signed width 13. The [optional GV series](GV_RECURSION.md) gives $B_{13}(4)=200\,339\,595\,396\,135\,375$. The [resulting difference](../../../data/X5/modular/commuting_cubic_gv_overlap.csv) is 136,581,875. Both branches reproduce the four earlier losses.

In the geometric branch the equation replaces an index by a curve factor. That factor already occurs by rank six, where the cumulative dimension decreases by one. The specialized equation reduces the rank-three dimension immediately. Neither branch fixes all rank-three coefficients.

## Reproduction

From `code/python/msw_modular` with the earlier data installed, run

```sh
python -B cubic_commuting.py
python -B cubic_commuting.py --gv
python -B read_cubic_lifts.py X5 --mode extended --check-and-export-form rebuilt/X5
python -B read_cubic_lifts.py X5 --mode extended_gv --check-and-export-form rebuilt/X5
python -B low/check_lifts.py --grade 42
python -B combined.py --gv --verify
```

The two readers test the substitutions and multicover identities at all 8,008 folded positions through grade 1,000. The independent modular solve recomputes the coefficients of the homogeneous basis, varying each curve factor separately. These are algebraic checks of the families under the geometric assumptions.
