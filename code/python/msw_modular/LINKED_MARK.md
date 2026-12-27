# One point on the cubic pencil with residual degree $k$

[Previous cubic pencils](LINKED_CUBIC.md) · [Marked mixed cubic](MIXED_MARKS.md) · [Generator](linked_mark.py) · [Checks](mixed_marks_check.py) · [Combined polar data](COMBINED.md)

Take $k=H^3$, degree $n=8k$ and loss $14k+1$. The following calculation is conditional on the signed incidence rules and the compact restoration assumptions below. No wall-crossing formula enters. It uses geometry first. An optional GV series substitutes known lower curve factors and gives two consistency tests.

| Variety | Degree, loss | Geometric inputs after reduction | With optional series | Changes to polar equations |
|---|---|---|---|---|
| X5 | 40, 71 | [Equation](../../../data/X5/modular/linked_mark_reduced.csv) | [New curve value](../../../data/X5/modular/linked_mark_gv.csv) | [21 polynomials in geometry, 1 new number and 20 polynomials with GV](../../../data/X5/modular/linked_mark_changes.csv) |
| X6 | 24, 43 | [Equation](../../../data/X6/modular/linked_mark_reduced.csv) | [Agreement](../../../data/X6/modular/linked_mark_gv.csv) | [9 geometric polynomials](../../../data/X6/modular/linked_mark_changes.csv) |
| X8 | 16, 29 | [Equation](../../../data/X8/modular/linked_mark_reduced.csv) | [Agreement](../../../data/X8/modular/linked_mark_gv.csv) | [10 geometric polynomials](../../../data/X8/modular/linked_mark_changes.csv) |

The X5 result with the lower GV factors is
$$
B_{40}(71)=191065804238422116924761748111191356614012200065923474432389121545550.
$$
It determines the following index at $q^{-733/6}$, with no proper divisor correction.
$$
\Omega(10,10,107)=-7109247334747762810363071274758455783650539919115798734373780583554899698266396150.
$$
This is the first numerical value for this entry under the combined assumptions. With geometry alone the X5 equation introduces other unresolved curve factors. The number of independent geometric inputs on X5 stays the same. On X6 and X8 it decreases by one per variety at rank nine.

## Support test

Start with the hyperplane sum, the short quadric cuts and the ordered terms of the [two-plane calculation](QUADRIC_CUTS.md). Off these strata the first possible quadric residual is $2k$. The genus-minus-one target is $22k-1$. The surviving unstable first-cubic split has a quadric kernel of degree $4k$ and plane quotient with complementary charge $4k$. The genus bound has slack one. The projection tests for the semistable cubic at residual charge $k$ and the neutral quadric at one additional loss both pass. The Hilbert-function and projection bounds exclude higher first equations under the hypotheses of the preceding calculation.

| Model | Height | Splits | Section bounds | Short quadrics | Incidences |
|---|---|---|---|---|---|
| X5 | [Height](../../../data/X5/modular/linked_mark_height.csv) | [Splits](../../../data/X5/modular/linked_mark_splits.csv) | [Sections](../../../data/X5/modular/linked_mark_sections.csv) | [Weights](../../../data/X5/modular/linked_mark_weights.csv) | [Counts](../../../data/X5/modular/linked_mark_incidence.csv) |
| X6 | [Height](../../../data/X6/modular/linked_mark_height.csv) | [Splits](../../../data/X6/modular/linked_mark_splits.csv) | [Sections](../../../data/X6/modular/linked_mark_sections.csv) | [Weights](../../../data/X6/modular/linked_mark_weights.csv) | [Counts](../../../data/X6/modular/linked_mark_incidence.csv) |
| X8 | [Height](../../../data/X8/modular/linked_mark_height.csv) | [Splits](../../../data/X8/modular/linked_mark_splits.csv) | [Sections](../../../data/X8/modular/linked_mark_sections.csv) | [Weights](../../../data/X8/modular/linked_mark_weights.csv) | [Counts](../../../data/X8/modular/linked_mark_incidence.csv) |

On X5 there are [94 whole-prefix exclusions](../../../data/X5/modular/linked_mark_prefix.csv) and [two further profiles](../../../data/X5/modular/linked_mark_special.csv) for a first quartic. The full section requires 39 where the bound is 38. The surviving proper unit supports have degrees two or three. All their section bounds in twist minus one are at most one. After the invariant-rank test the following arguments apply.

* The initial terms $(3,3),(3,0)$ with allowance two have one surviving growth vector, starting $(3,3,4)$ and summing to 20. The [saturated-line argument](LINKED_CUBIC.md) uses the two linear multiplication maps into the next slope-zero block. The kernel has rank one and degree one. Its section and both multiples span the first term generically. The generated module therefore has rank 10 or 15, contradicting 20.
* For $(2,2),(5,0)$ with allowance one, the [point obstruction](RESIDUAL_PENCILS.md#the-last-quartic-profiles) puts both linear multiples of the section in the first term. The unit and these two multiples are independent because the generic binary complete intersection has no linear relation. This contradicts rank two.

## Incidence with a single mark

Put $s=h^0(H)$, $t=h^0(2H)$, $h=h^0(3H)-2k$ and $e=e(X)$. The residual $U$ in the first cubic pencil is the complete intersection of two hyperplanes. Its choices have Euler number $G=\binom{s}{2}$, of which $A=\binom{s-1}{2}$ pass through a given point $p$. Cubics through $U$ form a vector space of dimension $h$. For $p\notin U$, requiring the two cubics to vanish at $p$ leaves Euler number $\binom{h-1}{2}$.

At $p\in U$ evaluate the pencil in the two-dimensional conormal fibre. The cubic multiples of each of the two linear equations give surjectivity. The linked curve contains $p$ when the evaluation has rank at most one. Remove the rank-two locus, an affine graph space of Euler number one. At rank zero the local residual ideal has three generators in the Hilbert–Burch presentation, so the dualizing quotient has two generators. A length-one quotient then has Euler number two instead of one. The total inside weight is
$$
\binom{h}{2}-1+\binom{h-2}{2}=2\binom{h-1}{2}.
$$
The proposed signed contribution after loss normalization is $e(G+A)\binom{h-1}{2}$. The quadric kernel contributes $W_0\, e\binom{t-1}{2}+W_1\binom{t}{2}$, with $W_a=W(8k,4k,a)$. Here the pencil of quadrics has no residual and a point simply imposes one condition on its ambient vector space.

These are compact incidence counts. Assume the one-point strata exhaust the extra loss, with the same normalized signs on singular members, common components and nontransverse intersections after the preceding flags have been removed. In particular, a more general decomposition of the marked boundary or an additional unmarked family would require revisiting this prescription. The independent lower-series comparisons check the arithmetic and share earlier hypotheses.

## Reproduction

```sh
python -B linked_mark.py --gv
python -B combined.py --gv --verify --without-linked-mark --dest before
python -B combined.py --gv --verify --without-linked-boundary --dest after
python -B mixed_marks_check.py --step linked_mark --before before --after after
```

For the geometric equations alone run `linked_mark.py` without `--gv`. The [X5](../../../data/X5/modular/linked_mark_sensitivity.csv), [X6](../../../data/X6/modular/linked_mark_sensitivity.csv) and [X8](../../../data/X8/modular/linked_mark_sensitivity.csv) sensitivity tables give the coefficients multiplying each new curve input. The change test compares the old and new polynomials term by term.
