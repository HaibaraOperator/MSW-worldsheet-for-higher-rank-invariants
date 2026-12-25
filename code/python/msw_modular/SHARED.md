# Shared curve conditions through rank ten

[Modular data](README.md) · [Fixed-polynomial incidence](INCIDENCE.md) · [Local curve calculations](FACTORS.md) · [Generate](shared.py) · [Evaluate](read_shared.py) · [Test](verify_shared.py)

The same marked curve may enter the surface index at several ranks. Keeping its unknown contribution as a single coordinate relates different polar entries. This section gives an **optional, conditional restriction** of the modular families. We find 715 independent eliminations across X5 and X6. The relations alone give no new absolute index. X8 has five new coordinates and five rows, so its additional conditions here concern divisibility.

| Model | Free polar inputs covered | Shared coordinates | Eliminations | Earlier comparisons | Files |
|---|---:|---:|---:|---:|---|
| X5 | 908 | 235 | 673 | 786 | [Rows](../../../data/X5/modular/curve_substitutions.csv) · [Terms](../../../data/X5/modular/curve_terms.csv) · [Coordinates](../../../data/X5/modular/curve_coordinates.csv) · [Counts](../../../data/X5/modular/curve_counts.csv) |
| X6 | 69 | 27 | 42 | 348 | [Rows](../../../data/X6/modular/curve_substitutions.csv) · [Terms](../../../data/X6/modular/curve_terms.csv) · [Coordinates](../../../data/X6/modular/curve_coordinates.csv) · [Counts](../../../data/X6/modular/curve_counts.csv) |
| X8 | 5 | 5 | 0 | 156 | [Rows](../../../data/X8/modular/curve_substitutions.csv) · [Terms](../../../data/X8/modular/curve_terms.csv) · [Coordinates](../../../data/X8/modular/curve_coordinates.csv) · [Counts](../../../data/X8/modular/curve_counts.csv) |

| Rank | X5 eliminated | X5 remaining | X6 eliminated | X6 remaining | X8 eliminated | X8 remaining |
|---:|---:|---:|---:|---:|---:|---:|
| 3 | 0 | 37 | 0 | 15 | 0 | 11 |
| 4 | 0 | 122 | 0 | 54 | 0 | 33 |
| 5 | 0 | 271 | 0 | 116 | 0 | 71 |
| 6 | 5 | 574 | 0 | 247 | 0 | 133 |
| 7 | 47 | 1,023 | 0 | 421 | 0 | 232 |
| 8 | 110 | 1,789 | 0 | 728 | 0 | 379 |
| 9 | 198 | 2,815 | 8 | 1,111 | 0 | 586 |
| 10 | 313 | 4,408 | 34 | 1,731 | 0 | 868 |

Counts are new independent inputs **at the indicated rank**, holding all earlier ranks fixed. The primary `polar.csv` and `summary.csv` remain usable without this hypothesis. These dimension counts are over the rationals. They do not assert that every input choice gives a physical theory.

Two further optional calculations on X5 can be applied individually or together. The [degree-five factors](QUINTIC_FIVE.md) remove another 42 input choices. The [linear-minor calculation](SCROLL.md) removes one more and gives a numerical candidate at rank ten, degree fifteen, grade 52. Using both leaves 4,396 inputs first appearing at rank ten on X5. To impose them, omit the implied coordinates from the assignment and pass `--degree-five --scroll` to the reader.

A further [reduced genus-one calculation](ELLIPTIC.md) gives 146 candidate indices from the one missing elliptic coordinate on X5. Use `--elliptic` to impose the complete degree-five list instead of `--degree-five`. This uses additional map-space geometry.

The [degree-six calculation](QUINTIC_SIX.md) supplies an additional factor at loss three. It gives five direct candidates and another 24 with the optional degree-five inputs. Use `--six` or `--six --elliptic` respectively.

The [degree-nine calculation](NINE.md) fixes a further independent factor `b_9_3` at rank seven and gives four conditional numerical rows on X5. Use `--nine` to impose it. See [the combined tables](RESTRICTED.md) for counts after all optional conditions.

## Hypothesis and scope

We extend [the incidence assumptions](INCIDENCE.md#additional-hypothesis-for-ip) to every polynomial listed in `curve_substitutions.csv`. This includes the unique presentation, the signed local chart and its deletion step for all surviving signatures, even for coincident curve components and long zero-dimensional defects. For single signatures we require the same net signed incidence, including any missed sections. We further assume the diagonal factors are independent of the containing surface rank. In particular the small-support calculation in [FACTORS.md](FACTORS.md) and the free-point factor must continue to the longer lengths used here. The largest surface losses are 74, 38 and 6 respectively. The largest unknown **curve** losses are 47, 15 and 6. No change of stability condition or reference GV/PT numbers enter this computation.

The program tests the same support bounds, slope inequalities, dualizing-twist exclusion and positive widths as [incidence.py](incidence.py), stopping at the first failure in each sector. A passing test is necessary for this prescription. It does not establish the geometric hypotheses. The comparisons exclude rows supplied directly to recover an input factor. They include earlier calculations using the same geometric model, so the comparison count is a consistency check.

## Derivation

Let $b_{a,l}=B_a(l)$ be the signed diagonal factor of degree $a$ and loss $l$. Known factors are in `curve_constants.csv`. Write $p_v$ for the free-point Euler number, $V=m_r-rd+P_d$, $f_x=rx+P_d-P_x-P_{d+x}$ and $w_x=V-i-rx$. For each listed input the charge division test is empty. The fixed-polynomial formula therefore gives the integer index directly,
$$
 u_{r,d,j}=\sum_{x}(-1)^{w_x+i-f_x-1}w_x
 \sum_{l+h+v=i-f_x} b_{x,l} b_{d+x,h}p_v .
$$
Only admissible signatures enter. The terms are linear or quadratic in unknown factors. At $x=0$ the diagonal term is
$(-1)^{V-1}(V-i)b_{d,i}$. Every other unknown in this row has smaller loss, since every $x>0$ present has $f_x>0$. Both strict positivity checks are made in the generator.

Choose the earliest row with this nonzero diagonal for each unknown factor. The program verifies that every factor used through rank $r$ already has such a row through rank $r$. Ordered first by rank and then by loss, these pivot equations admit polynomial back substitution over the rationals. Thus the image has exactly the dimension in the table. This also proves independence of the eliminations despite the products. If the signed diagonal Euler numbers are integers, each back substitution gives an additional residue test. Over the rationals the dimension statement holds without the integer assumption.

For example, on X5 the following two inputs involve the same unknown.
$$
\begin{aligned}
 u_{5,5,13}&=-1495020522040000+100 b_{5,5},\\
 u_{6,4,19}&=-3618352603852100749462500+483000 b_{5,5}.
\end{aligned}
$$
The first must be divisible by 100 for integral $b_{5,5}$. Fixing it then determines the second.

## Use with the modular files

In `curve_terms.csv` take each coefficient times the product of the nonempty `left` and `right` fields. Sum by `parameter` and substitute that value for the corresponding `u_` input in the modular family, including any product and cover terms. A blank in both fields denotes a constant. The powers are ordinary products, including for repeated inputs. `curve_coordinates.csv` gives the correspondence between `b_` and the selected `u_` pivots. No values are assigned to unlisted free inputs.

For an input CSV with header `parameter,value`, supply all `b_` entries through the requested rank, or supply exactly the selected pivot `u_` entries with `--source u`. The reader checks divisibility by default. Use `--rational` to work over the rationals. For example,

```sh
python read_shared.py X5 --through 6 --input assigned.csv --output substitutions.csv
```

To regenerate after `polar.csv` and the geometric inputs have been built, run `python shared.py` and `python verify_shared.py`. The second script compares every substitution to a direct incidence calculation at two simultaneous test assignments, inverts every rank prefix and checks that perturbing a pivot by one fails the integer test.
