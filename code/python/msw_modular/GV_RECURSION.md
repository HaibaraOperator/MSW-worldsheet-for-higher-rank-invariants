# Optional GV recursion for the curve inputs

[Main data guide](README.md) · [Independent geometry](BOUNDARY.md) · [Series](gv_series.py) · [D4 evaluation](gv_specialize.py) · [Input archive and credits](../../../README.md#gv-and-pt-data)

**The available GV series do not close the polar problem.** They give every missing curve factor in the tested incidences. Other polar coordinates remain independent, starting at rank three. These are conditional applications of the fixed-polynomial geometry. For the later extensions with gaps in genus, see [GV recursion with missing genera](GV_AFFINE.md). The original series and the separate `boundary_` results do not use these specializations.

| Model | Numerical before GV | New | Changed | Numerical with GV | Nonzero | Remaining inputs | Curves |
|---|---:|---:|---:|---:|---:|---:|---|
| [X5](../../../data/X5/modular/gv_polar.csv) | 4,362 | 2,157 | 54 | 6,519 | 3,547 | [9,261](../../../data/X5/modular/gv_coordinates.csv) | [Factors](../../../data/X5/modular/gv_factors.csv) |
| [X6](../../../data/X6/modular/gv_polar.csv) | 1,758 | 719 | 0 | 2,477 | 1,393 | [3,656](../../../data/X6/modular/gv_coordinates.csv) | [Factors](../../../data/X6/modular/gv_factors.csv) |
| [X8](../../../data/X8/modular/gv_polar.csv) | 994 | 197 | 0 | 1,191 | 681 | [1,977](../../../data/X8/modular/gv_coordinates.csv) | [Factors](../../../data/X8/modular/gv_factors.csv) |

Each entry below gives the **numerical positions / total polar positions**. The last three columns count independent inputs with lower ranks held fixed. Differences between unfilled positions and inputs are modular pivots. No unknown input is set to zero.

| Rank | [X5](../../../data/X5/modular/gv_summary.csv) | [X6](../../../data/X6/modular/gv_summary.csv) | [X8](../../../data/X8/modular/gv_summary.csv) | X5 inputs | X6 inputs | X8 inputs |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 7 / 7 | 4 / 4 | 4 / 4 | 0 | 0 | 0 |
| 2 | 36 / 36 | 19 / 19 | 14 / 14 | 0 | 0 | 0 |
| 3 | 58 / 96 | 30 / 44 | 21 / 32 | 37 | 13 | 10 |
| 4 | 121 / 241 | 52 / 105 | 31 / 65 | 117 | 53 | 33 |
| 5 | 248 / 475 | 94 / 197 | 48 / 117 | 225 | 101 | 68 |
| 6 | 440 / 923 | 169 / 378 | 81 / 203 | 479 | 206 | 122 |
| 7 | 697 / 1,549 | 267 / 608 | 131 / 333 | 848 | 338 | 200 |
| 8 | 1,095 / 2,595 | 419 / 1,014 | 196 / 519 | 1,494 | 595 | 320 |
| 9 | 1,590 / 3,928 | 593 / 1,497 | 282 / 774 | 2,332 | 901 | 489 |
| 10 | 2,227 / 5,961 | 830 / 2,283 | 383 / 1,121 | 3,729 | 1,449 | 735 |

## Which recursion is used

The [direct integration and GV expansion in Section 3 of arXiv:2301.08066](https://arxiv.org/pdf/2301.08066#page=20) give a positive-degree generating series. The separate [equation (4.12) in Section 4.2](https://arxiv.org/pdf/2301.08066#page=28) is derived by summing wall contributions. Its inversion in that range isolates an Abelian D4 invariant. We do **not** use (4.12), its inversion, any D4 wall formula, or the PT and boundary tables. The GV calculation below would still need additional geometric information to control surface objects outside the tested presentations.

Use the signed variable $t$ and the formal degree variable $Q$. With $n_{g,d}$ the GV integers, define
$$
 \log Z=\sum_{d,m\ge1,\,g\ge0}
 \frac{n_{g,d}}m Q^{md}(-1)^{g-1} t^{m(1-g)}(1-t^m)^{2g-2}.
$$
The **additional identification** is that $B_d(i)=(-1)^{P_d}[Q^d t^{i-P_d}]Z$ gives the point-reduced factors in the [incidence formula](INCIDENCE.md#test-and-formula). This identification requires a hypothesis on the local curve weights beyond modularity. The free point series enters only once in the D4 convolution. For example $B_1(i)=(i+1)n_{0,1}$.

Set $Z_0=1$ and $L_a=a[Q^a]\log Z$. The derivative identity gives $d Z_d=\sum_{a=1}^d L_a Z_{d-a}$. In shifted coordinates the convolution starts at $P_d-P_a-P_{d-a}\ge0$. Each division is checked for integrality. A separate calculation builds the Laurent coefficients of the logarithm at multiplicity one, forms the Euler product by integer binomial expansion, and compares **all** coefficients at losses 0–128, including the tail unused by the surface test. No beyond-range vanishing is assumed for $B$.

### Input provenance

Only `GV_X5.csv`, `GV_X6.csv` and `GV_X8.csv` in [the data archive](../../../data/GV%26PT) are used as external series. Records with `method=wall` are skipped before the value is parsed. The cap $g\le P_d+1$ comes from the genus calculation. The input tags describe archive provenance. We have not audited how every integration constant or published [CYCLOPS](https://arxiv.org/abs/2612.02600) number was first determined. Anyone requiring independence from all indirect uses of wall crossing should use [the geometric calculation](BOUNDARY.md).

| Model | Degrees | GV rows read within bound | Top entries supplied by geometry | Earlier comparisons | Shared inputs supplied |
|---|---:|---:|---:|---:|---:|
| [X5](../../../data/X5/modular/gv_sources.csv) | 1–24 | 629 | 19 | 681 agree, 3 differ | 625 |
| [X6](../../../data/X6/modular/gv_sources.csv) | 1–14 | 233 | 0 | 442 agree | 202 |
| [X8](../../../data/X8/modular/gv_sources.csv) | 1–9 | 103 | 0 | 296 agree | 71 |

On X5 the 19 skipped entries inside the range are supplied **only** by the previously calculated $B$ at the required loss. The connected coefficient on that diagonal has multiplier $\pm1$. The losses used are 0 at degrees 20 and 21, 0–2 at degree 22, 0–4 at degree 23 and 0–8 at degree 24. These are inputs, excluded from the comparison totals. The test stops on a missing diagonal without an independent input. Agreement with a connected series can involve common lower data, so the counts serve as internal checks.

## X5 discrepancies

| Degree | Loss | Geometric input | From the GV series | Difference |
|---:|---:|---:|---:|---:|
| 6 | 3 | −3,114,841,158,125 | −3,111,341,190,625 | 3,499,967,500 |
| 13 | 3 | 2,175,747,553,436,250 | 2,175,677,447,038,750 | −70,106,397,500 |
| 17 | 3 | 4,351,424,504,537,500 | 4,351,425,496,412,500 | 991,875,000 |

The last two differences match the [fibre sign calculation](SUPPORT_SIGN.md) exactly. The degree-six discrepancy concerns the [conditional three-mark chart](QUINTIC_SIX.md). The archive value $n_{3,6}=3\,156\,446\,162\,875$ also occurs in [Klemm’s earlier Table 1](https://www.mpim-bonn.mpg.de/webfm_send/12#page=4). This test does not identify which geometric weight is missing.

[The difference file](../../../data/X5/modular/gv_differences.csv) compares the full GV substitution with retaining the disputed geometric inputs while filling the other shared factors. It includes 54 already numerical positions and 1,500 newly evaluated positions. Nine of the former are fixed constants in the original modular data. Before reusing any X5 modular expression at rank six or higher, include the fixed shifts from `read_boundary.fixed_shifts(src,r)` and use the corresponding lower-rank periods. Substituting free coordinates alone would mix conventions. All 54 earlier values remain available in the geometric branch. The term files `gv_pieces.csv` show each signed contribution on new or revised rows. The rational multicover is recomputed wherever all its lower integer inputs are known.

## Reproduce

In `code/python/msw_modular` run the following with assertions enabled. The published `boundary_` files can be used directly.

```sh
python gv_specialize.py --dest output
python read_boundary.py X5 10 --prefix gv --numeric
python read_boundary.py X6 8 --prefix gv --degree 4
```

The command generates a separate set of `gv_` tables. A missing coefficient remains a blank field. The model parameter on the generators is the intersection number `--k 5`, `--k 3` or `--k 2` for X5, X6 or X8 respectively.
