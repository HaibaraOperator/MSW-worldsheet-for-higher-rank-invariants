# Polar coefficients through rank ten

[Generator](combined.py) · [Reader](read_dual.py) · [Two orientations](DUAL.md) · [Extra X5 cubic](QUINTIC_TWO.md) · [Extra X6 and X8 cubics](FRAMED_THREE.md) · [Degree four on X5](CUBIC_DEGREE_FOUR.md) · [Degree two on X5](CUBIC_COMMUTING.md) · [One point on the X5 pencil](PENCIL_POINT.md) · [Alternating forms on X5](ALTERNATING.md) · [Degree-two tests](CUBIC_DEGREE_TWO.md) · [Neutral extensions](NEUTRAL_FRAMES.md) · [Charged extensions](CHARGED.md) · [Modular reconstruction](README.md)

The geometric interpretation of these files is conditional on the signed incidence and support assumptions in the linked notes. Each table contains **all positions**, with a status distinguishing numbers, equations and gaps. The GV option uses no wall-crossing formula.

| Threefold | Geometry only | With GV | Rank summaries | Rank-three family without GV | Rank-three family with GV |
|---|---:|---:|---|---|---|
| X5 | [4,424](../../../data/X5/modular/combined_polar.csv) | [7,236](../../../data/X5/modular/combined_gv_polar.csv) | [Geometry](../../../data/X5/modular/combined_summary.csv) · [GV](../../../data/X5/modular/combined_gv_summary.csv) | [31 inputs](../../../data/X5/modular/modular_form_r3_alternating.csv) | [27 inputs](../../../data/X5/modular/modular_form_r3_alternating_gv.csv) |
| X6 | [1,788](../../../data/X6/modular/combined_polar.csv) | [2,828](../../../data/X6/modular/combined_gv_polar.csv) | [Geometry](../../../data/X6/modular/combined_summary.csv) · [GV](../../../data/X6/modular/combined_gv_summary.csv) | [12 inputs](../../../data/X6/modular/modular_form_r3_extended.csv) | [10 inputs](../../../data/X6/modular/modular_form_r3_extended_gv.csv) |
| X8 | [1,017](../../../data/X8/modular/combined_polar.csv) | [1,387](../../../data/X8/modular/combined_gv_polar.csv) | [Geometry](../../../data/X8/modular/combined_summary.csv) · [GV](../../../data/X8/modular/combined_gv_summary.csv) | [10 inputs](../../../data/X8/modular/modular_form_r3_extended.csv) | [8 inputs](../../../data/X8/modular/modular_form_r3_extended_gv.csv) |

## Coverage and ambiguity

The first three data columns show **numerical from geometry / numerical with GV / total polar positions**. The other columns give the number of new independent inputs at that rank, **geometry / with GV**, after accounting for the earlier ranks. All counts use folded charge and strictly negative powers of $q$.

| Rank | X5 | X6 | X8 | X5 inputs | X6 inputs | X8 inputs |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 7/7/7 | 4/4/4 | 4/4/4 | 0/0 | 0/0 | 0/0 |
| 2 | 36/36/36 | 19/19/19 | 14/14/14 | 0/0 | 0/0 | 0/0 |
| 3 | 64/68/96 | 31/33/44 | 21/23/32 | 31/27 | 12/10 | 10/8 |
| 4 | 125/125/241 | 53/53/105 | 31/31/65 | 113/113 | 52/52 | 33/33 |
| 5 | 237/274/475 | 95/105/197 | 50/52/117 | 232/199 | 99/90 | 66/64 |
| 6 | 372/512/923 | 159/200/378 | 88/96/203 | 489/407 | 201/175 | 112/107 |
| 7 | 515/814/1549 | 210/314/608 | 128/156/333 | 846/731 | 337/291 | 192/175 |
| 8 | 746/1240/2595 | 303/490/1014 | 171/232/519 | 1485/1349 | 585/524 | 309/284 |
| 9 | 983/1739/3928 | 384/671/1497 | 223/329/774 | 2372/2181 | 891/823 | 477/442 |
| 10 | 1339/2421/5961 | 530/939/2283 | 287/450/1121 | 3776/3524 | 1429/1340 | 713/668 |

Geometry gives **7,229** numerical positions, of which 2,663 are nonzero. With GV the counts are **11,451** and 6,885. The same 4,566 positions are zero. Of 25,142 positions, the latter tables still have 13,617 independent inputs (13,585 index coordinates and 32 curve directions) and 61 dependent modular positions. The geometric tables alone have 14,862 independent inputs, including the shared curve directions. These are dimensions for the implemented conditions over the rationals. Additional geometry could impose more equations.

The [rank-one and rank-two functions](low/README.md) give all orders subject to the earlier hypotheses. Rank three is the first obstruction on all three hypersurfaces. Each exact rank-three family includes the mock modular completion. Choosing an arbitrary origin for it would give numerical Fourier coefficients without determining the physical indices. The files retain the free variables.

The [length-one pencil](PENCIL_POINT.md) and [alternating-matrix calculation](ALTERNATING.md) each add one conditional equation on X5. The options `--without-pencil` and `--without-alternating` omit them independently. Dropping both leaves 11,449 numerical positions after GV and 29 free X5 rank-three indices. The geometry-only count of numerical positions stays the same.

## What the recursion contributes

The inversion in [Alexandrov, Feyzbakhsh, Klemm, Pioline and Schimannek, Section 4.2](https://arxiv.org/pdf/2301.08066#page=28) uses wall crossing and treats the rank-one problem. It is excluded here. The [GV series calculation](GV_RECURSION.md#which-recursion-is-used) instead uses logarithmic differentiation and an independent product check. It specializes the curve factors of the fixed-polynomial equations. See [the input ranges](DUAL.md#optional-gv-series) for the first missing connected terms, excluded source rows and inferred inputs. The [charged extensions](CHARGED.md) add 251 equations. GV inputs give 206 further numerical entries using the [height tests](CHARGED_HEIGHT.md) and [additional projection bounds](COMMUTING.md). The other 45 equations involve 29 curve factors on X5 and three on X6. Supplying those would still leave 13,585 free index coordinates in this system.

All geometric entries survive the GV substitution unchanged, including the [revised X5 conventions](DUAL.md#scope-and-signs). The two calculations share inputs and assumptions. Agreement is a consistency check.

## Using the files

The `j` column is an integer grade within the charge sector. `q_power` includes the rational shift. `Omega` is the integer index, `multicover` the contribution from proper divisors and `bar_Omega` their sum. A blank is unknown. Some multicover columns can be filled before the corresponding index is known.

* `numeric` gives the actual number under the indicated assumptions.
* `polynomial` uses a shared curve factor. The original terms are in `dual_terms.csv`. The added equations are in `combined_extra_terms.csv`. The residual GV equations are in `combined_gv_extra_terms.csv`, with an empty table on X8.
* `input` is a free integer in the system through that rank.
* `dependent` is a modular pivot. Its `witness` file gives a same-rank input with nonzero response. Each pivot therefore still depends on an unresolved index.

The [assignment reader and fixed X5 corrections](FIXED_DELTA.md) evaluate the available expanded families, with multicover and input checks.

The `coordinates` files give raw variables. To use a reduced basis through rank `r` take all index coordinates up to that rank plus exactly the rows of `basis` with `through=r`. The code checks the elimination at each truncation. For the X5 modular origin include the nine fixed shifts in `read_dual.shifts` as described in [the sign notes](DUAL.md#scope-and-signs). Unchanged polynomial terms and shifts are shared with the earlier files in the same directory.

Run in `code/python/msw_modular` with the earlier tables installed. The first two commands read data. The third recomputes both tables from the saved individual calculations, checks simultaneous substitution and verifies the coordinate systems.

```sh
python -B read_dual.py X6 10 --combined --degree 0 --numeric
python -B read_dual.py X5 3 --combined --gv --basis
python -B combined.py --gv --verify
```

Omit `--gv` to use the geometric inputs alone. The optional `--dest` places regenerated files under a fresh directory. When using that output separately, pass the original table directory as `base` to `read_dual.inputs`.
