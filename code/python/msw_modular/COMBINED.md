# Polar coefficients through rank ten

[Correction and review](TWIST.md) · [High-degree tests](OUTER_AXES.md) · [Generator](combined.py) · [Reader](read_dual.py) · [Two orientations](DUAL.md) · [Extra X5 cubic](QUINTIC_TWO.md) · [Extra X6 and X8 cubics](FRAMED_THREE.md) · [Degree four on X5](CUBIC_DEGREE_FOUR.md) · [Degree two on X5](CUBIC_COMMUTING.md) · [One point on the X5 pencil](PENCIL_POINT.md) · [Alternating forms on X5](ALTERNATING.md) · [Two points on the pencil](TWO_POINTS.md) · [Further degree-two frames on X5](TWO_CURVE_FRAMES.md) · [Marked graph on X8](GRAPH_MARK.md) · [Line and conic quotients on X8](OCTIC_QUOTIENTS.md) · [Degree three on X5](THIRD_EQUAL.md) · [Degree-two tests](CUBIC_DEGREE_TWO.md) · [Neutral extensions](NEUTRAL_FRAMES.md) · [Charged extensions](CHARGED.md) · [Line lifts](LINE_AXES.md) · [Higher quotient degrees](FURTHER_AXES.md) · [Cutting by two planes](NEAR_QUADRIC.md) · [Modular reconstruction](README.md)

An [exploratory X6 calculation](SEXTIC_PENCIL.md) tests two possible values at rank three, degree three and grade seven. The tables here keep that coordinate free because its boundary weight remains open.

The [X8 revision log](OCTIC_GLOBAL.md) records three changes from counting cubic supports on several planes and their induced cover terms.

The geometric interpretation of these files is conditional on the signed incidence and support assumptions in the linked notes. Each table contains **all positions**, with a status distinguishing numbers, equations and gaps. The GV option uses no wall-crossing formula. The [negative-twist audit](TWIST.md) supersedes the individual calculation files. After the [rank-two section tests](TWIST_SECTIONS.md) and [third-twist test](TWIST_CUBIC.md), the four remaining rank-seven entries use the [cubic matrix boundary assumption](SEPTIC.md). Use `--without-septic-frames` to leave them free, giving 13,143 numerical positions with GV. The [two normalized sources](PAIRED_AXES.md) supply 179 further equations at ranks seven through ten. The [endpoint twists](ENDPOINT_AXES.md) add another 213. The [short quadric count](QUADRIC_CUTS.md) adds 30 numerical X5 positions with GV and revises eight. The [extended GV relations](GV_UPPER.md) remove 18 more curve inputs. The [cubic boundary](CUBIC_CAP.md) supplies 51 further numbers with GV and leaves no curve inputs in the X6 polar equations. [Restriction and endpoint checks](SPLIT_AXES.md) give 12 further conditional numbers with GV. The [degree-35 matrix count](MIXED_CUBIC.md) gives another 15 on X5. The [projection and section bounds](PREFIX_CUTS.md) give 21 more X5 entries with GV and 24 curve equations across X5 and X6. The [residual cubic links](LINKED_CUBIC.md) give three more conditional X5 numbers at rank ten. The [shorter residuals](RESIDUAL_PENCILS.md) give 26 new numerical positions in geometry and three additional X5 numbers in the GV branch. The [marked pencils and unique quadrics](QUADRIC_INTERVAL.md) add 44 numerical entries in geometry. The [overlap correction](QUADRIC_OVERLAP.md) supplies another 37 at ranks seven through ten. The [residual nets](RESIDUAL_NETS.md) supply 27 more entries including four at rank three. The [degree-four mark and pencil count](OCTIC_FOURTH.md) contributes 21 more on X8.

| Threefold | Geometry only | With GV | Rank summaries | Rank-three family without GV | Rank-three family with GV |
|---|---:|---:|---|---|---|
| X5 | [4,520](../../../data/X5/modular/combined_polar.csv) | [8,354](../../../data/X5/modular/combined_gv_polar.csv) | [Geometry](../../../data/X5/modular/combined_summary.csv) · [GV](../../../data/X5/modular/combined_gv_summary.csv) | [28 inputs](../../../data/X5/modular/modular_form_r3_combined.csv) | [24 inputs](../../../data/X5/modular/modular_form_r3_combined_gv.csv) |
| X6 | [1,829](../../../data/X6/modular/combined_polar.csv) | [3,242](../../../data/X6/modular/combined_gv_polar.csv) | [Geometry](../../../data/X6/modular/combined_summary.csv) · [GV](../../../data/X6/modular/combined_gv_summary.csv) | [11 inputs](../../../data/X6/modular/modular_form_r3_combined.csv) | [10 inputs](../../../data/X6/modular/modular_form_r3_combined_gv.csv) |
| X8 | [1,056](../../../data/X8/modular/combined_polar.csv) | [1,551](../../../data/X8/modular/combined_gv_polar.csv) | [Geometry](../../../data/X8/modular/combined_summary.csv) · [GV](../../../data/X8/modular/combined_gv_summary.csv) | [8 inputs](../../../data/X8/modular/modular_form_r3_combined.csv) | [5 inputs](../../../data/X8/modular/modular_form_r3_combined_gv.csv) |

## Coverage and ambiguity

The first three data columns show **numerical from geometry / numerical with GV / total polar positions**. The other columns give the number of new independent inputs at that rank, **geometry / with GV**, after accounting for the earlier ranks. All counts use folded charge and strictly negative powers of $q$.

| Rank | X5 | X6 | X8 | X5 inputs | X6 inputs | X8 inputs |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 7/7/7 | 4/4/4 | 4/4/4 | 0/0 | 0/0 | 0/0 |
| 2 | 36/36/36 | 19/19/19 | 14/14/14 | 0/0 | 0/0 | 0/0 |
| 3 | 67/71/96 | 32/33/44 | 23/26/32 | 28/24 | 11/10 | 8/5 |
| 4 | 131/131/241 | 54/54/105 | 31/31/65 | 107/107 | 51/51 | 33/33 |
| 5 | 239/292/475 | 99/108/197 | 52/53/117 | 223/181 | 96/87 | 64/63 |
| 6 | 375/558/923 | 160/211/378 | 90/99/203 | 455/361 | 194/164 | 109/104 |
| 7 | 523/935/1549 | 213/353/608 | 133/167/333 | 808/610 | 326/252 | 186/164 |
| 8 | 761/1449/2595 | 311/553/1014 | 180/261/519 | 1398/1140 | 561/461 | 304/255 |
| 9 | 1008/2075/3928 | 395/794/1497 | 232/375/774 | 2196/1824 | 839/700 | 462/396 |
| 10 | 1373/2800/5961 | 542/1113/2283 | 297/521/1121 | 3493/3041 | 1342/1166 | 679/597 |

Geometry gives **7,405** numerical positions, including 2,839 nonzero entries. With GV the counts are **13,147** and 8,581. Both tables include 4,566 zeros and 61 dependent modular positions. The geometry branch has 5,943 polynomial positions in 2,240 curve directions. The optional GV branch has 201 in 63 directions. Each branch also has 11,733 free index coordinates. Thus the implemented conditions leave 13,973 or 11,796 independent inputs respectively over the rationals, counting shared curve directions just once.

The [rank-one and rank-two functions](low/README.md) give all orders subject to the earlier hypotheses. Rank three is the first obstruction on all three hypersurfaces. Each exact rank-three family includes the mock modular completion. Choosing an arbitrary origin for it would give numerical Fourier coefficients without determining the physical indices. The files retain the free variables. The [combined reader](read_cubic_lifts.py) accepts `--mode combined` and `--mode combined_gv`. The [independent check](low/check_combined.py) reconstructs the homogeneous coefficients from the polar system for each model.

The [length-one pencil](PENCIL_POINT.md), [alternating matrices](ALTERNATING.md), [degree-two frames](TWO_CURVE_FRAMES.md), [two-point calculation](TWO_POINTS.md) and [equal widths](THIRD_EQUAL.md) each add one conditional equation on X5. Their signed corrections require additional hypotheses. The options `--without-pencil`, `--without-alternating`, `--without-two-curve`, `--without-two-points` and `--without-third-equal` omit them independently. Dropping all five leaves 13,139 numerical positions after GV and 29 free X5 rank-three indices. The geometry-only count of numerical positions stays the same. The [marked graph](GRAPH_MARK.md), [line and conic quotients](OCTIC_QUOTIENTS.md) and [middle charge](OCTIC_MIDDLE.md) each give a conditional equation on X8. Use `--without-graph-mark`, `--without-quotients` and `--without-octic-middle` to omit them, returning to eight free X8 rank-three inputs with GV.

## What the recursion contributes

The inversion in [Alexandrov, Feyzbakhsh, Klemm, Pioline and Schimannek, Section 4.2](https://arxiv.org/pdf/2301.08066#page=28) uses wall crossing and treats the rank-one problem. It is excluded here. The [GV series calculation](GV_RECURSION.md#which-recursion-is-used) instead uses logarithmic differentiation and an independent product check. It specializes the curve factors of the fixed-polynomial equations. See [the input ranges](DUAL.md#optional-gv-series) for the first missing connected terms, excluded source rows and inferred inputs. The [recursion across partially known genera](GV_AFFINE.md) expresses some of the residual curve factors in terms of fewer inputs. Even supplying every curve factor would leave 11,733 free indices in the present equations.

The geometric tests include [charged extensions](CHARGED.md), [height tests](CHARGED_HEIGHT.md), [additional projection bounds](COMMUTING.md), [line lifts](LINE_AXES.md), [higher quotient degrees](FURTHER_AXES.md), [unstable restrictions](RESTRICTION_AXES.md), [two-plane cuts](NEAR_QUADRIC.md), [the quadric and line](QUADRIC_LINE.md), [forced cuts](FORCED_AXES.md), [filtered maps](FILTERED_AXES.md), [larger neutral slices](NEUTRAL_CUTS.md), [ordinary rank two](ORDINARY_AXES.md), [hyperplane sections](SECTION_AXES.md) and [high-degree auxiliaries](OUTER_AXES.md). Earlier counts in those notes refer to their own stage of the calculation.

All geometric entries survive the GV substitution unchanged, including the [revised X5 conventions](DUAL.md#scope-and-signs). The two calculations share inputs and assumptions. Agreement is a consistency check.

## Using the files

The `j` column is an integer grade within the charge sector. `q_power` includes the rational shift. `Omega` is the integer index, `multicover` the contribution from proper divisors and `bar_Omega` their sum. A blank is unknown. Some multicover columns can be filled before the corresponding index is known.

* `numeric` gives the actual number under the indicated assumptions.
* `polynomial` uses a shared curve factor. The original terms are in `dual_terms.csv`. Omit the marked rows on [X5](../../../data/X5/modular/combined_replaced.csv), [X6](../../../data/X6/modular/combined_replaced.csv) and [X8](../../../data/X8/modular/combined_replaced.csv) when using that file for the geometric branch and use any surviving replacements in `combined_extra_terms.csv`. The same file contains the added equations. Exclude `*_review_terms.csv`. The residual GV equations are in `combined_gv_extra_terms.csv`, with empty tables on X6 and X8.
* `input` is a free integer in the system through that rank.
* `dependent` is a modular pivot. Its `witness` file gives a same-rank input with nonzero response. Each pivot therefore still depends on an unresolved index.

The [assignment reader and fixed X5 corrections](FIXED_DELTA.md) evaluate all 25,142 polar positions through rank ten at any complete assignment, with multicover and input checks. The [variation test](ten_check.py) checks the dependence on the remaining rank-ten indices. See also the [rank-ten pivot families](TEN.md).

The `coordinates` files give raw variables. To use a reduced basis through rank `r` take all index coordinates up to that rank plus exactly the rows of `basis` with `through=r`. The code checks the elimination at each truncation. For the X5 modular origin include the nine fixed shifts in `read_dual.shifts` as described in [the sign notes](DUAL.md#scope-and-signs). Unchanged polynomial terms and shifts are shared with the earlier files in the same directory.

Run in `code/python/msw_modular` with the earlier tables installed. The first two commands read data. The third recomputes both tables from the saved individual calculations, checks simultaneous substitution and verifies the coordinate systems.

```sh
python -B read_dual.py X6 10 --combined --degree 0 --numeric
python -B read_dual.py X5 3 --combined --gv --basis
python -B combined.py --gv --verify
```

The default applies the [correction](TWIST.md). Use `--without-terminal-axes` to omit the final four rank-nine equations. Use `--without-linked-cubic` to recover d7228f7. Use `--without-prefix-cuts` to omit both subsequent steps and recover 97fe65a. Use `--without-mixed-cubic` to recover 68f336a. Also pass `--without-split-axes` to recover d5c3396. Keep these switches and add `--without-cubic-cap` to recover a94a254 or `--without-quadric-cuts` for the data at 8c89f96. Use `--without-gv-upper` to omit only the GV relations above degrees 35 and 27. Use `--before-twist` for historical proposals only, in a separate directory. Add `--without-outer-axes` to reproduce the e0d1b8e release. Use `--without-gv-affine` to remove the partial GV recursion. Use `--without-section-axes` to omit the section and unit denominator tests. Use `--without-ordinary-axes` to omit the ordinary rank-two refinement. Pass `--without-neutral-cuts` to omit the enlarged neutral tests. Keep this switch and pass `--without-filtered-axes` to omit the final Chern and projection tests. Pass `--without-forced-axes` to omit the forced cuts and their refinements. Also pass `--without-quadric-line --without-near-quadric` to reproduce the restriction calculation before the refined curve bounds. Keep these switches and add `--without-restriction-axes` to recover the earlier positive quotient calculation. Use `--without-further-axes` to recover the line calculation. Use `--without-line` to omit all four sets of extra presentations and the associated degree-28 reduction. Combine with `--without-two-curve --without-two-points --without-graph-mark --without-quotients --without-third-equal --without-octic-middle` when reproducing earlier candidates. Omit `--gv` to use the geometric inputs alone. The optional `--dest` places regenerated files under a fresh directory. When using that output separately, pass the original table directory as `base` to `read_dual.inputs`.
