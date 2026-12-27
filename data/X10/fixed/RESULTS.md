# X10 fixed-polarization calculation through rank 10

[Geometric poles](fixedgeo_poles.csv) · [GV-assisted poles](fixedgv_poles.csv) · [Comparison](closure_comparison.csv) · [Cubic reflection](REFLECTION.md) · [Rank four without GV](FOLD.md) · [Higher grades](MULTI.md) · [Rank five](FIVE.md) · [Grade seven](SEVENTH.md) · [Grades eight and nine](NEXT.md) · [Read a coefficient](../../../code/python/x10_fixed/REPRODUCE.md)

**Ranks one through four close conditionally without GV inputs. Ranks five through ten remain incomplete.** Fixed geometric inputs give numerical values for **508 of 970** polar entries. With GV data the count rises to **616 of 970**. Both totals include 111 zeros. Neither run imports a wall-crossing formula or a spectrum obtained by changing stability conditions. The signed fixed-flag identities and virtual section relation require further justification.

## What changed

The [leading degree-eleven pencil count](NEXT.md#the-first-degree-eleven-term) gives $W_{11,31}=660$ and recovers four more primitive coefficients with no GV input. These are $(7,3,12)$, $(9,2,21)$, $(10,0,29)$ and $(10,1,26)$. All four agree with the previously computed GV-assisted values.

The [geometric rank-four calculation](FOLD.md) supplies both remaining grade-seven poles. A new section equation fixes the first nonpolar middle coefficient. Its slope of −22 in the last unknown polar coordinate determines the final pair at grade eight. All 26 rank-four poles agree with the separate GV-assisted solve. The [multiple-point calculation](MULTI.md) gives grades 8–12 at rank six in geometry, continuing through 14 with GV. The GV branch also reaches grades 18–19 in the neutral rank-eight sector and 33–37 in the middle rank-ten sector. The [last two grades](NEXT.md) test a second square at a smaller radius.

The [fixed-slope reflection test](REFLECTION.md) determines the cubic coefficient at loss seven as **1,753,507,272,482,528**, using geometric inputs through loss six. With the quotient and connected-curve hypotheses it reproduces the entire [cubic tail](reflection_cubic.csv) and the degree-four and degree-five counts at losses nine and eleven. The isolation run reads no period data. The calculations were developed with earlier comparison data available.

The [one-point matrices](SQUARE.md) give additional primitive indices at (6, 3, 7), (8, 0, 17) and (10, 5, 32). The last uses period curves. All eight [tests of the smaller factors](square_tests.csv) agree. The underlying stability, saturation and virtual weight assumptions remain conditional.

The [width-five calculation](FIVE.md) reaches grade 10 in the neutral rank-five sector and grade 6 in each charged sector. It determines seven additional positions in both branches. The revised primitive index at $(5,2,5)$ is **−1,543,373,446**, six below the earlier determinant. All [six degree-15](higher_15.csv) and [five degree-23](higher_23.csv) checks agree. A [stronger restriction test](SEVENTH.md) and direct subspace counts now also give grade 7 in both charged sectors. The new [degree-23 equation](seventh_check.csv) and [degree-26 equations](seventh_26.csv) agree. The [next two neutral positions](fold_five_poles.csv) use GV curves. The [next charged calculation](NEXT.md) gives grades 8 and 9 in both branches. With GV, the four remaining rank-five poles are at grades 10 and 11 in the two charged sectors. The [width-four calculation](FOUR.md) independently recovers the charged rank-four grade-six coefficient without period data. Its two additional ordinary counts extend the geometry calculation at ranks nine and ten.

The [equal-section calculation](MIDDLE.md) determines the whole rank-four middle sector without any rank-four coefficient as input to that step. It revises the primitive index at degree representative 2 and grade 5 from 700,207,172,341 to **700,200,232,306**. The [degree-26 test](CLOSURE.md) then fixes both remaining end coefficients, agreeing exactly with two [earlier proposals](FRONTIER.md). The incompatibility recorded there applies to the older middle-sector value. This revision also changes (10, 2, 35) by −16,947,565,470. See the [full list of GV-assisted updates](closure_updates.csv).

The [rank-four expansion](closure_rank4_j256.csv.gz) gives every representative through grade 256, including each of the four mock contributions, the modular part, rational index and primitive index. It uses the geometric polar solution and a separate reconstruction from the [25 modular coefficients](closure_modular.csv) and the Jacobi kernels. The overlap with the polynomial calculation consists of 195 exact matches.

## Coverage

The indices use 35 charge-conjugation representatives. The starting 299 entries come from prior fixed-geometry calculations. The [direct table](../X10.csv) is a separate snapshot and overlaps these data. Each free count is the number of integer inputs after imposing that branch's modular relations. A blank means unknown. A printed zero is a numerical prediction.

| Rank | Polar | Start | Geometry | Free in geometry | With GV | Open with GV | Free with GV |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 2 | 2 | 2 | 0 | 2 | 0 | 0 |
| 2 | 7 | 7 | 7 | 0 | 7 | 0 | 0 |
| 3 | 11 | 11 | 11 | 0 | 11 | 0 | 0 |
| 4 | 26 | 15 | 26 | 0 | 26 | 0 | 0 |
| 5 | 37 | 16 | 31 | 6 | 33 | 4 | 4 |
| 6 | 71 | 24 | 39 | 31 | 41 | 30 | 29 |
| 7 | 98 | 31 | 49 | 48 | 51 | 47 | 46 |
| 8 | 165 | 49 | 83 | 81 | 96 | 69 | 68 |
| 9 | 217 | 59 | 109 | 107 | 133 | 84 | 83 |
| 10 | 336 | 85 | 151 | 184 | 216 | 120 | 119 |
| **All** | **970** | **299** | **508** | **457** | **616** | **354** | **349** |

The [geometric ranges](fixedgeo_ranges.csv) and [ranges with GV](fixedgv_ranges.csv) give the last contiguous grade and the first gap for each series. At rank 10 the last contiguous grades with GV are 34, 35, 35, 34, 35, 37 in order of degree representative 0 through 5. All six sectors are polar through grade 55. In the same order the geometry-only calculation reaches grades 29, 26, 26, 23, 19, 22. The [first missing curve inputs](fixedgeo_missing.csv) are recorded for 96 attempted evaluations. A first missing input identifies where that evaluation stops. Further data may be needed after it is supplied.

The [curve input trace](curve_demands.csv) records 1,193 distinct missing curve coefficients across those 96 evaluations. Exactly five evaluations use only [one additional input](curve_single.csv). The degree-four coefficient at loss 10 is read in 90 evaluations. A read need not imply a nonzero net contribution. For each single-input case the recorded change from zero to one predicts the result at minus one, two and the period value. These are sensitivity tests, with no change to the geometric input ledger. To reproduce both files, run [curve_demands.py](../../../code/python/x10_fixed/curve_demands.py) with the path to the rebuilt X10-precise/fixed directory.

## What agrees, what remains in dispute

All **508 shared polar entries agree**, including 209 entries beyond the common starting data. A further 108 are numerical only with GV. The [position comparison](closure_comparison.csv) also records a sensitivity test that puts back just the earlier cubic tail. That substitution changes 47 results on the expanded domain. The [curve comparison](closure_curve_check.csv) has 1,646 overlaps, all equal. The earlier cubic values were lower by $1440(i-6)$ for losses 7 through 50. The present agreement tests the new geometric identity but does not establish the precise stratum responsible for the earlier discrepancy.

The [ordinary checks](closure_tests.csv) include all 56 tested fixed Euler counts. Agreement with a GV-derived value can reflect common inputs. The [independent run log](geometry_inputs_used.csv) lists the external data opened by the geometry-only run. The code archive contains earlier case files and the new calculations. For older methods consult [the case index](new_poles.csv), [endpoint geometry](ENDPOINT.md), [section counts](SECTIONS.md) and [the earlier degree-26 reduction](BOUNDARY.md). Those files preserve earlier predictions where the calculations differ.

## Coefficients through grade 64

Each compressed file contains 2,275 exact formulas covering all representative sectors. Entries include primitive and rational indices. Both branches fix all 520 coefficients at ranks one through four. Unknowns are integer coordinates, with no implicit values assigned.

| Inputs | Numerical | Symbolic | Free coordinates | Formulas | Index |
|---|---:|---:|---|---|---|
| Fixed geometry | 982 | 1293 | [457 inputs](fixedgeo_inputs.json) | [JSON Lines, gzip](fixedgeo_through64.jsonl.gz) | [CSV](fixedgeo_index64.csv) |
| With GV | 1090 | 1185 | [349 inputs](fixedgv_inputs.json) | [JSON Lines, gzip](fixedgv_through64.jsonl.gz) | [CSV](fixedgv_index64.csv) |

## How much nonpolar data could close the gaps?

The [nonpolar calculation](NONPOLAR.md) tests each rank with all smaller ranks fixed. At rank five the GV-assisted solution has four open polar coordinates. Its first four nonpolar indices would fix them. They must satisfy one explicit congruence. The [154 further relations](nonpolar_predictions5.csv) express all remaining rank-five nonpolar coefficients through grade 64 in terms of those four. With geometry alone the corresponding counts are six and 152.

At rank ten all 54 nonpolar positions through grade 64 together would still leave 65 free parameters with GV, or 130 without GV. The [exact response matrices](nonpolar_matrix.jsonl.gz) reach full rank at grades 75 and 86 respectively. This is a test of differences with lower data held fixed. The new matrices do not supply the missing observations or the absolute offsets beyond grade 64.

## Information from the worldsheet

The worldsheet organizes flux, continuum and anomaly terms and constrains the modular ambiguity. It relates polar data to nonpolar descendants. An integer coefficient alone does not resolve its constituent contributions. The [rank-four reconstruction](CLOSURE.md) displays this distinction explicitly. The compact sector still needs input. The selected worldsheet completion and the correspondence of signed fixed flags with rational MSW coefficients are hypotheses. The [method](METHOD.md) explains the assumptions and the general triangular system.

The inversion in [Alexandrov, Feyzbakhsh, Klemm, Pioline and Schimannek, section 4.2](https://arxiv.org/pdf/2301.08066#page=28) treats divisor rank one and uses wall crossing. Allowing GV coefficients alone does not turn it into a higher-rank recursion without that step. The [separate conditional inverse](inversion_inverse.jsonl.gz) has 859 rows. Its invertibility is checked, but applying it requires the remaining curve data and the fixed-incidence identities. Previous geometric calculations and period comparisons informed the hypotheses. The agreement should be interpreted as a consistency check with that prior information.
