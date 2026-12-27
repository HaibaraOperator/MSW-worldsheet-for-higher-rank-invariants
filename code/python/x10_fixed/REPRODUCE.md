# Reproducing the X10 extension

[Results and data](../../../data/X10/fixed/RESULTS.md) · [Mathematical conventions](../../../data/X10/fixed/METHOD.md) · [Complete source and case notes](calculation.zip)

## Read a coefficient

Run from the repository root using Python 3.10 or newer. The reader and checker use the standard library. The default branch is endpoint, the updated geometric calculation. The name geometric retains the preceding inputs. Branch gv incorporates both degree-26 equations.

~~~sh
python code/python/x10_fixed/coefficients.py 4 1 5
python code/python/x10_fixed/coefficients.py 4 1 5 --branch geometric
python code/python/x10_fixed/coefficients.py 4 1 5 --branch gv
python code/python/x10_fixed/coefficients.py 4 1 8 --branch gv
python code/python/x10_fixed/coefficients.py 4 2 6 --branch gv130 --set t_4_2_6=-1
python code/python/x10_fixed/coefficients.py 4 2 6 --branch gv --set s_4_2_6=0
python code/python/x10_fixed/coefficients.py 10 0 34 --branch gv --rational
python code/python/x10_fixed/coefficients.py 10 5 64 --branch gv --summary
python code/python/x10_fixed/verify.py --matrix
~~~

The arguments are rank, charge-conjugation representative and absolute grade above the sector prefactor. The grade-five examples give 154401569088, 154401045614 and 154401569088. The [terminal count](../../../data/X10/fixed/ENDPOINT.md) explains the update. The grade-eight example returns a polynomial. In the intermediate two-parameter family $t=-1$ gives $X=-16$. With both degree-26 equations, $s=0$ gives $X=830$. These are illustration values only. No default value is assigned to an unknown.

To supply several integers, copy the relevant template from [endpoint inputs](../../../data/X10/fixed/endpoint_inputs.json), [earlier geometric inputs](../../../data/X10/fixed/extended_inputs.json), [inputs with GV](../../../data/X10/fixed/refined_inputs.json) or [the first reduction](../../../data/X10/fixed/constrained_inputs.json), replace any subset of the nulls by JSON integers and append the option --inputs followed by the file path. Unknown names, attempts to override fixed coordinates and floating-point inputs are rejected.

## Data conventions

The files endpoint_poles.csv, extended_poles.csv and gv_poles.csv list all 970 polar positions. State input means a conditional numerical value. State dependent marks a modular pivot. The remaining rows are marked free before the two degree-26 reductions. In the gv branch use refined_index64.csv, refined_rank4.csv and refined_inputs.json for the resulting coordinate system. The three affine entries replace the old free coordinates at rank 4, degree 2, grades 6 and 7, and degree 0, grade 8. In branch gv130 use the constrained files with two rank-four coordinates.

Each compressed coefficient file is newline-delimited JSON. The keys Omega and bar_Omega give the primitive and rational polynomials. The term 1 is constant, an empty sum is zero, products use an asterisk and binom2_x means $x(x-1)/2$. Coefficients are exact decimal integer or fractional strings. Names beginning with Omega represent primitive inputs. The name s_4_2_6 represents the final integer parameter, and t_4_2_6 is the earlier parameter in the [degree-26 lattice](../../../data/X10/fixed/BOUNDARY.md).

The checker verifies all sector keys and exponents, the Euler charges, integral primitive polynomials, multicover sums, branch totals, signed pieces, rank-four equations and both integral solutions. Three signed evaluations verify the polynomial substitution exactly for all terms of degree at most two. With --matrix it also checks the rational inverse of every rank block by exact multiplication. Assertions must be enabled.

## Rebuild from the supplied inputs

Extract [calculation.zip](calculation.zip) into a fresh directory, then follow RUN.md in that directory. The reference environment uses Python 3.12, python-flint 0.9.0 and SymPy 1.14.0. A separate run of geometry_only.py restricts data reads and generates the geometric series without the supplied period tables. The main run regenerates both geometric choices and the period calculation, the rank-four elimination, diagnostics and the full polynomial specialization.

The archive includes the earlier fixed polar ledger, modular basis tables, low-degree incidence profiles, the signed calculation scripts and case notes, and finite period tables. It treats those sources as inputs. Optional period regeneration requires considerably more time and disk space. The CYCLOPS routines are distributed with their MIT license in BCOV/LICENSE.

For the separate [failed higher-loss test](../../../data/X10/fixed/FRONTIER.md) run frontier_four.py after the rebuild. It makes no changes to the coefficient tables.

After rebuilding, compare CSV fields and decompressed JSON lines. The public geometric template filters out coordinates already assigned in the historical parameterization. The solve tables preserve intermediate signs and proper covers. For case details, look up the proof filename in new_poles.csv under X10-precise/fixed in the extracted archive.
