# Reproducing the X10 extension

[Results](../../../data/X10/fixed/RESULTS.md) · [Middle charge](../../../data/X10/fixed/MIDDLE.md) · [Rank-four reconstruction](../../../data/X10/fixed/CLOSURE.md)

## Read a coefficient

From the repository root use Python 3.10 or newer. The reader and checker require only the standard library. The arguments are rank, degree representative and grade. The default fixedgeo run uses the geometric section equations. The gv branch adds period data to the fixed-incidence calculation. Both choices are conditional.

~~~sh
python code/python/x10_fixed/coefficients.py 4 2 5
python code/python/x10_fixed/coefficients.py 4 1 8 --branch gv
python code/python/x10_fixed/coefficients.py 4 2 256 --branch gv --rational
python code/python/x10_fixed/coefficients.py 10 0 34 --branch gv --rational
python code/python/x10_fixed/coefficients.py 10 5 64 --branch gv --summary
python code/python/x10_fixed/verify.py --matrix
~~~

The first two commands give 700200232306 and 417290412595333424. Both branches support grades 0 through 64 at all ten ranks. In both current branches rank four also supports grades 65 through 256. The shared high-grade file is reconstructed from [the geometry-only solution](../../../data/X10/fixed/FOLD.md).

To specialize unknowns, copy [the geometric template](../../../data/X10/fixed/fixedgeo_inputs.json) or [the GV template](../../../data/X10/fixed/fixedgv_inputs.json). Replace any subset of the nulls by JSON integers and append --inputs followed by that path. Alternatively specify --set NAME=VALUE. Unknown names, attempts to override fixed coordinates and floating-point inputs are rejected.

## Data conventions

The two current tables fixedgeo_poles.csv and fixedgv_poles.csv include all 970 positions. State input indicates a conditional numerical value, dependent indicates a modular pivot, and free indicates an integer coordinate. The files ending in through64.jsonl.gz contain one JSON object per line. The keys Omega and bar_Omega give the primitive and rational polynomials. The term 1 is constant, an empty sum is zero, products use an asterisk and binom2_x means $x(x-1)/2$. Coefficients are exact strings. The [rank-four CSV](../../../data/X10/fixed/closure_rank4_j256.csv.gz) includes the four constituent mock terms and the modular part.

The earlier branches geometric and endpoint use the extended and endpoint files. The earlier GV branches gv130 and gv_open use the constrained and refined files. The [older degree-26 parameter](../../../data/X10/fixed/BOUNDARY.md) only applies to those historical branches. The calculation with the corrected middle sector has no free rank-four coefficient.

The checker verifies sector keys, exponents, Euler charges, primitive polynomials, covers, branch totals, signed terms, section identities, the effect of the degree-three curve tail, the degree-26 boundary response and the rank-four expansion. With --matrix it checks every block of the rational inverse by exact multiplication. Keep assertions enabled.

## Invert nonpolar data

See the [response matrices and checks](../../../data/X10/fixed/NONPOLAR.md) and [nonpolar.py](nonpolar.py). From this directory, run `python nonpolar.py 5 --branch gv` to print the four keys in the required input template. Given a filled file containing measured primitive indices, `python nonpolar.py 5 measurements.json --branch gv` returns four polar inputs for coefficients.py. The reader rejects nonintegral solutions. Use `--branch fixedgeo` for the six-key alternative.

For ranks 6 to 9 include `--lower lower.json` with assignments for all required free inputs of smaller ranks. For any rank, `--differences` instead accepts signed integer differences of two spectra with exactly the same lower data and fixed polar inputs. The result then consists of polar differences. Rank 10 requires this option because absolute offsets beyond grade 64 are unavailable. The reader uses the standard library at rank five and python-flint at higher ranks.

## Rebuild from the supplied inputs

Extract [calculation.zip](calculation.zip) into a fresh directory, then follow RUN.md in that directory. The reference environment uses Python 3.12, python-flint 0.9.0 and SymPy 1.14.0. A separate run of geometry_only.py restricts data reads and generates the geometric series without the supplied period tables. The main run regenerates both geometric choices and the period calculation, the rank-four elimination, diagnostics and the full polynomial specialization.

The archive includes the earlier fixed polar ledger, modular basis tables, low-degree incidence profiles, the signed calculation scripts and case notes, and finite period tables. It treats those sources as inputs. Optional period regeneration requires considerably more time and disk space. The CYCLOPS routines are distributed with their MIT license in BCOV/LICENSE.

The supplied Jacobi kernels through grade 256 allow a direct second computation from the 26 polar entries. Run closure_four.py after the rebuild to regenerate this expansion separately. The earlier diagnostic frontier_four.py is already included in the rebuild. Its historical assumptions differ from those used in the final calculation.

Compare CSV fields and decompressed records after rebuilding. The public templates retain only the null entries of the local parameterizations. Earlier case filenames are indexed in new_poles.csv. For the updated cases see equal-next.md, width-three-third.md and section-closure.md in X10-precise/fixed in the extracted archive.
