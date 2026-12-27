# How many later coefficients would determine the remaining poles?

[Combined hypotheses](COMBINED.md) · [Normalized theta basis](CUSP.md) · [Index calculation](order_rank.py) · [Curve calculation](order_curves.py) · [Exact inverse tests](order_solve.py)

Fix the lower-rank series and all hypotheses of the chosen branch. At rank $r$, let $n=\lfloor kr/2\rfloor+1$ be the number of folded sectors. In the table, one **order** $s$ means the $n$ entries with $s\leq\lambda_d+j<s+1$. Each entry is the coefficient at its own rational exponent. Order zero includes the term at exponent zero when present.

In all 24 cases the **minimum length of an initial block of complete nonnegative orders** needed for uniqueness is $\lceil D/n\rceil$, where $D$ is the dimension of the remaining rank-$r$ freedom in the indicated system over $\mathbb Q$. This assumes those coefficients are supplied separately and are compatible. A series computed with unknown inputs gives equations for the coefficients in terms of those inputs. It cannot supply the independent values. The same thresholds hold for the primitive and rational indices because proper divisors are fixed.

Each cell gives **geometry / optional GV / all curve factors fixed**. The last case holds the relevant curve values fixed even where they are currently unavailable. All branches use the same modularity and no wall-crossing equation.

| Model | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| X5 | 3 / 3 / 3 | 10 / 10 / 10 | 18 / 14 / 14 | 29 / 23 / 23 | 45 / 34 / 34 | 67 / 55 / 55 | 96 / 80 / 79 | 135 / 117 / 116 |
| X6 | 2 / 2 / 2 | 8 / 8 / 8 | 12 / 11 / 11 | 20 / 17 / 17 | 30 / 23 / 23 | 43 / 36 / 36 | 60 / 50 / 50 | 84 / 73 / 73 |
| X8 | 2 / 2 / 2 | 7 / 7 / 7 | 11 / 11 / 11 | 16 / 15 / 15 | 24 / 21 / 21 | 34 / 29 / 29 | 47 / 40 / 40 | 62 / 55 / 55 |

The [mixed-cubic equations](MIXED_MARKS.md) lower the geometric threshold on X6 at rank eight from 44 to 43 orders. The new 559-dimensional space uses exactly 43 orders of 13 sectors. The other thresholds stay the same, though the last sets of required sectors can change.

## Which coefficients suffice?

Take every sector in the first `before` orders, starting at zero. At order `before` take just the folded degrees in `last_sectors`. In terms of the CSV grade use $j=\lceil-\lambda_d\rceil+s$ with $\lambda_d$ the lead exponent from [common.py](common.py). The resulting $D$ coefficients determine the system. For example, on X5 at rank ten in the geometric branch take all 26 sectors in orders 0–133 and degrees 0–8 at order 134. This gives $3484+9=3493$ entries. In the optional GV branch the corresponding counts are $3016+24=3040$. At rank four on X8 use degrees **0 and 2** at order six. The exact matrix with degrees 0 and 1 instead has rank 31 out of 32.

| Model | Geometry and GV, sector lists | Fixed curve factors | Separate orders 0–999 | Inverse checks |
|---|---|---|---|---|
| X5 | [CSV](../../../data/X5/modular/order_curves.csv) | [CSV](../../../data/X5/modular/order_ranks.csv) | [CSV](../../../data/X5/modular/order_minors.csv) | [CSV](../../../data/X5/modular/order_solve_check.csv) |
| X6 | [CSV](../../../data/X6/modular/order_curves.csv) | [CSV](../../../data/X6/modular/order_ranks.csv) | [CSV](../../../data/X6/modular/order_minors.csv) | [CSV](../../../data/X6/modular/order_solve_check.csv) |
| X8 | [CSV](../../../data/X8/modular/order_curves.csv) | [CSV](../../../data/X8/modular/order_ranks.csv) | [CSV](../../../data/X8/modular/order_minors.csv) | [CSV](../../../data/X8/modular/order_solve_check.csv) |

At every rank 3–10, the map to **any one order** tested, from 0 to 999 separately, has full row rank even with all curve factors fixed. Thus each of the 280,000 individual Fourier positions tested can change when the undetermined MSW inputs vary. This says nothing about independent variation of all 1,000 orders at once. These are rank tests of homogeneous differences. The files do not assign physical numbers to those positions.

## Why the tests work

**Homogeneous columns.** At fixed lower ranks any difference is weakly holomorphic. In the normalized basis $U=\operatorname{diag}(q^{\alpha_d})F(q)$ of [CUSP.md](CUSP.md), $F(0)=I$. The exponent $\alpha_d$ is that of the last independent negative coefficient of row $d$. Put $\sigma_d=1$ if there is a dependent final pole in that sector, zero otherwise. A shift by order $s$ above the polar range corresponds to degree $s+1+\sigma_d$ in this row of $F$.

In both branches the pure index variables occupy the same terminal intervals of lengths $h_d$ among the independent poles, verified from the original rows and the two coordinate files. Their total over the ranks and models is 11,728. For a single order the test uses the columns of $U$ themselves. On X8 at rank three one $h_z$ is zero. Replace that column by $JU_0-cU_z$, where $c$ removes the forbidden coefficient in sector $z$. The two required independent positions of sector zero are free. Each `order_minors.csv` entry is the determinant of this square response modulo 1,000,000,007. All are nonzero.

**Including the curve terms.** The program reads the actual [combined equations](COMBINED.md#using-the-files) and verifies the triangular substitutions and linear pivots over the rationals at every terminal rank. At fixed previous polar values the individually recovered curve coordinates cannot vary. The remaining previous equations are linear, so elimination gives the allowed changes of the still unresolved curve factors. Every rank-$r$ product has at least one already recovered factor. The new map on that fiber is therefore affine. Its dimension is the increase of `cumulative_curve_rank`, in addition to the independent primitive indices.

There is a small subtlety for geometry on X5. Two rows at rank eight and five at rank ten can involve a product with only one factor previously recovered. To handle every value of the other coefficients, the program adds an independent unit vector in each affected row to the span of the linear responses. Even this enlarged space has dimension exactly the curve increment, 260 and 497 respectively. The minor therefore works uniformly. All other cases have zero exceptional rows. The optional GV calculation only changes the polar equations used in this step.

**A square minor.** Label independent positions backwards from $\alpha_d$ by $i=0,1,\ldots$. For each pure direction begin with $J^iU_d$ for $0\leq i<h_d$. Include the additional powers needed to describe the earlier curve rows. The coefficient at relative exponent $-m$ in sector $a$ is
$$
 [q^{i-m}]\,F_{ad}(q)\,(qJ(q))^i.
$$
Consequently the matrix on the remaining constrained positions is triangular with unit diagonal in degree order. Eliminate those entries, setting them to zero for pure directions and to the allowed vectors for curve directions. This gives independent columns spanning the permitted homogeneous differences. Compute their coefficients in order $s$ by replacing $i-m$ above with $i+s+1+\sigma_a$.

The files give a nonzero determinant of the selected $D$ rows modulo the displayed prime. The calculation checks the rational theta expansion through the precision needed for each joint test. All rational reductions require invertible denominators. A nonzero residue proves the rational determinant is nonzero. The earlier complete orders are independent rows of this minor, with total rank `before_rank`. They cannot span $D$ dimensions. This proves both necessity and sufficiency for uniform initial blocks. It also identifies a minimal subset of the final block. The result is conditional on the stated boundary equations, with no assumption that any algebraic assignment is realized by a physical spectrum.

## Reproduce or invert

Run in `code/python/msw_modular` with `python-flint`. The labels 2, 3 and 5 stand for X8, X6 and X5. The second prime is an additional check. Use a separate destination for its outputs.

```sh
python -B order_rank.py 2 3 5 --dest check
python -B order_curves.py 2 3 5 --dest check
python -B order_rank.py 2 3 5 --prime 1000000009 --fast --dest second
python -B order_curves.py 2 3 5 --prime 1000000009 --fast --dest second
python -B order_solve.py 2 3 5 --test-all check
```

For ranks three through six there are enough published coefficient formulas for a separate inverse test. It recomputes the exact matrix by the [adjoint interpolation](transpose.py) in the original basis, compares the relevant columns with the published integer families and recovers signed synthetic inputs by a rational solve. For two assignments in the same branch with identical lower functions, supply their integer differences in `d,j,delta_Omega` format at exactly the selected nonnegative slots. Use a fresh output path.

```sh
python -B order_solve.py 2 --r 4 --input differences.csv --output polar_changes.csv
```

Add `--gv` for the optional branch. The solver returns changes at every polar slot of the chosen rank. It does not certify the existence of either assignment or infer an absolute value from a difference.
