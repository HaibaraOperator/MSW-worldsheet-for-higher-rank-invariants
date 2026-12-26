# Three corrections to rank three on X8

[Enumeration](octic_global.py) · [Changes to the coefficients](../../../data/X8/modular/octic_bundle_revisions.csv) · [Combined results](COMBINED.md)

The earlier localization argument projected from a coordinate point away from the support. **A union of two coordinate planes already contains every coordinate point.** A general projection still describes the bundle locally, but counting fixed points within the four invariant projection charts misses entire strata. The computation below takes place on ordinary projective three-space, at a fixed ordinary line when there is a frame. The branch hypersurface need not admit a torus action.

| $(r,d,j)$ | Contribution before weighting | Change in $\Omega$ | Revised value with GV |
|---|---|---:|---:|
| [$(3,2,5)$](CUBIC_DEGREE_TWO.md#x8) | $12\to180$ | −168 | −558,769,415,548 |
| [$(3,1,6)$](GRAPH_MARK.md#the-bundle-case) | $8\to108$ per line | −2,950,400 | −79,585,304,902,528 |
| [$(3,2,6)$](OCTIC_QUOTIENTS.md#two-remaining-cases) | $27\to387$ per point | +106,560 | 71,050,405,895,312 |

The same changes apply to the constant terms without GV. They preserve all curve multipliers and the numbers of free inputs. In the GV table the induced cover terms change at $(6,2,24),(6,2,26),(6,4,26)$ and $(9,3,73),(9,6,70),(9,6,73)$. These contributions are fractions of the lower index with denominators four and nine. They do not fix the higher primitive index.

The finite counts use proper supports throughout. All three predictions remain conditional on the bundle and stability identifications, signs and the separate restoration assumptions for the other charts. No additional restoration is included for a zero determinant in the bundle calculation.

## Bundle with first Chern class one

Use the [plane resolution](CUBIC_DEGREE_TWO.md#x8) of $E$ with relation $(s^2,st,t^2,\ell)$, obtained by projecting the ordinary sheaf $M$ from a general off-support point. Multiplication by the omitted coordinate lifts to the presentation. The constant row from the three degree-zero generators to the generator of degree one vanishes. Applying the row to the relation gives a combination of the three independent binary quadratics divisible by $\ell$. Thus the three sections generate an ordinary square $J$ with presentation $\mathcal O(-1)^3\to\mathcal O^3$, monic in the omitted variable. The quotient is $\mathcal O_L(-1)$ for an ordinary line $L\subset\mathbb P^3$.

Dualizing with $\mathcal O(-1)$ on three-space gives a surjection from the transpose square to $\mathcal O_L(2)$. Its three sections form a basis since $H^0(E^\vee)=0$. Conversely a proper square with this quotient, dualized back and projected from a general point, gives a plane extension with a basis of quadratics, hence the required bundle. The line is intrinsic as the support of the section cokernel. Choosing its quadratic basis eliminates the changes of target basis. Changing the three presenting columns leaves a three-space in the eight-dimensional space of linear relations of $(s^2,st,t^2)$ on $L$.

There are 30 proper triples of 56 at the torus fixed points of this Grassmannian. The [unmarked flag count](FRAMED_THREE.md#the-linear-presentation) also computes the Euler number by strata. Multiplying by the six coordinate lines gives $6\cdot30=180$. The dimension is $4+3(8-3)=19$, agreeing with the projection chart.

### One point

Integrate the point quotient of this ordinary $M$ at a fixed point $p\in\mathbb P^3$. Off $L$ the flags with a distinguished column $v$ require $v(p)=0$, giving 59 proper flags. On $L$ also impose the two conormal components of the derivative of $(s^2,st,t^2)v$ as in the [marked calculation](GRAPH_MARK.md#linear-square-and-a-mark). This gives 40 flags. Factoring through $\mathcal O_L(-1)$ gives another 30. Ordinary projective symmetry makes the integral independent of $p$. Among the six coordinate lines three contain it, so the total is

$$
 3\cdot59+3(40+30)=387.
$$

For a pullback the vector space of point quotients uses the same fibre even at a branch point. Thus the marked contribution before the sign is $387\,e(X8)$ with $e(X8)=-296$. This differs from marking a specific graph line on the cover, where the derivative test changes at ramification.
## Bundle with a line frame

Now write $M$ for the **transposed** ordinary module in the [graph calculation](GRAPH_MARK.md#the-bundle-case). Fix $L=(x_2=x_3=0)$ and a quotient $\lambda:M\to\mathcal O_L(1)$ taking its two sections to $x_0,x_1$. The plane pushforward for a general projection is $\mathcal O\oplus U_P$ with $c_2=1$. Its two sections can be denoted by $a,b$ with $b$ vanishing at $P$. Two additional generators in degree one and a relation in degree two give the plane presentation $(0,q,\ell_1,\ell_2)$, with $q(P)\ne0$ for $P=(\ell_1=\ell_2=0)$.

Lifting multiplication by the fourth variable and taking the mapping cone gives, after cancellation, the minimal complex on three-space

$$
 0\to\mathcal O(-3)
 \xrightarrow{(q_i,\ell_j)^t}
 \mathcal O(-1)^h\oplus\mathcal O(-2)^3
 \xrightarrow{\left(\begin{smallmatrix}R&Q\\0&B\end{smallmatrix}\right)}
 \mathcal O^2\oplus\mathcal O(-1)^h
 \to M\to0 .
$$

Here $h=1,2$. Only one constant cancellation can occur. In the quotient $I_P(1)$ the image of the product of the fourth variable with $b$ vanishes to order two at $P$, so is zero. The three linear entries of the first map include the monic relation in the fourth variable. They cut out one point of three-space, again denoted by $P$. The vector $(q_i(P))$ is nonzero by local freeness of the relation line as a summand locally, since $M$ is CM of codimension one.

Conversely, independence of the $\ell_j$, the nonvanishing of $(q_i(P))$ and a nonzero maximal minor give a resolution of a CM torsion sheaf. Indeed the first map is a subbundle everywhere and the remaining square on the quotient is generically invertible. The Hilbert polynomial gives rank three and $(c_1,c_2)=(0,1)$ after projection. The complex gives two sections and $H^0(M(-1))=H^2(M(-2))=0$, the latter by independence of the three linear entries. Thus the pushed bundle and its dual have no section in twist $-1$, giving semistability by the line and determinant tests. This recovers the stated plane bundle. The two sections of a semistable bundle of these Chern classes give a saturated trivial pair with quotient $I_P$, with a nonsplit extension in one direction.

### Counting the fixed complexes

The framed object has trivial automorphisms by the section argument in [the graph calculation](GRAPH_MARK.md#the-bundle-case). Use an equivariant minimal presentation. Shift the higher generators by linear combinations of the sections so their line images vanish. The columns of $R$ belong to the five-space with distinct weights

$$
 e_i x_j\quad(i=0,1,\ j=2,3),\qquad e_0x_1-e_1x_0.
$$

For $P$ the coordinate point indexed by $p$, take the three $\ell_j=x_j$ for $j\ne p$. Changes of lifts by multiples of the $\ell_j$ and scaling reduce the quadratic vector to $(x_p^2,0,\ldots)$. This selects a privileged column $R_*$ vanishing at $P$. When $h=2$ the second column must be generically independent of it. The rows of $B$ span an $h$-space among the three Koszul rows on the $\ell_j$, also of distinct weights.

If $w$ is the character of $R_*$, the only allowed monomial in $Q_{ij}$ has character $w x_p^2/(x_i x_j)$. An exponent below zero excludes it. The code solves the equations over the rationals

$$
 Q\ell=-x_p^2R_*,\qquad (x_0,x_1)Q|_L=0.
$$

Every consistent fixed system has a unique solution in this normalization. The minimal presentation recovers $P$, the distinguished line via evaluation of the syzygy at $P$, the span of the linear columns and the span of the bottom rows. They distinguish the choices after changes of basis. The minor omitting $R_*$ is $x_p^2$ times the support polynomial up to a unit. Test it directly.

| Number $h$ | $P\in L$ | $P\notin L$ | Proper total |
|---|---:|---:|---:|
| 1 | 8 | 4 | 12 |
| 2 | 36 | 60 | 96 |

For $h=2$ the counts can also be read off as $2\cdot2\cdot3\cdot3$ and $2(2\cdot3+4)\cdot3$. The [complex table](../../../data/X8/modular/graph_mark_complexes.csv) records the cubic support by the ordered indices of its three coordinate factors. Of the 108 proper cases, 8 use one plane, 64 use two and 36 use three. The earlier argument counted only the first eight. At dimension 15 the extra 100 per graph give $-100\cdot29\,504$.

## Reproduction

From `code/python/msw_modular` run `cubic_degree_two.py`, `graph_mark.py` and `octic_quotients.py` using Python, each with and without `--gv`. Then run `python -B low/check_lifts.py` and `python -B combined.py --k 2 --verify`, the latter also with `--gv`. The first three programs import the enumeration above. The linked revision table compares against the previous files and is a historical record.
