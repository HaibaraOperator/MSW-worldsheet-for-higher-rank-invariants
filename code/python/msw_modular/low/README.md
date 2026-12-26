# MSW modular expressions for X5, X6 and X8

This folder computes the **unspecialized** family for ranks 1–3. Use the [main guide](../README.md) for the published series, including the four conditional X5 rank-two inputs and [three further rank-three inputs](../LOW_PENCILS.md). The rank-two families for X6 and X8 and all three primitive vectors are fixed by the original input and modularity. The low-rank program keeps X5's three rank-two coordinates symbolic so the geometric hypotheses can be tested separately.

The formulas specify every order in $q$. The two grade limits only set the sizes of the example expansions. In a row with parameters, **add each parameter times its column entry** to either `bar_Omega_constant` or `Omega_constant`. The two choices give the rational index or the integer index. The constant term alone is not a prediction when any parameter column is nonzero. Read large integers and fractions as text or with Python exact arithmetic.

## What is fixed

Each fraction below counts the supplied polar slots, including zeros, divided by the total number in the independent sectors. The last column counts the new free parameters after the modular equations, assuming fixed lower ranks.

| Model | Rank 1 | Rank 2 | Rank 3 | New parameters at ranks 1, 2, 3 |
|---|---:|---:|---:|---|
| X5 | 7/7 | 32/36 | 56/96 | 0, 3, 39 |
| X6 | 4/4 | 18/19 | 27/44 | 0, 0, 16 |
| X8 | 4/4 | 13/14 | 19/32 | 0, 0, 12 |

In total X5 through rank three has 42 free parameters. The three inherited from rank two also enter the rank-three anomaly. Each other model has a unique rank-two vector. All dimension counts refer to the modular equations over the rationals, before additional geometric information.

The [180 input rows](direct_inputs.csv) come from ranks 1–3 of the [fixed-stability calculation](https://github.com/HaibaraOperator/MSW-worldsheet-for-higher-rank-invariants/tree/1b6d5c950c41742ec504ddff3d71a914c76b7046/data). This construction assumes their geometric interpretation and the [MSW transformation and completion, equations (2.6)–(2.8)](https://arxiv.org/pdf/2411.17699#page=8). These are conditional reconstructions. The calculation uses no GV or PT tables, no wall-crossing identity and no higher-rank reference coefficients. The universal mock kernels below are additional modular input. The calculation does not prove the anomaly from the compact worldsheet.

## Reading the exact expressions

Write $(k,c)=(H^3,c_2\cdot H)$. The pairs are $(5,50),(3,42),(2,44)$ for X5, X6 and X8 respectively. Use $q=e^{2\pi i\tau}$, $m=kr$, $C_r=kr^3+cr$ and
$$
\delta_{r,d}=\left\{\frac{d^2}{2kr}-\frac{rd}{2}\right\},\qquad
h_{r,-d}=\sum_{j\ge0}\overline\Omega_{r,d}[j]\,q^{j+\delta_{r,d}-C_r/24}.
$$
Here $d$ labels the representative $0\le d\le\lfloor m/2\rfloor$ and $\mu=-d\bmod m$. The other components follow by charge conjugation. The grade $j$ differs from the exponent of $q$, which is recorded exactly in `q_power`. The series use rational indices. For ranks two and three the listed multicover is the primitive index on the charge divided by $r$, times $1/r^2$, when that charge exists.

Let $D_w=q\partial_q-wE_2/12$, with the weight increased by two at each iteration. Set $D^0=1$. For ranks one and three the theta vector $T$ is
$$
 T_d=\sum_{t\equiv m+2d\ (2m)} q^{t^2/(8m)}
 \begin{cases}
 (t/2)(-1)^{(t-1)/2}, &m\text{ odd},\\
 (-1)^{t/2}, &m\text{ even}.
 \end{cases}
$$
Its weight is $3/2$ for odd $m$ and $1/2$ for even $m$. At rank two take $T_d=\sum_{y\equiv d\ (2k)} q^{y^2/(4k)}$ with weight $1/2$. These conventions follow the [theta and derivative construction](https://arxiv.org/pdf/2301.08066#page=31).

The formula for every component is
$$
\boxed{\displaystyle
h_{r,-d}=A_{r,d}+\frac{1}{\eta^{N}}\sum_{p,\ell,a,b}
p\,c_{p,\ell,a,b}\ E_4^aE_6^b\,D^\ell T_d .}
$$

Each `homogeneous` row of the formula CSV specifies one summand. The columns `eta_denominator`, `parameter`, `ell`, `E4`, `E6` and `coefficient` give $N,p,\ell,a,b,c_{p,\ell,a,b}$ respectively. The label `constant` means $p=1$. The `A2` and `A3` rows add the entire corresponding particular solution once. The anomaly vanishes at rank one. At higher ranks it is essential.

| Model | $N$ at rank 1 | $N$ at rank 2 | $N$ at rank 3 |
|---|---:|---:|---:|
| X5 | 70 | 164 | 330 |
| X6 | 54 | 108 | 234 |
| X8 | 52 | 104 | 204 |

## Rank one in closed form

With $\Delta=\eta^{24}=(E_4^3-E_6^2)/1728$, write $h_1=\eta^{-N}(P_0 T+P_1 DT+P_2 D^2T)$. The compact polynomials below are equivalent to the CSVs.

**X5**
$$
\begin{aligned}
P_0&=-E_4^8/24+(1675/24)E_4^5\Delta-(177095/12)E_4^2\Delta^2,\\
P_1&=E_6\big((25/36)E_4^6-(10625/12)E_4^3\Delta+(1672375/18)\Delta^2\big),\\
P_2&=(25/6)E_4^7-(15625/2)E_4^4\Delta+(7064875/3)E_4\Delta^2 .
\end{aligned}
$$

**X6**
$$
P_0=E_4^6/3-576E_4^3\Delta+96768\Delta^2,\qquad
P_1=4E_4E_6(E_4^3-648\Delta),\qquad P_2=0.
$$

**X8**
$$
P_0=E_4^6/3-(1778/3)E_4^3\Delta+88128\Delta^2,\qquad
P_1=8E_4E_6(E_4^3-722\Delta),\qquad P_2=0.
$$

## Rank two

Use $H_a=h_{1,a}$ with residues taken modulo $k$. Let $\lambda=k-d$. The particular solution in the rank-two CSVs uses the [prime Hecke construction, equations (4.2)–(4.11)](https://arxiv.org/pdf/2411.17699#page=13),
$$
 A_{2,d}=(-1)^\lambda\sum_{a\bmod k}G^{(k)}_{2a-\lambda}\,H_aH_{\lambda-a},
$$
$$
 2G^{(k)}_x=
 \sum_{\substack{D\ge0\\D+x^2\equiv0\ (4k)}}H_{\rm Hur}(D)q^{D/(4k)}
 +k\,\mathbf 1_{k\mid x}
 \sum_{\substack{D\ge0\\D+(x/k)^2\equiv0\ (4)}}H_{\rm Hur}(D)q^{kD/4}.
$$
The second term applies only for $k\mid x$. The Hurwitz class numbers include imprimitive forms and $H_{\rm Hur}(0)=-1/12$. The sum over primitive charges is ordered. The calculation in [rank_two.py](rank_two.py) enumerates reduced binary quadratic forms.

| Model | $(d,j)$ fixed by the anomaly | Power | $\bar\Omega$ | Multicover | $\Omega$ |
|---|---|---|---:|---:|---:|
| X6 | $(0,4)$ | $-1/2$ | 743,628,513 | 0 | 743,628,513 |
| X8 | $(0,4)$ | $-1/3$ | −2,697,505,724 | −14,752 | −2,697,490,972 |

### Explicit rank-two polynomials for the two unique solutions

To write the two vectors compactly, set
$$
 h_{2,-d}=A_{2,d}+\eta^{-N}\sum_{\ell}P_\ell D^\ell T_d,\qquad
 P_\ell=\frac{E_6^b}{L_\ell}\sum_{i=0}^{s}v_i E_4^{a-3i}\Delta^i.
$$
Each row supplies the denominator $L_\ell$ and the list of integers $v_i$ starting at $i=0$.

| Model | $\ell$ | $a$ | $b$ | $L_\ell$ | $(v_0,\ldots,v_s)$ |
|---|---:|---:|---:|---:|---|
| X6 | 0 | 13 | 0 | 17280 | 78239, −264995172, 278020940436, −91999555551720, 4786602587639136 |
| X6 | 1 | 11 | 1 | 720 | −38381, 95205780, −63877093884, 9585265825368 |
| X6 | 2 | 12 | 0 | 6 | 1673, −5239836, 4854683916, −1270616831064, 30287252933280 |
| X6 | 3 | 10 | 1 | 5 | −2812, 6102000, −3261876048, 304374809376 |
| X8 | 0 | 11 | 1 | 108 | −645, 1633480, −1124751202, 174169315096 |
| X8 | 1 | 12 | 0 | 3 | 165, −529000, 510079330, −144563357656, 4127174659584 |
| X8 | 2 | 10 | 1 | 3 | −600, 1360960, −789151984, 90560693824 |

### The X5 family

For X5 set $x=\Omega_{2,0}[5]$, $y=\Omega_{2,1}[5]$, $z=\Omega_{2,5}[5]$ using **integer** indices. The remaining missing entry satisfies
$$
 \Omega_{2,4}[5]=679119302250+25x-34y+10z .
$$
The [conditional evaluation](../README.md#quintic-at-rank-two) substitutes $(x,y,z)=(-33337210300,43202895250,-439524985800)$. It gives $\Omega_{2,0}[6]=3920368793650$. The entry at $(5,5)$ has $\bar\Omega=z+14625$. As an example of continuation beyond the polar range,
$$
 \Omega_{2,0}[6]=18755412758850+150x+220y+44z .
$$

## Rank three

The construction uses the [ordered expansion (3.2)](https://arxiv.org/pdf/2411.17699#page=10) and the [two-charge and three-charge solutions (5.71) and (5.99)](https://arxiv.org/pdf/2411.17699#page=32). Write $g^{11},g^{21},g^{111}$ for the lattice kernels from those equations in the normalization of [lattice11.py](lattice11.py) and [triple.py](triple.py). Take the auxiliary vectors of equation (5.18a). Define the modular rank-two block for $b\bmod 2k$ by
$$
 B_b=(-1)^b h_{2,b-k}-\sum_{a\bmod k}g^{11}_{2a-b}H_aH_{b-a}.
$$
Here $h_2$ is the **full** reconstructed rank-two vector. Using the matched $g^{11}$ in this subtraction is necessary. Replacing it by the Hecke kernel used at rank two would also require modifying $g^{111}$.

With $\lambda=-d\bmod 3k$, the depth-two particular solution is
$$
\begin{aligned}
 A_{3,d}={}&2\sum_{b\bmod 2k}g^{21}_{3b-2\lambda}\,B_b H_{\lambda-b}\\
 &+\sum_{\substack{a,b,c'\bmod k\\a+b+c'\equiv\lambda\ (k)}}g^{111}_{\lambda;a,b,c'}H_aH_bH_{c'} .
\end{aligned}
$$
The factor two counts $(2,1)$ and $(1,2)$. The triple sum already counts ordered triples. [rank_three.py](rank_three.py) implements this formula. The meaning of the shifted indices is fixed by [equations (2.12)–(2.15)](https://arxiv.org/pdf/2411.17699#page=9).

Every `u_d_j` represents the **integer** coefficient $\Omega_{3,d}[j]$ at an independent missing slot. The polar map marks one final grade as `dependent`. Reading its row in the rank-three expansion gives the complete equation for that entry, including the coefficients of all parameters. Equivalently, for the set $S$ of missing slots and weights $w$ from `obstruction_weight`, the relation is
$$
 \sum_{(d,j)\in S} w_{d,j}\Omega_{3,d}[j]=R .
$$

| Model | Dependent $(d,j)$ with weight 1 | $R$ |
|---|---|---|
| X5 | $(1,11)$ | $2570410182486274250+15405125x-3095330y-2385550z$ |
| X6 | $(1,8)$ | $-659660527935972$ |
| X8 | $(1,7)$ | $1506732349796064$ |

The conditional X5 substitution gives $R=2971627902784494250$. The right sides already account for the directly supplied rows and all multicover corrections. For example X8 gives
$$
\begin{aligned}
\Omega_{3,1}[7]={}&1506732349796064+6u_{0,4}+56u_{2,4}-6u_{0,5}+18u_{1,5}-42u_{2,5}\\
&+18u_{0,6}-4u_{1,6}+4u_{2,6}-3u_{3,6}-6u_{0,7}+2u_{2,7}+3u_{3,7}.
\end{aligned}
$$

There is a direct test for nonuniqueness. With the theta vectors defined above, each row in the next table gives an integral modular vector that can be added at rank three without changing any input or any lower rank. The designated coefficient increases by one.

| Model | Allowed addition | Changed $(d,j)$ |
|---|---|---|
| X5 | $2E_4^6E_6T/\eta^{66}$ | $(7,9)$ |
| X6 | $2E_4^3E_6T/\eta^{42}$ | $(4,6)$ |
| X8 | $E_4^4T/\eta^{36}$ | $(3,6)$ |

## Why this gives the full modular ambiguity

Fix the lower ranks. Differences of solutions have weight $-3/2$ and the homogeneous multiplier. For odd ranks here $N=C_r+3m$, while $N=C_2+24\lfloor k/4\rfloor$ for rank two. Multiplying the difference by $\eta^N$ gives the theta multiplier on the charge-conjugation invariant subspace. At rank three the multiplier equals the rank-one multiplier with modulus $3k$ and Chern pairing $3c$. The arithmetic genera differ by $4k$ and the extra eta exponent is $24k$.

Write $M=\lfloor m/2\rfloor+1$ and let $w$ be the theta weight. The matrix with columns $D^\ell T$, $0\le\ell<M$, has a determinant of weight $W=M(w+M-1)$. Its leading coefficient is a nonzero Vandermonde in the distinct leading exponents $p_d$ times the leading theta coefficients. Here $p_d=(m-2d)^2/(8m)$ for odd ranks and $p_d=d^2/(4k)$ for rank two. Since $\sum p_d=W/12$, the determinant divided by $\eta^{2W}$ has weight zero, finite character and no pole. A suitable power is constant. Thus the derivative matrix is invertible on the upper half-plane.

After removing $q^{p_d}$ from each row, the constant matrix is invertible. The allowed starting grades make the scalar coefficients holomorphic at the cusp. Hence they lie in the span of $E_4^aE_6^b$ with $4a+6b=(N-3)/2-w-2\ell$. Negative grades in the polar maps impose auxiliary zero conditions from this choice of denominator.

| Rank | Model | Monomials | Auxiliary zeros | Physical polar slots | Independent relations on the physical slots |
|---|---|---:|---:|---:|---:|
| 1 | X5 | 9 | 2 | 7 | 0 |
| 1 | X6 | 5 | 1 | 4 | 0 |
| 1 | X8 | 5 | 1 | 4 | 0 |
| 2 | X5 | 40 | 5 | 36 | 1 |
| 2 | X6 | 18 | 0 | 19 | 1 |
| 2 | X8 | 13 | 0 | 14 | 1 |
| 3 | X5 | 107 | 12 | 96 | 1 |
| 3 | X6 | 48 | 5 | 44 | 1 |
| 3 | X8 | 34 | 3 | 32 | 1 |

[basis.py](basis.py) performs exact elimination. Every monomial column is independent in the full principal-part map. The additional direct conditions and auxiliary zeros are also independent. Every physical grade missing from the original input at rank three varies along some direction of the resulting family.

## Reproduction and checks

Run in this folder with Python 3.10 or newer. The standard library suffices. With `python-flint` installed, appending `--flint` accelerates the large integer polynomial products.

```sh
python reconstruct.py --rank3-grade 100
python verify.py --rank3-grade 100
```

For a shorter run or for different expansion limits, use matching options for both scripts.

```sh
python reconstruct.py --grade 25 --rank3-grade 16 --output sample
python verify.py --grade 25 --rank3-grade 16 --output sample
```

The generator computes every term required at the requested precision. It uses no fixed truncation of a published kernel table. In [triple.py](triple.py) the generic lattice sum reduces to a finite sum by the sign restrictions. For $L=3k$ the exponent times $L$ is $u^2-uv+v^2+|Xu|+|Zv|$ for a representative generic term and $t^2+|Yt|$ for a single coincidence. The auxiliary factors can lower the exponent by at most $L/8$. The fully coincident term uses the $1,E_2,E_2^2$ combination of [equations (5.99)–(5.100) and Appendix G](https://arxiv.org/pdf/2411.17699#page=38). The implementation groups the ordered triples by permutations and divides by each orbit size.

[verify.py](verify.py) reads the formula tables back and checks all exported series. It changes the $(2,1)$ kernel to an independent [Hecke and Jacobi construction](hecke.py), then separately changes all the auxiliary vectors together to equation (5.18b). The particular solutions change, while the reconstructed rank-three coefficients agree through grade 100. The second construction uses the [optimal Jacobi representative at level 15](https://arxiv.org/pdf/1208.4074#page=77). The primitive series also agree with the 7,007 previously exported rank-one rows. To repeat that comparison, pass `--previous` followed by the prior repository's `data` directory to `verify.py`.

Integrality after multicover subtraction has been checked at the displayed precision for the affine constants and every parameter direction. This finite check does not prove integrality at all orders or identify which parameter values occur geometrically.

## Rank three through grade 1000

The three chunks for each model have the same columns in the original affine basis. Read `j` relative to the leading power of each sector. The third chunk adds **13,600** positions. The large integers in the CSV files require exact arithmetic.

| Model | Grades 0–100 | Grades 101–200 | Grades 201–1000 (gzip CSV) | Sectors | Raw inputs | After surface conditions |
|---|---|---|---|---:|---:|---:|
| X5 | [First](../../../../data/X5/modular/X5_r3_j100.csv) | [Second](../../../../data/X5/modular/X5_r3_extended.csv) | [6,400 rows](../../../../data/X5/modular/X5_r3_j201_1000.csv.gz) | 8 | 37 | 37 |
| X6 | [First](../../../../data/X6/modular/X6_r3_j100.csv) | [Second](../../../../data/X6/modular/X6_r3_extended.csv) | [4,000 rows](../../../../data/X6/modular/X6_r3_j201_1000.csv.gz) | 5 | 15 | 13 |
| X8 | [First](../../../../data/X8/modular/X8_r3_j100.csv) | [Second](../../../../data/X8/modular/X8_r3_extended.csv) | [3,200 rows](../../../../data/X8/modular/X8_r3_j201_1000.csv.gz) | 4 | 11 | 10 |

Run [read_thousand.py](../read_thousand.py) from the parent directory. It reads all three chunks and substitutes the [conditional inputs](../BOUNDARY.md) by default. Use `--original` to keep the original columns. The GV specialization fixes no further rank-three coordinates in this calculation. Higher orders propagate the unknowns. A row specifies a numerical invariant only if all its remaining parameter coefficients vanish.

```sh
python read_thousand.py X6 --degree 1 --grade 1000
python read_thousand.py X5 --output X5_r3.csv
python read_thousand.py X8 --check
```

To reproduce the third chunk, run the following from this directory with `python-flint` installed. [long_three.py](long_three.py) groups the theta coefficients by residue and uses integer polynomial arithmetic for the convolutions. [three_terms.c](three_terms.c) accelerates the rank-three lattice sum. Omit `--library` to use the slower Python lattice sum. On Windows a shared library built with `zig cc -O3 -std=c11 -shared -o three_terms.dll three_terms.c` also works.

```sh
cc -O3 -std=c11 -shared -fPIC -o three_terms.so three_terms.c
python long_three.py 5 --library three_terms.so --dest results
python long_three.py 3 --library three_terms.so --dest results
python long_three.py 2 --library three_terms.so --dest results
```

The program checks the short kernels against the original implementation, matches the stored expression and every row through grade 200, then recomputes the family with the second auxiliary vector. The particular solutions differ and all 17,017 rows agree, including all parameter columns. Running the reader with `--check` for each model checks sector coverage, powers, multicover corrections and polar input rows across the three chunks. These are algebraic consistency checks. They do not establish the geometric assumptions.
