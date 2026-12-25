# Up to four charge blocks

[Guide](README.md) · [Rank six](SIX.md) · [Two-charge Jacobi choice](RESPONSE.md) · [Earlier triple sum](TRIPLE.md)

This is the construction used to vary an independent pole **three ranks below** a target. It also supplies the quadratic part of rank six. We assume the refined completion and extended-lattice construction in [Alexandrov and Bendriss, arXiv:2411.17699, sections 5.1–5.4](https://arxiv.org/pdf/2411.17699). All index data come from the D4 calculations in this project. The auxiliary theta functions are computational choices. The checks below concern the charge tuples actually needed here.

## Notation and products

Set $k=H^3$, $\mathbf r=(r_1,\ldots,r_n)$, $R=\sum r_i$, $L=kR$. Here $k=5,3,2$ for X5, X6, X8. A superscript $J$ means the [two-order Jacobi product](RESPONSE.md). For lattice products $g^{\mathbf r}$ count **one** ordering of the types with symmetrization over the labelled slots. The multiplicities for different arrangements of types appear outside $g$. For two charges write $\mathcal K_{ab}=2g^{ab}$ and $\mathcal J_{ab}$ for its Jacobi version.

For output degree $d$ choose $\lambda=kR(R-1)/2-d$. Sum over $i_a\bmod kr_a$ for $a<n$, with $i_n=\lambda-\sum_{a<n}i_a$ when $r_n=1$. Use
$$
 V_a=Ri_a-r_a\lambda,\qquad
 (-1)^{(R-1)\lambda+\sum_a(r_a-1)i_a}
 \prod_a f_{a,[i_a-kr_a(r_a-1)/2]_{kr_a}} .
$$
The displayed sign and product multiply each coefficient below. Brackets take the smaller of opposite residues. We use $V$ modulo $(Lr_a)_a$ with a lift summing to zero. For a general lattice pair with charges $(s,t)$ use [section 5.2 of the paper](https://arxiv.org/pdf/2411.17699) with gcd $c$. The outer loop has $kst/c$ choices, the pairing is divided by $c$, and the reduced index is $kst(s+t)/(2c^2)$. See `pair_lattice` and `binary` in [charges.py](charges.py). The Jacobi product uses the unreduced pairing and index and the full loop.

## A finite expansion of the lattice sum

This paragraph applies to the triples and quadruples here, always with a unit charge. Let $w=2\pi i z$. Before permuting the slots take $d_a\in\mathbb Z$, $d_n=0$, $z_a=d_a/r_a-\sum d_i/R$, and
$$
 U_a=V_a-Rd_a+r_a\sum d_i,\qquad
 Q_0=\frac{1}{2k}\sum_a r_a z_a^2 .
$$
The last unit fixes the common translation of the differences of the two sets of lattice lifts. In [fourblock.py](fourblock.py) these difference coordinates are `D`. The auxiliary index $U$ has the same residue convention as $V$. The base exponent $Q_0$ is positive except at the origin.

Take all labelled orders and for each order partition it into consecutive blocks $b$. Contract a block only when the $z_a$ in it agree. Write $S_b=\sum_{a\in b}r_a$, $c_b=\gcd_{a\in b}r_a$. Multiply by the product of
$$
 w^{1-|b|}\,\frac{c_b}{S_b}\left(\frac 2k\right)^{|b|-1}
 \prod_{\ell=1}^{|b|-1}\frac1{P_\ell(S_b-P_\ell)}
 \ \exp\!\left(\frac{m_b E_2 w^2}{12}\right),
\quad m_b=-\frac{k}{6}\left(S_b^3-\sum_{a\in b}r_a^3\right),
$$
where $P_\ell$ is a partial sum within the ordered block. This includes the full contraction and the singleton partition. It uses the proposed ambiguity (5.124) in the paper with the $w$ normalization.

For each external cut $\ell$ write $H_\ell=\sum_{\rm left}V_a$, $\tau_\ell=z_{\rm left}-z_{\rm right}$ for the two adjacent block values and $b_\ell=S_\ell+S_{\ell+1}$. Lift $\Gamma_\ell=H_\ell+Lh_\ell$, taking $h_\ell-h_{\ell-1}$ divisible by $c_\ell$, with both endpoint lifts zero. Once the allowed $h_\ell\bmod\operatorname{lcm}(c_\ell,c_{\ell+1})$ have been chosen, each cut has its own arithmetic progression. Include
$$
 q^{Q_0-\sum_\ell \tau_\ell\Gamma_\ell/(kR)}
 \exp\!\left(w\sum_\ell b_\ell\Gamma_\ell/R\right)
 \int_{-1}^{1}\prod_\ell
 \left(\operatorname{sgn}\Gamma_\ell-\operatorname{sgn}^{+}\tau_\ell+
 t\mathbf1_{\Gamma_\ell=0}\right)\frac{dt}{2}.
$$
Here $\operatorname{sgn}^{+}0=1$ and $\operatorname{sgn}0=0$. Integration supplies the even-subset factors of the refined sign kernel. For nonzero $\tau_\ell$ only $\tau_\ell\Gamma_\ell\le0$ survives. Hence $Q_0$ bounds the ellipsoid to sum and each active progression is finite for a fixed output order.

For a cut with $\tau_\ell=0$, let $a$ be the least nonnegative residue of $\Gamma_\ell$ modulo the stride $p$. The sign factor times its exponential, summed along this progression, is the following Laurent series. Put $x=a/p$ if $a>0$ and $x=1$ otherwise.
$$
 (1+t)\mathbf1_{a=0}
 -2\sum_{j\ge-1} B_{j+1}(x)\frac{(p b_\ell/R)^j w^j}{(j+1)!}.
$$
Indeed the nonzero terms form a geometric sum on the negative half of the progression. A cut reversal changes this expression by the same rule as an active cut, sending $(w,t)$ to $(-w,-t)$ and multiplying by $-1$.

Multiply the result by the auxiliary factor $A_U$ of [the triple calculation](TRIPLE.md#triple-coefficient-in-lattice-coordinates), with a factor $T_{kr_a}$ for each slot and total phase $i^{(L\bmod2)+\sum(kr_a\bmod 2)}$. Extract $[w^{n-1}]$ and divide by $4^{n-1}n!$. The two factors of $2^{n-1}$ come from the refined solution and $(y-y^{-1})^{n-1}$. The total phase and the simultaneous reversal of the auxiliary residues preserve this folding. Permuting equal ranks is allowed since we symmetrize. The [Taylor weights](traces.py), [finite assembly](direct4.py) and [integer summation](trace4.c) implement this prescription. The slow `lat` in [fourblock.py](fourblock.py) is independent of the grouped Taylor weights.
## Checking the order of the zero

The existence of the unrefined limit needs more than the coefficient at order $n-1$. Here is a finite test for these tuples. The argument is conditional on the refined modular law and anomaly above, including the reconstruction by auxiliary differentiation. It does not assert the zero-mode conjecture in that paper separately for each stratum.

* Each sum starts at $w^{1-n}$. Reversing an order and its cuts and changing $t$ to $-t$ gives parity $(-1)^{n-1}$ in $w$. The explicit $w^{1-|b|}$ of each collapsed block is necessary here. The only contribution at $1-n$ is at $Q_0=0$, since every active cut costs at least one potential negative power.
* Induct on the length using the two-charge limit as base. For $m\ge2$ groups the refined anomaly kernel is of order $m-1$ and the lower products contribute at least $n-m$. Consequently all terms of the completion other than the holomorphic coefficient are $O(w^{n-1})$. This is the order argument of [section 5.4](https://arxiv.org/pdf/2411.17699) applied **after** projecting out the auxiliary variables.
* If the first nonzero lower Laurent coefficient occurred at $j$, it would therefore be holomorphic on the upper half-plane and transform with weight $a=(n-1)/2+j$ and a unitary multiplier. The Jacobi exponential can only mix in coefficients of lower order. If the vector vanishes through $q^{a/12}$ inclusive, it is zero. Indeed dividing by $\eta^{2a}$ gives a holomorphic weight-zero vector tending to zero at the cusp. Its squared norm descends and is subharmonic. The maximum principle forces it to vanish.
* Before multiplying by the auxiliary factors, it thus suffices to check all powers through $kR/8+(3n-5)/24$. The auxiliary theta factors, derivatives and normalized eta factors together have initial exponent at least $-kR/8$. [cancellation.py](cancellation.py) tests the raw sum in this window for **each** folded physical and auxiliary residue pair, keeping even different powers of $E_2$ separate. It checks the leading order at zero alone as above. This is stronger than checking the coefficients only after the final contractions.

The test covers $(s,1,1)$ for $1\le s\le8$ and $(s,2,1)$ and $(s,1,1,1)$ for $3\le s\le7$. The proper triple subtuples of the four-block calculations are included. [X5](../../../data/X5/modular/block_checks.csv), [X6](../../../data/X6/modular/block_checks.csv) and [X8](../../../data/X8/modular/block_checks.csv) give the number of physical orbits, the window and the powers checked. The C implementation accepts the specified tuples and cutoffs. It uses signed 128-bit accumulators and checks the scaled coefficients before summing. For the three active cuts $|x|=|\sum b_\ell\Gamma_\ell|\le 10\,\mathrm{cap}/2$ since each scaled nonzero slope difference has absolute value at least one. The remaining, higher-degree polynomial evaluations use checked multiplication.

## Changing a pole three ranks below

Write $R=s+3$ and begin at the affine origin of rank three. In the following, products involving an argument such as $x$ are linear maps in that argument. Decompose the lower functions in one matched lattice convention,
$$
 B_2=h_2-g^{11}(h_1,h_1),\qquad
 B_3=h_3^0-\mathcal K_{21}(B_2,h_1)-g^{111}(h_1,h_1,h_1).
$$
Let $A_R=\mathcal J_{1,R-1}(h_1,\cdot)$, $K_a=\mathcal K_{1a}(h_1,\cdot)$, and define
$$
 Q_a^C=C_{2a}(B_2,\cdot)+3g^{a11}(\cdot,h_1,h_1),\qquad
 M_R=Q_{s+1}^{\mathcal J}-A_R K_{s+1}.
$$
For $s\ge3$ set
$$
\begin{aligned}
 T_s&=\mathcal J_{3s}(B_3,\cdot)+6g^{s21}(\cdot,B_2,h_1)+4g^{s111}(\cdot,h_1,h_1,h_1),\\
 N_R&=T_s-A_R Q_s^{\mathcal K}-M_R K_s .
\end{aligned}
$$
If only the inputs at ranks $s,s+1,s+2$ change, write $x_a$ for the full change of $h_a$. Modulo a homogeneous vector the change of $h_R$ is
$$
 A_R x_{s+2}+M_R x_{s+1}+N_R x_s
 +\mathbf1_{s=3}\,\tfrac12\mathcal J_{33}(x_3,x_3).
$$
Indeed the lower homogeneous changes are $x_s$, $x_{s+1}-K_s x_s$ and $x_{s+2}-K_{s+1}(x_{s+1}-K_s x_s)-Q_s^{\mathcal K}x_s$. Substitute in the ordered expansion, using Jacobi representatives only in the last step on homogeneous arguments. The products of two changing lower blocks vanish by rank unless $s=3$. If $s>3$ and $h_3$ is off the origin, add $\mathcal J_{3s}(x_3,x_s)$ to the displayed response, where $x_3=h_3-h_3^0$. All ranks below $s$ are held fixed during this change. For $s=3$ the factor of one half accounts for the identical charges.

[wide3.py](wide3.py) applies the adjoints of the homogeneous interpolations successively. It compares two auxiliary vector choices. With $R>6$, division of the target charge cannot reach a changing rank. [pack_three.py](pack_three.py) generates the higher-rank tables separately as the two choices finish. In `response_three.csv` the key is `r,d,j`, the varying input is `input_r,input_d,input_j` and a nonempty `rank3_d,rank3_j` multiplies the coefficient by that **additional** rank-three input. Add these terms to the effects from `response.csv` and `response_two.csv` when varying just the three highest lower ranks. The baseline, including its independent dependence on lower ranks, is still needed. Zero entries are omitted. X6 rank eight has no dependent polar row. Rank six uses [the separate full family](SIX.md).
## Response tables through rank ten

The three files contain 473,494 nonzero multipliers. The columns count terms in a response polynomial. For example X5 rank ten has 5,350 linear and 197,949 mixed terms for five dependent poles.

| Model and table | Rank 7 | Rank 8 | Rank 9 | Rank 10 |
|---|---:|---:|---:|---:|
| [X5](../../../data/X5/modular/response_three.csv) | 18,543 | 61,788 | 132,003 | 203,299 |
| [X6](../../../data/X6/modular/response_three.csv) | 2,591 | 0 | 11,855 | 26,943 |
| [X8](../../../data/X8/modular/response_three.csv) | 785 | 2,556 | 4,787 | 8,344 |

These tables are exact for the indicated variation under the modular assumptions. To use them at rank $R$, fix all inputs below $R-3$ including the rank-three vector. A row with a rank-three factor multiplies the *level* of that coordinate by the *change* of the indicated rank-$(R-3)$ input. It gives no information about changing rank three alone. The two lower-step tables give the terms for changes of inputs at $R-1$ and $R-2$. These particular terms are independent of the unknown values of the periods at the origin.

After the [lower-rank preparation](README.md#reproduce), run

```sh
for r in 7 8 9 10
do
  for k in 2 3 5
  do
    if [ "$k" = 3 ] && [ "$r" = 8 ]; then continue; fi
    python generate.py --k "$k" --r "$r" --depth 0 --lib ./trace4.so --bands ./bands.so
    python wide3.py "$k" "$r" ./bands.so
  done
done
python pack_three.py
```

The summation is finite. Each linear response is calculated in two auxiliary conventions. The mixed part uses the Jacobi representative for the product of two homogeneous changes. The packer checks all targets, free coordinates and sparse keys.
