# Changing an input two ranks below the target

[Guide](README.md) · [Rank five](FIVE.md) · [One rank below](RESPONSE.md) · [Three ranks below](BLOCKS.md#changing-a-pole-three-ranks-below) · [Algebra](next_two.py) · [Reference sum](unequal.py) · [Faster sum](stream.py)

At target rank $R=s+2$, $3\le s\le 8$, hold the independent integer poles at ranks $R$ and $R-1$ fixed. Hold all ranks below $s$ fixed and change the free integer poles at rank $s$. The change $x$ of $h_s$ is homogeneous. Products of two varying factors cannot occur because $2s>R$. Charge division also cannot reach $s$ from either larger rank. Thus the following dependence on these inputs is **exactly linear**. This does not imply that an entire rank-six or higher family is affine in all preceding inputs.

For every `response_two.csv` the key `r,d,j` is the output and `input_r,input_d,input_j` the free input. The table contains nonzero entries only. It covers all pivots of ranks 5–10 and the first seven and four nonnegative powers per sector at ranks 5 and 6. X6 rank 8 has no pivots. The two response tables can be used together if all ranks up to $R-3$ are fixed. Neither table gives an absolute coefficient on its own.

## Subtracted product

Use the modular anomaly and ordered expansion of [Alexandrov and Bendriss, sections 3 and 5 and Appendix G](https://arxiv.org/pdf/2411.17699). This step uses no enumerative data from other counting methods. Let $K_{1s}^{\rm lat}$ use the two-charge lattice coefficient (5.71), including both orders and $h_1$. Write $B_2=h_2-\tfrac12 K_{11}^{\rm lat}(h_1)$. For $\mathcal J_{ab}(f,g)$ use the two-order Jacobi product in [RESPONSE.md](RESPONSE.md) with $D=kab(a+b)$, index $D/2$, $j\bmod kab$, $\gamma=(a+b)j+ad-D/2$ and factors $f_{[j]_{ka}}g_{[-d-j]_{kb}}$. Here brackets mean folding under charge conjugation.

Modulo a homogeneous vector, the particular response at $R$ is
$$
 \mathcal J_{1,s+1}(h_1,x_{s+1}-K_{1s}^{\rm lat}(x))
 +Q_{s,1,1}(x),\qquad
 Q_{s,1,1}(x)=\mathcal J_{2s}(B_2,x)+3g^{s11}(x,h_1,h_1).
$$
The first product uses the *full* induced variation $x_{s+1}$ minus its particular solution. This difference is homogeneous. So are $B_2$ and $x$. Replacing the corresponding two-charge lattice coefficients by the Jacobi ones changes only a homogeneous term. The other two lattice coefficients in the subtractions must use the same convention as the triple. The factor three counts the position of $s$. The two-order product above always includes both permutations.

For a target $t$ take the functional $W_t$ which kills homogeneous terms with the prescribed growth, as in [the adjacent calculation](RESPONSE.md). Let $D_t$ be the preceding rank response including the independent entries whose values are already fixed. On a variation with fixed independent entries at $s+1$, the exact row on $x$ is
$$
  W_t Q_{s,1,1}(x) - D_t K^{\rm lat}_{1s}(x).
$$
This follows by writing the homogeneous difference at $s+1$ in its independent coordinates, where $x_{s+1}$ vanishes. [The adjoint](transpose.py) then restricts the row to the free entries of $x$. This subtraction is needed even if the independent poles at $s+1$ are unknown.

## Triple coefficient in lattice coordinates

Set $L=kR$, $N=sL$, $(r_1,r_2,r_3)=(1,s,1)$. For output $d$, set $\lambda=kR(R-1)/2-d$. Sum over $i\bmod k$ and $j\bmod ks$. Use
$$
 V=(Ri-\lambda,Rj-s\lambda,-V_1-V_2).
$$
Multiply the kernel by
$$
 (-1)^{(R-1)\lambda+(s-1)j}\,
 h_{1,[i]_k}\,x_{[j-ks(s-1)/2]_{ks}}\,h_{1,[\lambda-i-j]_k}.
$$
The arguments $V$ and $U$ are taken modulo $(L,N,L)$, with sum zero, up to simultaneous sign reversal and permutation of equal charges. [The reference code](unequal.py) stores the heavy residue first. For an auxiliary residue $U$ use
$$
 A_U=\sum_{a\bmod L}\Theta_{L,a}\prod_{\ell=1}^3
 T_{kr_\ell,[(U_\ell+r_\ell a)/R]\bmod kr_\ell}.
$$
Omit any summand with a nonintegral index. Here $\Theta,T$ are `thN` and `dtheta` in [lattice11.py](low/lattice11.py) with odd imaginary units stripped. Restore their product by multiplying the result by $-1$ if $k$ is odd and $s$ even, and by $+1$ otherwise. The rank-five polynomial table uses (5.18a) for $T$. The streamed evaluation uses (5.18b). Multiplication by $A_U$ is understood in each of the three sums below. The descriptions use $\operatorname{sgn}(0)=0$.

### Distinct slopes

Take the two orders of the units, keeping the heavy charge in the middle. Let $(X,Z,-X-Z)$ run over lifts of $V$ in that order. Sum over $u,v\in\mathbb Z$ with $u,v,v-su$ nonzero, $uX<0$, $vZ\le0$. Put
$$
 U_1=X-(R-1)u+v,\quad U_2=Z-2v+su,\quad
 B=(sX+(s+1)Z)/R.
$$
The summand is
$$
 \frac{2 X B}{24}\operatorname{sgn}(u)\operatorname{sgn}(v)(1+\mathbf1_{Z\ne0})\,
 q^{(s(s+1)u^2/2+v^2-suv-suX-vZ)/N}.
$$
The reference implementation uses simultaneous inversion and divides by the physical orbit length. The streamed one runs over lifts of a single physical residue and both orders directly.

### One coincidence

Take all six labelled orders $(a,b,c)$ of $(s,1,1)$, with lifts $(X,y-X,-y)$. Set
$$
 A=\frac{(a+b)X-ay}{R},\quad
 B=\frac{by-cA}{a+b},\quad M=kab(a+b),\quad \ell=\frac12-\frac AM .
$$
Take integral pairings and $t\in\mathbb Z\setminus\{0\}$ with $yt\le0$. Use $U=V-(a,b,-a-b)t$ in this ordering. The summand is
$$
 \frac{\operatorname{sgn}y-\operatorname{sgn}t}{24}
 \left[
 XB(\operatorname{sgn} X-\operatorname{sgn} A)
 +\mathbf1_{1\le A\le M}\frac{yM}{24}
 (1-12\ell^2-E_2/M)
 \right]
 q^{((a+b)t^2/2-yt)/(Lc)}.
$$
For clarity, the Bernoulli term here is obtained directly from the refined single-coincidence expression in Appendix G.1. The vanishing bracket multiplies a difference of exponentials of the *combined* pairing $y=\gamma_{1+2,3}$. Expanding this product first gives the factor $y$, with $1\le A\le M$ selecting one representative of the geometric progression. The other product of differences gives $X B$. These instructions specify the normalization used here independently of simplifications in G.2. At $s=1$ the complete result agrees with [the equal-charge sum](low/triple.py).

### Two coincidences

Use $U=V$ with an exact zero-sum lift before permuting. For each of the six orders $(a,b,c)$ and each $d_0=0,\ldots,b-1$ take
$$
 i=kRab,\quad j=kRbc,\quad
 x=\left\{\frac{-V_1-kRac d_0}{i}\right\}-\tfrac12,\quad
 y=\left\{\frac{V_3-kRac d_0}{j}\right\}-\tfrac12 .
$$
Use the *same* $d_0$ for both arguments. Independent reductions of $V_1,V_3$ before this step can change the result. Multiply $A_V$ by $-1/(6\cdot64)$ times the polynomial $\widehat C_2/\pi^2$ of (5.99)–(5.100), implemented in `double` in [unequal.py](unequal.py), using the three coefficients of $1,E_2,E_2^2$. The constant term includes the endpoint correction $2x+\mathbf1_{x=-1/2}$ and similarly for $y$.

## Precision and tests

The auxiliary factors start no lower than $-L/8$. In the first sum the quadratic part times four is $sRu^2+(2v-su)^2$, and the other two terms in its numerator are nonnegative. In the second sum only $|A|\le\max(M,|y|\max(a,b)/R)$ contributes. These bounds give finite loops without fitting a cutoff. The remaining products use grade shifts from the exact leading powers. [bands.c](bands.c) keeps integer sums for one orbit at a time. Its domain is limited to the three intersection numbers, $3\le s\le 8$ and requested kernel power at most 320. This includes the longer series used for the higher period integrals. The two auxiliary choices use either a distinguished coordinate or two balanced groups. For the latter we convolve the two fixed-sum theta series, keep the extra coordinate separately in odd dimension and group the polynomials by total derivative charge before taking moments. The unrestricted Python code is useful on smaller examples. At high ranks it can require very large amounts of memory.

Run `python unequal.py` for the equal-charge comparison. Compile `bands.c` as a shared library as described in [the guide](README.md#reproduce). The tests in `stream.py` compare the auxiliary theta products and the three-charge sums for both parities of $s$, and check the two-charge subtraction. Running `wide.py` with `--check` computes the full rank-five response with both engines. The rank-five compiler tests the other auxiliary choice as well. [verify_response.py](verify_response.py) checks that each sparse entry uses a free input and cross-checks both tables against the explicit rank-four and rank-five families. The last step at rank five also has [a separate test by integration](FIVE.md#checks-and-recovery-of-the-constants).

All the resulting free-input multipliers are integral on this range. The calculation assumes the modular anomaly and gives no general integrality theorem at arbitrary order.
