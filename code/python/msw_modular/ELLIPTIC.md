# The degree-five elliptic input on X5

[Guide](README.md) · [Degree-five factors](QUINTIC_FIVE.md) · [Shared equations](SHARED.md) · [Code](elliptic.py) · [Indices](../../../data/X5/modular/elliptic_candidates.csv) · [Summands](../../../data/X5/modular/elliptic_pieces.csv) · [Counts](../../../data/X5/modular/elliptic_counts.csv)

This is a **conditional geometric calculation** (flag `EG`). It uses an additional input from reduced genus-one Gromov–Witten theory for an Euler class on the main component of a space of maps. It uses no GV or PT spectrum, no GW-to-GV conversion and no change of stability chamber. It goes beyond the MSW worldsheet inputs. Leave off `--elliptic` to avoid this extra calculation. The primary modular tables retain all their original parameters.

With the assumptions below we get $E=12129813020700$ for the isolated nonplane elliptic supports and $B_5(5)=-12282361758020$. In the [degree-five calculation](QUINTIC_FIVE.md) this was the only blank left in degrees five and below. It now gives 146 numerical candidates in the shared incidence range.

| Rank | Degrees with new values | New numerical candidates | Remaining independent inputs at this rank |
|---:|---|---:|---:|
| 5 | 5 | 1 | 270 |
| 6 | 3–5 | 9 | 568 |
| 7 | 0–5 | 25 | 1,017 |
| 8 | 0–5 | 31 | 1,780 |
| 9 | 0–5 | 37 | 2,805 |
| 10 | 0–5 | 43 | 4,397 |

The last column includes the shared equations and the entire degree-five specialization. Adding the separate [degree-fifteen candidate](SCROLL.md) removes one further input in rank ten. The new numerical values are correlated. Only **one** more independent coordinate is eliminated relative to `--degree-five`. For example, the grade 13 index in rank five and degree five is $-2723256697842000$. At rank ten in degree five the new grades are 25–33, starting at $22466867757196500$.

## Scope of the extra hypothesis

We work on a general smooth quintic. The Euler integral below is a theorem. The separation of its excess loci here is a proposed calculation needing independent review. We assume the following statements in addition to [the marked-curve hypotheses](QUINTIC_FIVE.md#hypotheses).

1. Away from the degree-five covers of the rigid lines the main-component incidence consists of transverse isolated smooth nonplane elliptic quintics and the compact curve of plane maps described below. In particular there is no other component over contracted genus-one domains. A rational six-node plane image is included through partial normalizations. We use the usual isolated normal-bundle excess on the covers.
2. The plane incidence is regular inside the family of birational plane maps of arithmetic genus one, including the specified boundary. The four moving normal directions modulo changes of plane inject into the remaining five equations everywhere. No correction from a further rank drop is included. No assertion that this holds at every boundary point follows just from the dimension count.
3. The general Plücker slice has the singularity and splitting behaviour described below, and the two boundary intersections on the map curve are transverse with multiplicity one. We use the indicated relative Hilbert Euler classes, the section interpretation for the isolated nonplane terms, and the signed factors of the previous calculation.

## Euler integral and isolated covers

Let $A_d$ be the integral of the Euler class of the desingularized rank-$5d$ bundle of quintic sections over the main component of genus-one degree-$d$ maps to $\mathbb P^4$. We use [Vakil and Zinger's desingularization](https://arxiv.org/abs/math/0603353) and [Zinger, equations (0.10)–(0.12) and Theorem 2](https://arxiv.org/pdf/0705.2397#page=5). In the notation of that theorem set
$$
 I+Uw+Vw^2+Ww^3=
 \sum_{d\ge0} x^d\frac{\prod_{a=1}^{5d}(5w+a)}
 {\prod_{a=1}^d((w+a)^5-w^5)}\pmod {w^4},
 \quad t=U/I,\quad Q=x\exp(t).
$$
The specialization is
$$
 \sum_{d>0}A_d Q^d=\frac{25}{12}t-\frac{31}{3}\log I
 -\frac{1}{12}\log(1-3125x)-\frac12\log(1+x\partial_xt)
 +\frac5{24}\left(\frac WI-t\frac VI+\frac{t^3}{3}\right).
$$
The code forms the series from factorials and harmonic sums, reverts $Q$ exactly and checks the first five degrees again at a higher cutoff. The [integrals table](../../../data/X5/modular/elliptic_integrals.csv) separates the terms.

For the degree-$m$ covers of a rigid rational curve with two degree-minus-one normal directions the local excess used here is $(m^2-1)/(12m^3)$. This is the genus-one local normal integral $1/(12m)$ less the contracted-component correction $1/(12m^3)$, using [Faber and Pandharipande's local integrals](https://arxiv.org/abs/math/9810173) and [the reduced correction (0.13)](https://arxiv.org/pdf/0705.2397#page=5) on the isolated locus. This separation is an assumption about the local components of our incidence. In degree five the total multiple-line excess is 46. At degrees two through four the calculation leaves zero, the 609250 residual plane cubics, and the sum of 3406875 binodal plane quartics and 3718024750 elliptic space quartics. The latter numbers use the independently organized [quartic calculation](QUINTIC_QUARTIC.md).

## Excess of the plane family

Let $S$ be the tautological rank-three bundle on $G=\operatorname{Gr}(3,5)$, $Q_G$ its quotient and $s=c_1(S^\vee)$. Over the curve $B$ of plane maps, let $\pi$ be the universal curve and $M$ the pullback of the hyperplane bundle. Write $V_j=\pi_* M^j$. The positive degree on the genus-one core gives ranks $5j$. Relative plane maps have dimension 15, and the choice of plane adds six. The quintic gives 20 independent equations on plane maps. The section of $\operatorname{Sym}^5 S^\vee$ defining the plane image is the nowhere vanishing ambient equation restricted to the planes, so its span on $B$ is trivial.

In the full map space the remaining equations and the directions normal to plane maps have classes
$$
 \mathcal W=V_5-\operatorname{Sym}^5 S^\vee+\mathbf1,\qquad
 \mathcal N=(V_1-S^\vee)\otimes Q_G .
$$
They have ranks five and four. On a five-node plane section the quotient of linear sections records a two-dimensional space of differences of values across the five pairs on the normalization. Multiplying by the two normal derivatives of the ambient quintic gives the normal map to the five differences of quintic values. The injection hypothesis is what allows use of the first Chern class of the quotient throughout $B$. Since $c_1(\operatorname{Sym}^5 S^\vee)=35s$ and $c_1(\mathcal N)=2c_1(V_1)$, this integral is
$$
 \int_B\!\big(c_1(V_5)-2c_1(V_1)-35s\big).
$$

For the degrees on $B$, let $\lambda$ denote the Hodge degree and $D$ the sum of degrees of attached rational tails. The image cycle of the universal curve has class $5H$ in the projective plane bundle. Thus $\int M^2=5s$ with $s$ now its degree on $B$. The relative dualizing sheaf is the pullback of the Hodge line with the rational tails added, giving $\int M c_1(\omega_\pi)=5\lambda+D$. Riemann–Roch on the family, subtracting the case of the trivial line bundle, gives
$$
 \deg V_j=\tfrac12(5j^2s-j(5\lambda+D))+\lambda .
$$
Consequently the plane excess is $(45s-17\lambda-3D)/2$.

## Three intersection numbers

* **Plücker degree.** Impose one general Plücker equation in the [relative plane integral](../fixed_msw/pencil_marks.py). On each fixed plane this adds the sum of its three weights to the list of equations. The [Euler numbers on this slice](../../../data/X5/modular/elliptic_slice.csv) are palindromic through length ten, vanish at eleven and sum to 9198525. This can also be computed using twice the first five numbers plus the central one. On an integral curve of positive normalization genus the Hilbert series terminates by rank-one duality. The value at one is zero for normalization genus at least two, by separating the smooth normalization and the local singularity terms. A five-node elliptic normalization gives one. There are no rational integral sections on the general slice. The split family on the slice is a line and a pencil of residual plane quartics per line. A smooth residual gives zero at one. A one-node residual gives one after the line factor is included, by the node factor $1-t+t^2$. A simple tangency with a smooth residual still gives zero. The residual-pencil Euler number with one mark is 55, so there are $55+8=63$ one-node fibres per line. Subtracting $2875\cdot63$ leaves $s=9017400$.
* **Hodge degree.** The nonseparating boundary consists of the six choices of a retained node on each of the 17601000 rational plane fibres computed in [the previous integral](QUINTIC_FIVE.md#the-plane-calculation). The relation $12\lambda=\delta_{\rm irr}$ gives $\lambda=8800500$.
* **Tail degree.** A line can be attached at four points to the normalized binodal residual quartic. A conic can be attached at six points to its elliptic residual cubic and contributes twice the tail degree. This gives $D=4\cdot2875\cdot1185+12\cdot609250=20938500$.

The resulting [plane excess](../../../data/X5/modular/elliptic_geometry.csv) is 96679500. Subtracting this and 46 from $A_5=12129909700246$ gives the value of $E$ above. The other signed terms at loss five sum to $-152548737320$. The isolated elliptic term enters with coefficient $-1$.

## Reproduce or omit this input

Run `python elliptic.py` after `python quintic_five.py`. The program repeats the slice at two weight sets, checks the lower degrees, compares each candidate with the direct signed sum, varies the elliptic coordinate in that comparison and tests all the affected prefixes in the shared system. All these candidates have zero cover. To use them with [read_shared.py](read_shared.py), pass `--elliptic` and omit `b_5_5` through `b_5_47` from a full assignment through rank ten. The flag includes `--degree-five`. The [separate scroll calculation](SCROLL.md) can be added using `--scroll`.
