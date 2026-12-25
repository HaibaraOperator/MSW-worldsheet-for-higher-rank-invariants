# Degree-five curve factors on the quintic

[Shared curve equations](SHARED.md) · [Small-curve conventions](FACTORS.md) · [Calculate](quintic_five.py) · [Contributions](../../../data/X5/modular/degree_five.csv) · [Counts by rank](../../../data/X5/modular/degree_five_counts.csv) · [Geometry](../../../data/X5/modular/degree_five_geometry.csv)

With the extra hypotheses below, `b_5_6` through `b_5_47` can be supplied to [read_shared.py](read_shared.py) using `--degree-five`. The 42 substitutions remove 6, 6, 9, 10 and 11 choices first appearing at ranks 6 through 10. They leave `b_5_5` open. In particular the first undetermined elliptic contribution affects many different surface indices. The 42 substitutions by themselves do **not** supply 42 numerical MSW indices.

The optional [genus-one Euler integral](ELLIPTIC.md) adds the remaining elliptic factor and gives 146 numerical candidates under additional assumptions. The tables on this page work independently of that step.

## Hypotheses

This calculation uses the [fixed-polynomial incidence hypothesis](SHARED.md#hypothesis-and-scope) and the following additional geometry on a general smooth quintic. The formula is conditional even when the arithmetic checks pass.

* The plane-section relative Hilbert schemes have the indicated virtual adjunction Euler numbers with the signs used below. We use the duality law for the integrated series including degenerations. The split-plane contribution to its slope is the sum given below, including any singular contacts.
* The nonplane supports exhaust the following list. There are disjoint isolated components and their transverse thickenings, a moving residual quartic with a different line, smooth genus-two curves, and smooth elliptic quintics. The latter two have the signed symmetric-power factors used below. The genus-two multiplicity is inferred from the earlier surface calculation. The residual quartic has positive normalization genus. The lower-degree isolated families and the signs of their marked charts are as in [FACTORS.md](FACTORS.md).
* We use the Euler weight of a transverse intersection on the pencil of quartics meeting the second line, with the indicated overall sign even at colliding marks and special members. This local weight and completeness of the support list require geometric verification. The checks of low orders alone would not suffice.
* The genus-zero section on map space is transverse away from the multiple-line locus, with the standard normal obstruction bundle on that locus. The description of rational curves used here agrees with [Johnsen and Kleiman](https://arxiv.org/abs/alg-geom/9510015). The arithmetic computes the plane contribution internally.

## The plane calculation

Let $i$ be the loss and $n=i-5$ the absolute Euler characteristic. A plane section has arithmetic genus six. Write $U_i$ for the relative Hilbert calculation over the Grassmannian of planes in projective four-space. The [tautological integral](../fixed_msw/pencil_marks.py) gives, in order from zero to eleven,
$$
 (10,-1200,58500,-1189250,48854725,-192659820,
 70471850,42045000,64909875,86467300,108085635,129702750).
$$
For $i>5$ the continuation is
$$
 U_i=U_{10-i}+(i-5)D,\qquad D=21617125 ,
$$
where negative indices vanish. On the integral locus, Serre duality on rank-one torsion-free sheaves and the difference of the two projective section dimensions give the law as in the [sextic calculation](FACTORS.md#sextic-triple-fibres). Positive normalization genus gives zero slope, and a rational six-node fibre contributes one.

Write $N=2875$, $C=609250$ for the line and conic integrals. A line with its own residual quartic and a conic with its own residual elliptic cubic are plane sections. Put $Q(t)=3-198t+1575t^2-198t^3+3t^4$ for the [quartic integral](QUINTIC_QUARTIC.md) per line. At an ordinary transverse node, removing the two smooth preimages and summing the punctual Euler numbers gives the factor $1-t+t^2$. It equals one at $t=1$. The corresponding integrated split-plane slope is $NQ(1)+C$ under the first hypothesis. Subtracting gives $17601000$ rational plane fibres.

The ambient genus-zero Euler class in degree five, less $N$ times the corresponding integral for maps to the line with the two normal obstruction bundles, gives $229305888887625$. The plane fibres enter once by normalization. Thus there are $229305871286625$ rational supports left for the isolated calculation. [ambient.py](ambient.py) sums the weighted trees directly. The program checks the tree isomorphism classes, automorphism orders and total labelled tree counts, repeats the integrals with two sets of weights and tests the duality law through length eleven.

## Other supports and signs

A residual plane quartic and a line different from its own residual line give $N(N-1)$ ordered choices. Among the planes through the first line the planes meeting the other form a pencil. The same quartic integral in their projective three-space gives $M(t)=2+55t-114t^2+55t^3+2t^4$. The disjoint and meeting terms per choice sum to
$$
 \frac{t^4(Q-M)+t^3(1-t+t^2)M}{(1-t)^2}
 =t^3\left(M+\frac{tQ}{(1-t)^2}\right).
$$
In particular $U_3+2N(N-1)=15336250$ reproduces the earlier value. At loss four, subtracting the plane and quartic-line terms from the independently stored factor gives a signed genus-two multiplicity of $74913838000$. Its assumed continuation is this number times $t^4(1-t)^2$. Thus the comparison at four is a normalization, while the earlier losses are checks.

For isolated supports use the transverse partitions from [factors.py](factors.py), now including multiplicity five on the line. Subtract a conic chosen with its own residual elliptic cubic, since this is already in the plane family. The conversion from absolute characteristic contributes $(-1)^{P_5}=-1$. A smooth elliptic quintic has zero Euler numbers of positive symmetric powers, leaving a single unknown term $-E t^5$. This explains the blank in the `B` field at five. In particular $B_5(6)=240451632304225$ independently of $E$ under these assumptions.

Run `python quintic_five.py` after `python shared.py`. The program checks both signs of a simultaneous integer assignment, inverts the selected coordinates at every affected rank, and writes the signed summands for every loss used by the shared system. The separate [degree-fifteen calculation](SCROLL.md) can be added with `--scroll`.
