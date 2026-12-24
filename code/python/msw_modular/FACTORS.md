# Curve factors at a fixed surface charge

[Incidence calculation](INCIDENCE.md) · [Local factors](factors.py) · [Ambient integrals](ambient.py) · [Original ideal charts](../fixed_msw/CALCULATION.md#small-curve-ideals-flag-i)

The factors below enter the incidence calculation before summing over the surface equation. The numerical inputs are the ordinary and weighted hypersurface equations, their Chern data and the rank-one trace. The calculation also reuses a few directly evaluated rank-ten rows, listed below. It uses no curve-index file or identity for a change of stability.

**Scope of the geometric assumptions.** We assume a general smooth member, the support classifications below, the indicated transversality or excess normal bundles and the local signed Euler factorization of the ideal and marked-curve germs. In particular, extending the chart calculation from small numbers of marks to arbitrary lengths on these supports is a hypothesis. The two sets of torus weights check the integrals and do not prove transversality. These assumptions apply also to `I3` and `I4`. The separate cancellation assumption for `IP` is in [the incidence note](INCIDENCE.md).

## Isolated components

Write $P_d$ for [the bound on genus minus one](../fixed_msw/geometry.py). In `factors.csv` the signed coefficient $B_d(i)$ uses loss $i$ and ordinary Euler characteristic $n=i-P_d$. The isolated-support convention multiplies the coefficient at degree $d$, characteristic $n$ by $(-1)^{P_d}$. For a rigid rational component of degree $b$ with normal bundle $\mathcal O(-1)^2$ the local generating product used before this last sign is
$$
 \sum_\lambda (-1)^{|\lambda|} X^{b|\lambda|}
 t^{\sum_{(a,c)\in\lambda}(1+a+c)}
 \prod_{\square\in\lambda}(1-t^{h(\square)})^{-2}.
$$
The two ends have the same transverse diagram $\lambda$, with coordinates starting at zero. The monomial of transverse degree $a+c$ contributes $1+a+c$ to the Euler characteristic. After dividing by the ordinary free-point factor the two nested-partition counts give one inverse hook product per end. This is the principal specialization of the Schur polynomial, or the one-leg vertex. We assume the isolated parity in [the earlier monomial charts](../fixed_msw/line_ideals.py) continues over the indicated range. The coefficients through the earlier lengths are checked against direct chart counts. Only the line can have multiplicity four in this computation. An isolated smooth elliptic component enters at characteristic zero and multiplicity one. Positive symmetric powers have zero Euler number.

Raise the local series to the number of available supports and multiply for disjoint types. The program uses the binomial expansion in the number of nonempty diagrams. This includes double conics in degree four. Where a conjugate pair or residual pair belongs to a moving pencil, remove the disjoint contribution once. Moving families are added separately, with the free-point convolution performed just once at the end.

## Ambient calculation for the sextic

Write $w=2$ and $k=3$. A map of degree $d$ to ordinary $\mathbb P^3$ lifts by a section of the pullback of $\mathcal O(w)$ satisfying the monic hypersurface equation. Over the genus-zero map space put $E_b=\pi_*f^*\mathcal O(b)$. Homogenizing the lift on $\mathbb P(\mathbf1\oplus E_w)$ gives the top Chern class of $E_{kw}\otimes\mathcal O(k)$. There are no roots at infinity, since a power of a nonzero section on a reduced tree is nonzero. The projective bundle formula gives the integral of
$$
 k^{wd+1}\left[\frac{c(E_{kw})}{\prod_\alpha(1+k v_\alpha)}\right]_{4d}.
$$
Here the denominator means $\prod_\alpha(1+k v_\alpha)$ for Chern roots $v_\alpha$ of $E_w$. On a fixed edge of degree $l$ with endpoints of weights $x,y$ the numerator has weights $b x/l+(kw-b/l)y$ for $0\le b\le kwl$. The weights with $k\mid b$ cancel against the denominator. The node terms cancel as well. This leaves an ordinary product of $4d$ factors. [ambient.py](ambient.py) enumerates the trees with their degree and graph automorphisms, using [the same ambient localization convention as on X5](QUINTIC_QUARTIC.md#input-geometry).

Remove the degree-$d$ maps into a rigid line by integrating the two $\mathcal O(-1)$ normal obstruction bundles on maps to $\mathbb P^1$. This is an excess computation on the map space. The line and conic counts agree with the earlier Grassmannian and primitive-incidence calculations. In degree three the result after removing these covers is $11900417220$. The remaining rational integral triple fibres must also be removed to avoid counting them twice.

We assume that in degree three the only birational rational cases are a twisted cubic with its graph and the normalization of an integral rational triple fibre. For example, the plane projections with one ordinary double point form a family of dimension eleven. A weight-two value on the normalization adds seven parameters. The equation imposes nineteen conditions when the two heights differ, since the base restriction gives eighteen and the two unequal heights separate the two branches. For equal heights one parameter and one condition disappear. Either dimension is negative. We assume the analogous exclusion of degenerations and incidence of distinct small components except for the residual pairs described here. In particular a line and its smooth elliptic residual do not give a tree of rational components.

## Sextic triple fibres

A complete inverse image of a line is a planar-singularity curve of arithmetic genus four. Let $u_i$ be the Euler number of its relative Hilbert scheme of length $i$. The [pencil integral](../fixed_msw/pencil_marks.py) gives, at $i=0,\ldots,8$,
$$
 (6,-612,19890,-224040,93438,146484,220650,294192,367740).
$$
For the longer lengths this uses the smooth relative Hilbert scheme and expected adjunction hypothesis for the four-parameter family. On the integral locus, rank-one duality and Riemann–Roch give $u_i-u_{6-i}=(i-3)e(\overline J)$ fibrewise, taking negative lengths to be zero. Indeed integrate the difference of projective section dimensions for a torsion-free rank-one sheaf and its canonical dual over the compactified Jacobian. Positive normalization genus gives zero Euler number. We assume the rational integral fibres are general four-node fibres, of compactified Jacobian Euler number one.

The split fibres are a smooth elliptic residual and a graph line meeting at four transverse points. Their Hilbert series is $(1-t+t^2)^4/(1-t)^2$ by separating the four nodes. It has the same difference law with slope one. Hence $u_i=73548(i-3)$ for $i>6$, with $73548=u_7/4$. There are $7884$ split fibres. This gives $65664$ rational integral fibres and $11900351556$ twisted cubic graphs from the preceding excess integral. The code checks the difference law at lengths four through eight, with two weight choices.

The isolated elliptic graphs contribute $h_{1,0}[3]+\mathrm{primitive\_unit}(3)=144929232$ by the [three-mark primitive incidence](../fixed_msw/CALCULATION.md#three-marks-on-a-linear-pencil-flag-q). The resulting $B_3(3)$ equals the earlier value. In the disjoint product remove the $7884$ choices of a graph and its own elliptic residual, with their marked series. Their union has already entered the full pencil. This gives $B_3(4)=11962594566$.

## Quintic quartics

Use [the residual-plane and ambient integrals](QUINTIC_QUARTIC.md#input-geometry). Per line the plane-quartic relative Euler numbers are $(3,-198,1575,-198,3)$. The complete family has dimension two. We assume its residual quartics are integral with positive normalization genus, as expected by the dimension bound on rational plane quartics. The same Jacobian argument at genus three makes all later coefficients zero. The rational normal quartics give $242467530000$ and the rigid elliptic quartics give $3718024750$. The latter are obtained by subtracting the plane and marked contributions from $h_{1,1}[3]$ as in [quintic.py](quintic.py). The residual elliptic cubics number $609250$. Disjoint unions, including the elliptic cubic and a disjoint line, enter through the isolated product. One gets $B_4(3)=-244219693000$, consistent with the independently organized rank-two calculation.

## Other factors

On X8 use the [branch-line stratification](../fixed_msw/branch_lines.py) and graph conic integral. Remove both choices together on the same base line from the two-distinct-graphs contribution. The earlier [pencil calculation](../fixed_msw/OCTIC_PAIRS.md) checks the overlap. A few factors at slightly larger degrees follow from the original fixed-polynomial tables at rank ten where only the unpaired ideal occurs. Divide by the signed width, then remove the free-point series by triangular subtraction. The `rank10_source_grade` column gives the exact source whenever this is used. The grades are earlier than the new rows in those sectors. No new incidence value is used to seed another one.
