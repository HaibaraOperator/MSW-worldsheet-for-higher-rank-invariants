# Restriction to a hyperplane and the last ordinary term

[Combined coverage](COMBINED.md) · [Restriction calculation](split_axes.py) · [Verification](verify_split.py) · [Last term](terminal_axes.py) · [Verification of the two cutoffs](verify_terminal.py)

The new tests give **12 conditional equations**. Each still has unknown curve counts in the geometry-only calculation. The optional [GV recursion](GV_RECURSION.md) makes all 12 numerical. Five are at rank eight and seven at rank nine. The calculations retain the [signed overlap, duality and gluing assumptions](RESTRICTION_AXES.md#range-ties-and-the-signed-count), the [two-source tests](PAIRED_AXES.md) and the extra zero-correction tilt hypothesis for the weighted models. No wall-crossing formula enters either branch. No previous numerical index changes.

| Model | Rank | Folded degree | Grade $j$ | Geometric equation | Numerical with GV |
|---|---:|---:|---|---|---|
| X5 | 8 | 10 | 71 | [Restriction](../../../data/X5/modular/split_axes_terms.csv) | [Index](../../../data/X5/modular/split_axes_gv_polar.csv) |
| X5 | 9 | 18, 19 | 95–96, 97 respectively | [Last ordinary term](../../../data/X5/modular/terminal_axes_terms.csv) | [Indices](../../../data/X5/modular/terminal_axes_gv_polar.csv) |
| X6 | 8 | 6 | 42 | [Restriction](../../../data/X6/modular/split_axes_terms.csv) | [Index](../../../data/X6/modular/split_axes_gv_polar.csv) |
| X8 | 8 | 3, 4 | 30, 28–29 respectively | [Restriction](../../../data/X8/modular/split_axes_terms.csv) | [Indices](../../../data/X8/modular/split_axes_gv_polar.csv) |
| X8 | 9 | 5, 8 | 40, 39–40 respectively | [Restriction](../../../data/X8/modular/split_axes_terms.csv) | [Indices](../../../data/X8/modular/split_axes_gv_polar.csv) |
| X8 | 9 | 7 | 40 | [Last ordinary term](../../../data/X8/modular/terminal_axes_terms.csv) | [Index](../../../data/X8/modular/terminal_axes_gv_polar.csv) |

Each new row has zero proper multicover. `check` rows reproduce the preceding endpoint polynomial or its GV specialization. The exact rational shift of $j$ is included in `q_power`. On the full system the 12 equations add seven independent curve directions before specialization. They remove five independent inputs without GV and twelve with GV.

## The two rank-one factors

Use the [section notation](SECTION_AXES.md#forcing-a-transverse-map) in the kernel case. For the torsion-free restriction $K$ on the integral hyperplane $S$, write
$$
0\longrightarrow T'\longrightarrow K\longrightarrow I_W\longrightarrow0,\qquad
\deg T'=w-v,\qquad \deg I_W=-w.
$$
Here $v=D-b-k$, $D=kr-d+y$, and $x$ is the initial positive ideal degree. The original primitive torsion $T$ of degree $k-D+x$ injects into $T'$. This is an isomorphism generically on $S$, and purity rules out any kernel. In particular $x-b\le w\le x$. The last inequality uses the hyperplane cut of the degree-$x$ curve. Also $-k/2-w>k\beta$ for $\beta=d/(kr)-r/2$. Indeed $I_W$ is a pure quotient of the positive part and the kernel of the map to it has ordinary rank-one slope $-1>\beta$ modulo torsion.

For every allowed $b$, test all integral $w$ in this interval. In the cases used here $v\ge x$. Adding the two primitive characteristic bounds gives
$$
\chi_{\min}=M+m_1-b-P_b\le\chi(K)\le 2m_1+P_w+P_{v-w}.
$$
If the set is empty the corresponding $b$ is excluded. Otherwise the largest surviving $w$ replaces $x$ in the two unwanted section bounds of the [endpoint test](ENDPOINT_AXES.md). If the semistable bound fails and $2w\le v$ for all remaining $w$, the maximal destabilizing subsheaf cannot lie in $T'$. It maps nontrivially into $I_W$. Its degree $-z$ therefore gives the sharper bound $2z<v$. For either construction keep every degree $a=b+z$ satisfying the original slope and two characteristic bounds.

The independent check sums the two surface estimates in the curve convention. The [X5](../../../data/X5/modular/split_axes_bounds.csv), [X6](../../../data/X6/modular/split_axes_bounds.csv) and [X8](../../../data/X8/modular/split_axes_bounds.csv) logs contain 61 cases over nine restriction tests. The argument by the maximal subsheaf is used only when its nonzero projection is guaranteed.

## An additional pencil bound on X8

Two rows have $k=2$, $v=8$, $\chi(K)\ge20$ and possible $w=0,1,2,4$. Write $C$ for the earlier rank-one surface section bound and $b_2$ for its restriction to a general pencil curve. Suppose no transverse saturated kernel has $z\le4$. Every section of $K(2)$ must then lie in $T'(2)$. Every map $K\to\mathcal O_S(-2)$ must vanish on $T'$, since otherwise its kernel would have $z\le8-4=4$.

Restrict $K^\vee(-1)$ once to a general pencil curve. On the curve the two factors have degrees $w-2$ and $6-w$. This gives
$$
\begin{aligned}
h^0(K(2))&\le C(w-4),\\
h^2(K(2))=h^0(K^\vee(-1))&\le C(w-4)+b_2(w-2)+b_2(6-w).
\end{aligned}
$$
One can restrict the section maps directly into the dual of the restriction. A map vanishing on the pencil curve factors through the target twisted down by one. The two factors on the curve remain rank one, and the upper bound also follows by applying the left-exact dual to the restricted sequence. The sum is at most six, contradicting $\chi(K(2))\ge20-12=8$. This gives the required smaller cap on $z$ in degree three at rank eight and degree five at rank nine. The [earlier layer](../../../data/X8/modular/split_axes_previous.csv) is zero on both sides through the previous grade by the forced-cut test.

## Ending on the ordinary side

Let $H=(r-1)(kr-2d)/(2r)$, $h=\lceil H\rceil-1$. The [two assignments](LINE_AXES.md#assigning-the-two-additional-pairs) alternate. After the ordinary term at $h+m$, every residual degree removed on that side is at most $m-1$. The complementary term at $m-1$ removes ordinary degrees at most $h+m-1$. Thus the finite list can stop with ordinary degree $h+m$ and complementary degree $m-1$.

The program tests all remaining full pairs against **these separate cutoffs**, including the first omitted complementary term. It tests the proper-image replacements through $m-1$, the kernels through $h+m$, and bounds the strictly increasing order by $2(h+2m-1)+1$. The new rows in this calculation require no positive-degree lift. The signed weight of each retained term is unchanged. The [X5](../../../data/X5/modular/terminal_axes_previous.csv) and [X8](../../../data/X8/modular/terminal_axes_previous.csv) checks show that the removed term vanishes through every earlier grade. The verifier reconstructs all retained pair degrees and both cutoffs.

## Reproduction

Use the following commands from `code/python/msw_modular`. Omit `--gv` to compute with geometric inputs alone. The final command recovers the previous combined tables under a separate directory.

```sh
python -B split_axes.py --gv
python -B terminal_axes.py --gv
python -B verify_split.py
python -B verify_terminal.py
python -B combined.py --gv --verify
python -B combined.py --gv --verify --without-split-axes --dest previous
```
