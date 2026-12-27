# A graph line above degree $3k$

[Program](outer_graph.py) · [Independent checks](outer_graph_check.py) · [Quadric subtraction](QUADRIC_OVERLAP.md) · [Line frames](FRAMED_THREE.md) · [Combined tables](COMBINED.md)

These are conditional fixed-polynomial counts. The five accepted values add 19 numbers at ranks seven through ten. The optional GV expansion helped isolate the discrepancies with the two-quadric count and was used to compare the hypotheses. The geometric program runs without that expansion. No change of stability is used.

| Model | $n$ | Loss | $B_n(i)$ | Changes | Comparison |
|---|---:|---:|---:|---|---|
| X5 | 16 | 8 | 48,704,867,317,927,940,071,375 | [8 across both losses](../../../data/X5/modular/outer_graph_changes.csv) | [Both](../../../data/X5/modular/outer_graph_checks.csv) |
| X5 | 16 | 9 | 1,128,527,233,543,382,740,580,000 | [Pieces](../../../data/X5/modular/outer_graph_pieces.csv) | [Balance](../../../data/X5/modular/outer_graph_balance.csv) |
| X6 | 10 | 6 | −1,579,653,186,719,876,388 | [4](../../../data/X6/modular/outer_graph_changes.csv) | [Check](../../../data/X6/modular/outer_graph_checks.csv) |
| X8 | 7 | 5 | 81,555,128,475,796,736 | [7 across both losses](../../../data/X8/modular/outer_graph_changes.csv) | [Both](../../../data/X8/modular/outer_graph_checks.csv) |
| X8 | 7 | 6 | 2,254,858,682,680,566,016 | [Pieces](../../../data/X8/modular/outer_graph_pieces.csv) | [Balance](../../../data/X8/modular/outer_graph_balance.csv) |

**Failed test.** On X6 at degree 10, loss 7 the same virtual prescription gives $-34\,259\,972\,298\,394\,794\,192$. The optional series is higher by $220\,752=28\cdot7\,884$. See the [trial](../../../data/X6/modular/outer_graph_trial.csv) and [profiles](../../../data/X6/modular/outer_graph_exception.csv). The geometric substitution omits it. A numerical adjustment would require an independent reason. The sextic has both partial vertical fibres and three remaining lists starting in rank two. Neither source of a correction has been settled.

## Scope of the cubic count

Use $n=3k+1$, $t=k-1$, $f=k+1$, $j=2,3$, $i=f+j$. Put $s=h^0(X,H)$, $m_a=h^0(X,aH)$, $e=e(X)$, and let $N$ count graph lines. Through plane residual $k$ use the [ordinary flags](BOUNDARY.md). Use the [quadratic frame](QUADRIC_FRAMES.md) minus its pencil subtraction with virtual dimension $m_2-2t+P_t-j$. At these losses we **assume** this difference extends to excess fibres, including those with more than one missing condition. The elementary two-dimension argument of the preceding range need no longer apply. We also assume the compact cubic presentation below accounts for the remaining integral, with the displayed weights on repeated components, improper minors and their intersections with earlier strata. These are local weight and support hypotheses. An agreement in the last column does not prove them.

The [X5](../../../data/X5/modular/outer_graph_exception.csv) and [X8](../../../data/X8/modular/outer_graph_exception.csv) lists use the first-surface and projection tests. The program bounds higher first equations and unstable splits outside the ordinary planes. On a first cubic $S$ put $D=I_{C/S}^\vee$. A section in twist minus one forces a large plane cut by the short-unit bound. At $j=2$ the remaining lists for $D$ begin in rank three at slope zero with no allowance. Use the linear square of [the graph argument](FRAMED_THREE.md) with its three units. For $j=3$ use one mark or a new graph quotient. We assume any residual two-section presentation on X5 contributes no additional signed term after the earlier flags. In particular the projection tests alone do not identify the relevant signed integral.

### Two columns

The linear square has characteristic $3s$. At $j=2$ the required characteristic of $D$ is $m_3+P_n-i-3n=3s-4$. Thus a pure degree-one quotient of the square inclusion is $\mathcal O_R(-5)$. Dualizing with twist minus one gives $\mathcal O_R(2)$. For the three quadratic generators on the line take
$$
 A=\ker(\mathcal O_X^3\to\mathcal O_R(2)),\qquad W=H^0(A(1)),\qquad w=\dim W=3s-4.
$$
There are $3(s-2)$ linear columns vanishing on the projected line and two adjacent binary syzygies. A unit on the original square picks a hyperplane in the space of columns of the transposed square. Keeping this two-plane and forgetting its completion gives $\operatorname{Gr}(2,W)$. Equivalently, the three-plane flag integral is $3\binom w3=(w-2)\binom w2$. For a fixed two-plane the choices of completion form a projective space of Euler number $w-2$.

When restriction to the two binary syzygies has full rank, the columns form a graph of a linear map to the vanishing columns. The minors have no common zero on $R$. For proper minors the quotient of $A$ by the columns is the ideal of the union of the net and $R$, up to twist. The net has genus minus one $2m_3-3m_2$, so adjoining the disjoint line gives the required $P_n-i$. The program checks all restriction ranks by enumerating the binary Grassmannian. We require restoration of the deficient and common-factor strata with the compact weight. The dimension $2(w-2)$ is even, giving the proposed normalized term $(-1)^fN\binom w2$.

### One extra loss

For the one-point quotient of the ideal impose the scalar condition on $A$ before choosing the two columns. Use the virtual ranks three off the graph and four on it. Subtract the free point term. For the new unmarked case take a generating hyperplane in binary cubics. Its parameter space has Euler number $4-2$ after removing the evaluation curve. Multiplication by the linear forms fills the five quartics, leaving $w-1$ columns. The space of hyperplanes has dimension three, and the generic one-point incidence also increases dimension by three. The loss changes parity in both cases.

For a vertical pair assume the [critical incidence](MARKED_NETS.md#vertical-double-points) with one extra independent quotient direction. Keep the two generators of $\mathcal O_R(1)$ and take a common independent third row for the pair. With the quotient directions fixed the space of relations is the sum of the five-space for the graph and the three linear forms through the projected point. The distinguished column has zero third row. Requiring the two other entries to vanish there leaves three choices in projective Euler number off the projected graph line. The second column is a line in the quotient seven-space. We use the compact incidence weight $3\cdot7$ per vertical pair, assuming the lost multiplier fixes the relative scale.

On X8 this combined weight has a second description. In the ordinary mark count the drop by one in evaluation rank gives $w-1$ extra choices at each point of the conjugate graph, including the contacts. Its Euler number is two. For the vertical term on the projected line evaluate the distinguished column in the graph kernel restricted to the **whole** double fibre. The binary relation and both normals then contribute, leaving two choices. Even at a contact, in parameters with graph ideal $(v,z)$ the second projected normal has component $z^2$ modulo $v$ on the transverse slice. Its class in $(v,z)/(v,z)(v,z^2)$ along the slice survives. The two supports therefore give opposite corrections of $2(w-1)$. We assume these two incidences have the same local sign after normalization.

With $v$ the Euler number of vertical pairs, use $v=0,4$ on X5 and X8 respectively. The additional cubic term at $j=3$ is
$$
 (-1)^f N\left[(3e+4)\binom{w-1}2-e\binom w2+3v(w-1)\right].
$$
The unsuccessful sextic trial sets $v=e$ by taking the residual point of the triple fibre.

## Checks

```sh
python -B outer_graph.py
python -B outer_graph.py --gv
python -B combined.py --gv --verify --without-outer-graph --dest before
python -B combined.py --gv --verify --dest after
python -B outer_graph_check.py --before before --after after
```

For the polynomial check disable later specializations in both runs. The checker also compares the two-column count by completion and the marked residual term by an independent point-series expansion.
