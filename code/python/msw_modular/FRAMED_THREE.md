# A section-free cubic at degree one on X6 and X8

[Generator](framed_three.py) · [Base calculation](DUAL.md) · [Earlier cubic cases](CUBIC_LIFTS.md) · [Series reader](read_cubic_lifts.py)

This is an **optional further specialization** of the two-orientation tables. Its extra hypothesis concerns the restoration of 26 degenerate choices per graph line. The signed open count and each restoration are separate columns in the files. No jump between stability conditions is used.

| Model | $j$ | $q$ power | [Geometric formula](#the-count) | With optional GV | Remaining rank-three inputs with GV |
|---|---:|---:|---|---:|---:|
| X6 | 6 | $-149/72$ | $9B_8(4)-6\,067\,405\,702\,091\,700$ | −6,826,019,625,144 | 11 |
| X8 | 5 | $-13/6$ | $-9B_5(3)-99\,454\,262\,877\,184$ | 1,377,997,419,776 | 9 |

| Model | Plane profiles | Pieces | Exact family | GV pieces | Exact family with GV |
|---|---|---|---|---|---|
| X6 | [Two lists](../../../data/X6/modular/frame_profiles.csv) | [Factors](../../../data/X6/modular/frame.csv) | [12 directions](../../../data/X6/modular/modular_form_r3_frame.csv) | [Factors](../../../data/X6/modular/frame_gv.csv) | [11 directions](../../../data/X6/modular/modular_form_r3_frame_gv.csv) |
| X8 | [Two lists](../../../data/X8/modular/frame_profiles.csv) | [Factors](../../../data/X8/modular/frame.csv) | [10 directions](../../../data/X8/modular/modular_form_r3_frame.csv) | [Factors](../../../data/X8/modular/frame_gv.csv) | [9 directions](../../../data/X8/modular/modular_form_r3_frame_gv.csv) |

Without GV the new equation trades an index for a curve factor already used at higher rank. To use it together with `dual_polar.csv`, impose this equation once on `u_1_6` for X6 or `u_1_5` for X8. In the raw variables the corresponding curve is `b_8_4` or `b_5_3`. In the GV calculation the replacement is numerical. Neither has a cover correction.

## The linear presentation

Assume the geometry and projection hypotheses of the [cubic section test](CUBIC_LIFTS.md). Let $k=3,2$, respectively. Project the weighted cover first to $\mathbb P^3$ and then to $\mathbb P^2$, using the extra ordinary coordinate $y$ and sheet coordinate of weight $w=2,4$. Write $F$ for the CM hull, $G=\mathrm{Ext}^1_X(F,\mathcal O_X(-2))$ for its twisted cubic dual. Test the loss $i=k+1$. Consider the residual case $H^0(F)=H^0(G)=0$.

The two possible plane lists spend all the allowance on the opposite no-section condition. Thus the sheaf is already CM. The saturated first plane term has slope $-1$, rank three and zero discriminant. It equals $\mathcal O(-1)^3$. The next slope is strictly less than $-2$, so multiplication by $y$ preserves the first term after twisting. This action is a three-by-three matrix of plane linear forms.

The first term generates the full generic module. Indeed for image degree $s=1,2$ the moment inequality requires $3M\ge s(6k-1)$ and every possible layer moment $M$ is smaller. The relation with $y$ therefore gives an injection
$$
 0\longrightarrow F_0\longrightarrow F\longrightarrow Q\longrightarrow0,\qquad
 0\longrightarrow\mathcal O_X(-2)^3\longrightarrow\mathcal O_X(-1)^3
 \longrightarrow F_0\longrightarrow0 .
$$
The determinant is monic cubic in $y$. The surjection onto the generated image is generically an isomorphism and $F_0$ is pure. Depth gives purity of the one-dimensional quotient. Its degree is one and its characteristic is $-5$. On the generic cover $Q=\mathcal O_R(-6)$ for a graph line $R$. Applying duality gives
$$
 0\longrightarrow G\longrightarrow M\longrightarrow\mathcal O_R(2)\longrightarrow0,
 \qquad
 0\longrightarrow\mathcal O_X(-1)^3\longrightarrow\mathcal O_X^3\longrightarrow M\longrightarrow0 .
$$
Since $G$ has no sections, the three generators map to a basis of $H^0(\mathcal O_R(2))$. This fixes their basis up to the common scalar. With coordinates $s,t$ on the projected line and $x,y$ two equations through it (now using $y$ as a line equation), choose the row $(s^2,st,t^2)$. Each relation lies in the eight-space
$$
 W=\langle x e_a,y e_a\ (1\le a\le3),\,(-t,s,0),\,(0,-t,s)\rangle .
$$
The remaining basis change is precisely the choice of a three-plane of relations $V\subset W$.

### Stability and the open locus

For a nonzero determinant choose a general plane projection making it monic. The projected module of $M$ is free in three generators and their first $k-1$ sheet multiples. For a subsheaf, filter its plane projection by these summands in increasing sheet degree. The generic ranks of successive images in the graded pieces increase weakly, by multiplication by the sheet variable up to the top degree. Each plane piece of rank $a_j$ has slope at most $-jw$. This bounds the average by the slope of $M$. Equality requires constant ranks and zero defects in the degree bounds. For a saturated subsheaf the first plane term then contains a constant section, by saturation in the trivial bundle and trivial determinant. Such an equal-slope term loses at least one unit of curve degree on restriction to the kernel $G$. The integral gaps for proper degrees one and two are strictly larger than the slope loss $1/3$ in the whole sheaf. This yields strict stability. Conversely the resolution gives the two section vanishings by duality and $\chi(Q)=-5$.

The open Grassmannian has dimension 15. The expected smooth weight is also suggested by deformation of the sections. The maps from $H^0(M)$ and $H^0(M(1))$ to the sections on the line are onto. Duality gives $H^1(F(2))=H^1(F(1))=0$ from the sequence for $F_0$, so the three generators and their linear relations lift. We assume this presentation describes the local critical weight, including nonreduced determinants and the rigid-line condition.

## The count

The total Grassmannian has Euler number 56. Here is the decomposition of its zero-determinant part.

* A constant annihilating row puts the three columns in a two-plane in the target. This two-plane determines a pencil of binary quadratics. Without a common root the space of available columns has dimension four. With a common root it has dimension five. The two pencil strata have Euler numbers $1,2$, giving $4$ and $20$ respectively.
* Otherwise the primitive annihilating row has degree one. A degree-two row would make all column wedges proportional by constants and leave at most two independent columns. Three independent linear entries give the Koszul columns. Their restriction to the graph would require that row to be proportional to the base-free quadratic row or that all three entries vanish on the line, both impossible. Thus two entries are independent and $V$ contains $v\langle x,y\rangle$ for a constant direction $v$. Choose $v$ and a third column modulo that pair, giving $3\cdot6$ in Euler number. Remove incidences already inside a constant target plane, of Euler number $2(1\cdot2+2\cdot3)$. This leaves $2$.

The open Euler number is $56-4-20-2=30$. Equivalently, the eight weights under the coordinate torus are distinct. Of the 56 coordinate triples, 30 have nonzero determinant. The [program](framed_three.py) additionally enumerates all 97,155 three-planes over the binary field, checking 96,288 proper and 867 degenerate against the three strata.

### Additional local hypothesis

Use the [ordinary pole and complementary primitive calculation](CUBIC_LIFTS.md#overlap-and-the-exceptional-pencil) on the two section loci. We require that the missing evaluations at common or zero-determinant presentations restore the three degenerate strata with the same normalized weight as on the open locus. In particular a constant target plane with one common root gives a residual line incidence with one marked point, of the kind in [the net calculation](GRAPH_NETS.md). This argument locates the degeneracies. It does not determine the local Milnor contributions on their intersections. The hypothesis is equivalent to adding $-(4+20+2)N$ to the sum of the ordinary calculation and the open contribution $-30N$, for $N$ graph lines. The signed totals are $-441\,504$ and $-1\,652\,224$ respectively. If the restoration fails, the separate columns show precisely which terms must be reconsidered.

The first calculation uses no GV data. The optional substitution uses $B_8(4)=673\,397\,742\,496\,284$ or $B_5(3)=-11\,203\,584\,477\,440$ from the [checked positive-degree expansion](DUAL.md#optional-gv-series). The modular solver verifies the resulting families, without deciding the geometric sign hypothesis.

## Reproduce

```sh
python framed_three.py --dest rebuilt
python framed_three.py --dest rebuilt --gv
python read_cubic_lifts.py X6 --mode frame --check-and-export-form rebuilt/X6
python read_cubic_lifts.py X8 --mode frame_gv --check-and-export-form rebuilt/X8
python low/check_lifts.py
```

Use either mode with `--degree` and `--grade` for the published series through grade 1,000. The original two-orientation tables remain available independently of these extra hypotheses.
