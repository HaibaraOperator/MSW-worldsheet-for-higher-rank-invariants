# A marked graph line on the octic

[Calculation](graph_mark.py) · [Unmarked line](FRAMED_THREE.md) · [Coverage](COMBINED.md) · [Forms without GV](../../../data/X8/modular/modular_form_r3_graph_mark.csv) · [Forms with GV](../../../data/X8/modular/modular_form_r3_graph_mark_gv.csv)

The candidate for $(r,d,j)=(3,1,6)$ on X8 has exponent $-7/6$ and no cover. It is **conditional**, especially on the local weights of marked presentations, the bundle identification and the restoration of zero determinants. The checks on the modular expression cannot prove these assumptions.

| Inputs | Two orientations | Including open presentations | Including proposed restoration |
|---|---:|---:|---:|
| [Geometry, constant part](../../../data/X8/modular/graph_mark.csv) | 21,795,170,681,077,504 | 21,795,171,193,384,960 | 21,795,171,592,456,064 |
| [With GV](../../../data/X8/modular/graph_mark_gv.csv) | −79,586,213,330,688 | −79,585,701,023,232 | −79,585,301,952,128 |

Add $-8 B_5(4)+2368 B_5(3)$ in all three columns of the first row. The [optional GV expansion](GV_RECURSION.md) gives $-581\,916\,393\,521\,216$ and $-11\,203\,584\,477\,440$ respectively. With geometry alone the new equation trades one index for a curve parameter shared with higher ranks. The rank-three dimension stays ten. With GV the dimension drops from eight to seven.

## The residual presentations

Use the [two orientation hypotheses](CUBIC_LIFTS.md#geometric-scope) on a generic double cover. The [geometric](../../../data/X8/modular/graph_mark_incidence.csv) and [GV](../../../data/X8/modular/graph_mark_gv_incidence.csv) calculations include every earlier grade of the sector, with the [unmarked contribution](FRAMED_THREE.md) at loss three. The ordinary pairs have $x=0,1$, the complementary curve has degree five and the signed width is $-8$. We take the residual case with neither section, in the conventions of the unmarked calculation. No wall-crossing formula enters.

For a CM hull $F$ let $J=F(1)$. Of four [projected profiles](../../../data/X8/modular/graph_mark_profiles.csv), two survive. The first plane term $E$ of $J$ is a semistable rank-three bundle with $c_1=0$ and $c=c_2\le1$ after the opposite no-section test. The remaining ordinary coordinate preserves it after twisting, by the gap. The two sheet copies generate in full surface degree by the same moment test as before. The ordinary module with projection $E$ pulls back into $J$ with pure quotient by depth. Its degree-one quotient lies over a graph line $R$. With no point defect, before twisting by one, this quotient has characteristic $-6+2c$. Dualizing gives a generated line quotient of the transposed ordinary presentation pulled back to the cover, with target $\mathcal O_R(3-2c)$. The sections must map injectively. If there is a point defect, the preceding hull gives the quadratic target in [the original frame](FRAMED_THREE.md).

We use stability of the kernel under the same filtration criterion as for the unmarked frame. With a nontrivial plane bundle the equal-slope first piece of a saturated submodule also contains a section. Indeed it has $c_1=0$ and $c_2\le1$ by semistability of the quotient. For a line use saturation and for rank two use plane Riemann–Roch. Its section cannot vanish in the line quotient. The strict first-degree gaps for proper surface degree one and two exceed the loss of $1/3$ in the reduced slope. Point defects preserve this strict slope inequality.

## Linear square and a mark

Take the relation space $W$ of dimension eight in [the quadratic presentation](FRAMED_THREE.md#the-linear-presentation). Let $V\subset W$ be the three-space of columns. Project $R$ to the ordinary line $L=(x=y=0)$ with line coordinates $s,t$. The double cover over $L$ consists of two graph lines meeting at four simple branch points.

A quotient at $p$ vanishing on the square factors through the old line quotient. This gives $2\binom83$ in Euler number. Otherwise the restriction to the square specifies a line $[v]\subset V$ satisfying $v(p)=0$. Over $R$ the lift also requires the conormal derivative of $(s^2,st,t^2)v$ to vanish. In local coordinates take the presentation for the line ideal with its two generators. The transposed square maps to the line by this quadratic row. Writing its product with each column in the two generators gives the two additional relations on the dual square at the line. Their values are precisely these conormal coefficients. When a lift exists its choices form an affine space. Off $R$ the line quotient has zero fibre and the restriction determines the mark.

For a kernel of dimension $a$ the flags give $a\binom72$. The [flag table](../../../data/X8/modular/graph_mark_flags.csv) tests every coordinate flag and keeps the determinant condition separately. Indices are zero based in the ordered basis $x e_i,y e_i$ for $i=1,2,3$ followed by the two binary syzygies. Off $L$ take the projected point on the $x$ axis. Over $L$ take $s=1,t=0$. The branch derivative loses one of the two conormal constraints. The flag torus acts in these coordinates on each fibre, with no need for a torus action on the threefold.

| Locus of $p$ | Euler | $a$ | Proper flags | All flags |
|---|---:|---:|---:|---:|
| Off the preimage of $L$ | −296 | 5 | 59 | 105 |
| Other sheet away from $R$ | −2 | 6 | 62 | 126 |
| $R$ away from the branch | −2 | 4 | 40 | 84 |
| Branch on $R$ | 4 | 5 | 51 | 105 |

With no mark and $c=0$, the three generating sections form a base-free hyperplane in binary cubics. Its Euler number is $4-2=2$ after deleting the evaluation curve. Multiplication by linear forms spans the quartics, so the column space has dimension seven. The two torus-fixed hyperplanes omit one of the inner monomials. Each retains one adjacent linear syzygy. Of the [70 coordinate triples](../../../data/X8/modular/graph_mark_cubic.csv), 32 have nonzero determinant.
## The bundle case

For $c=1$ use the [plane bundle identification](CUBIC_CHARTS.md#the-bundle-on-x8) on the transposed side. Write $E^\vee=\mathcal O\oplus U_P$, with $0\to\mathcal O\to U_P\to I_P\to0$ nonsplit. Denote the two sections by $a,b$, with $b$ vanishing at $P$. The map $\lambda:E^\vee|_L\to\mathcal O_L(1)$ is an isomorphism on sections of $E^\vee$ over the plane. The ordinary coordinate action $A:E^\vee\to E^\vee(1)$ obeys $\lambda A|_L=0$ when the coordinate vanishes on $L$. The target of this linear constraint has dimension nine. It is reached using maps to the two sections, since $H^1(E)=0$ and the splitting on $L$ is trivial or $(0,1,-1)$. The expected local dimension is therefore
$$
  2+6-5+(21-9)=15 .
$$
Here the dimensions come from $P$, the line map, bundle automorphisms and the remaining action. The endomorphism dimension in twist one is as in the unframed bundle calculation.

Use the torus preserving the coordinate line $L$ on the ordinary presentation. At a fixed object project from a coordinate point outside the support. The projection has to admit the same bundle description. The automorphisms of the pair $(E^\vee,\lambda)$ are trivial. Indeed, their difference from the identity kills both sections, so factors through $I_P$. Every such map to the bundle extends from the unit and vanishes by the section test. Scaling the remaining coordinate thus forces $A=0$. There are two possible coordinate planes containing $L$. This localization assumes the stated presentation and its identifications under change of projection, including on the nonreduced plane.

For each plane, if $P\notin L$ the line spanned by $\lambda b$ is arbitrary. The triangular action on the two sections followed by the translations of the remaining generator leaves a pencil. If $P\in L$ this line is forced by $P$ and an affine line of maps remains. Equivalently, over a field with $q$ elements, the frames number $(q^2-1)(q^2-q)q^2$ and $(q-1)(q^2-q)q^3$ respectively. The automorphism number is $(q-1)^2q^3$. This gives total Euler number $2(1\cdot2+2\cdot1)=8$.

## Local hypotheses and checks

The [separate strata](../../../data/X8/modular/graph_mark_strata.csv) use a negative weight from the dimensions 15 for the cubic system and the bundle, and 17 on the generic one-point incidence. These signs are hypotheses across the singular and branch strata. We also assume the missing loci of the signed incidence restore the deleted determinants with these same weights and no further terms. Neither localization nor the finite counts establish these identifications. The restored contribution per graph line is
$$
 -\left(5(-296)\binom72+2\binom83+2\binom73+8\right)=30\,890 .
$$
Multiplying by the [geometric line count](../fixed_msw/geometry.py) of 29,504 gives 911,378,560 including the open contribution. Use `--without-graph-mark` in `combined.py` or the `extended` and `extended_gv` families to omit this prediction.

Run in `code/python/msw_modular`. The reader verifies the affine substitutions through grade 1,000. The separate solver checks the homogeneous modular coefficients again from the specialized polar equations.

```sh
python -B graph_mark.py --gv
python -B read_cubic_lifts.py X8 --mode graph_mark --degree 1 --grade 6
python -B read_cubic_lifts.py X8 --mode graph_mark_gv --degree 1 --grade 6
python -B low/check_lifts.py
python -B combined.py --without-quotients --k 2 --gv --verify
```
