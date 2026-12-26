# Three corrections at degree six on X5

[Calculation](six_repair.py) · [Euler numbers](../../../data/X5/modular/dual_six_contacts.csv) · [Local tests](../../../data/X5/modular/dual_six_local.csv) · [Affected values](../../../data/X5/modular/dual_six_revisions.csv) · [Equation changes](../../../data/X5/modular/dual_six_delta.csv) · [Polar tables](DUAL.md)

At loss three the corrected prediction is **$B_6(3)=-3\,111\,341\,190\,625$**. The [earlier calculation](QUINTIC_SIX.md) gives the starting value $-3\,114\,841\,158\,125$. The following incidences change it by $3\,499\,967\,500$. The calculation uses only geometry and the rank-one modular coefficient. It requires the signed local model specified below. The optional expansion in GV invariants gives the same value independently of this correction.

| Change | Change per graph line to $B_6(3)$ | All 2,875 lines |
|---|---:|---:|
| A quartic with an attached conic | $+1\,218\,500$ | $+3\,503\,187\,500$ |
| Collinear triples incident to the graph | $-1\,118$ | $-3\,214\,250$ |
| Coincident plane with matching first derivative | $-2$ | $-5\,750$ |

Use the earlier incidence, point reduction, general position, tangency and sign hypotheses with the three corrections here. In particular we assume that the conic family has its smooth one-dimensional sign, even on special members, and that the excess punctual quotients have the same normalized weight as the skew family on its closure. A local Euler calculation does not compute the Behrend function along that closure. This is a conditional geometric result. No wall formula, reference curve index or GV input enters `six_repair.py`.

## One incidence suffices for a conic

Fix a line $R$. In a plane through $R$ the residual quartic $F$ has $\chi=-2$. A smooth conic $A$ has $\chi=1$. The union has the required $\chi=-2$ precisely at intersection length one. The plane of $A$ is skew to $R$ in general position. For each $p\in A$ the plane spanned by $R,p$ meets that of $A$ exactly at $p$. The quintic equation puts $p$ on $F$ since it is off $R$. Thus the incidence has Euler number two for each conic. The conic count $609\,250$ follows from the independent [ambient calculation](../fixed_msw/geometry.py) with two choices of weights. This family contributes with the opposite sign to the isolated quartic with two distinct lines, whose count is unchanged.

## The line supporting three unit values

Let $D\ne R$ meet $R$ at $p$ and let $F$ be the residual quartic in their plane. For a length-three divisor $Z\subset D\cap F$ the [original calculation](QUINTIC_SIX.md#three-marks-on-the-graph) allowed both hyperplane choices in Euler number. If $Z$ contains $p$, only $S_p=T_pX$ is allowed.

Indeed inside a hyperplane $S$ containing the plane take linear equations $x,y$ of $R$ and write the surface equation as $xf+yg=0$. On the line use $x=at,y=bt$ with $(a,b)\ne(0,0)$. The equations $xw=-g,\ yw=f$ modulo $t^m$ for multiplicity $m>0$ are solvable precisely when $f(0)=g(0)=0$ and $af+bg=0\bmod t^m$. The former requires the tangent hyperplane. The latter says that the divisor lies on the residual quartic. This checks the full local length, including double and triple roots.

To count the excess choose the complementary point $q$ in the cut of length four. Write $a_F=e(F\cap R)$ and keep the earlier $T=-1131$. If $q\ne p$, it specifies the line through $p$ and contributes
$$
\int a_F(e(F)-a_F)=(T-4+12)-12=-1135.
$$
For $q=p$ the cut needs multiplicity at least two. Each incidence $p\in F\cap R$ gives one tangent choice except when the tangent is $R$. For each $p$ exactly one plane has contact in that direction, by immersion of the Gauss curve. At the fifteen singular points of $F$ along $R$, all lines through $p$ other than $R$ work, of Euler number one. This gives $4-2+15=17$. The excess to delete is $-1118$, so the collinear count increases from $19\,284$ to $20\,402$.

Alternatively the one-hyperplane integral before selecting $S$ is $2(e(X)+2)-4=-400$. Its part over $p\in F$ is $\int a_F(e(F)-a_F+1)=T$. Off that part both hyperplanes work. Over it one always works and the other requires a simple cut at $p$ with $q=p$. This gives $2(-400-T)+T+2-15=318$ for the intersecting lines, before restoring the skew lines.

## The critical ratio moves

Take the plane quintic containing $R$ with a degree-one coprime quotient pair on $R$. Where the pair takes the critical value, choose the first linear generator as $y$ on $X$ and write the second as $xf+c\,y$, with $R=(x,y)$ and local parameter $z$ on $R$. The pair specifies a fractional linear function $\rho(z)$. The local ideal then uses $xf-\lambda y$ with $\lambda=\rho-c$ up to terms absorbed by $xy,y^2$. In particular $\rho'(0)\ne0$ does **not** imply $\lambda'(0)\ne0$.

In the two-generator chart one has $f(0)=\lambda(0)=0$. For a cyclic length-two quotient with direction $(X,Y,Z)$ and initial values $(U,V)$ the linear equations are
$$
YU=0,\qquad(f_xX+f_z Z)U=YV,\qquad
(\rho'-c')ZU=XV .
$$
Terms proportional to $XU$ can be absorbed by translating $V$. With $U=0$ there is no dependence on the derivative. With $U=1$ and $X\ne0$ one solves for $V$. The extra case is $U=1$, $X=Y=0$, $Z=1$, which requires $f_z=0$ and $\rho'=c'$. The semisimple quotient is unchanged.

The condition $f_z=0$ picks the unique plane through $R$ tangent to the residual quartic in the direction $R$ at $p$. In terms of the three normal derivatives $A(p)$ of the quintic on $R$, its direction annihilates both $A(p)$ and $A'(p)$. The Gauss map is immersive by hypothesis, so the other coordinate ratio $c$ in this chart has nonzero derivative. This remains true at the parabolic points. With fixed value and fixed nonzero derivative, the fractional linear maps form an affine line. The remaining choices of $V$ and the lift of the generator are affine too. The Euler contribution over $p\in R$ is therefore two. The other strata using at most two prescribed values retain the vanishing of the earlier calculation.

## Reproduction

The [finite tests](six_repair.py) enumerate the attainable pairs $(f,g)$ for each multiplicity one to three over the fields of orders two, three and five. They also enumerate the derivative strata over those fields and the fields of orders seven and eleven. The extra stratum at matching derivative has relative point count $q^3$ when the field size is $q$, consistent with the three affine coordinates.

```sh
python six_repair.py --dest rebuilt/X5
python dual_release.py --k 5 --dest rebuilt
```

The second command evaluates the changed curve factor in both orientations. [The propagation code](dual_compare.py) also telescopes the change in the two factors of the earlier incidence and checks the new orientations separately. The first three losses are unchanged. The older `six_` and `boundary_` series remain available to reproduce the original result. Use the `dual_` tables for the corrected values.
