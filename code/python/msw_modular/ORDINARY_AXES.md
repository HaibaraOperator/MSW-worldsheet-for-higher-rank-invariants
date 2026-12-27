# Ordinary rank-two bounds for full-image maps

[Combined tables](COMBINED.md) · [Previous filter](FILTERED_AXES.md) · [Generator](ordinary_axes.py) · [Second calculation of the inequalities](verify_ordinary.py)

The fixed-charge test gains **six numerical indices from geometry** and **ten further numbers with optional GV data**. In each case there is a single test polynomial, with the same slope, section, sign and [restriction hypotheses](RESTRICTION_AXES.md) as before. The zero-correction tilt inequality is an [extra assumption](LIFT.md) on X6 and X8. The ordinary-sheaf argument below is separate from that assumption. Neither branch uses a wall-crossing formula.

| Model | Rank | Added $(d,j)$ | Geometry | With GV |
|---|---:|---|---:|---:|
| [X5](../../../data/X5/modular/ordinary_axes_polar.csv) | 4 | $(2,11\text{–}12),(3,11\text{–}12),(4,11)$ | 4 | [5](../../../data/X5/modular/ordinary_axes_gv_polar.csv) |
| X5 | 5 | $(3,23),(4,23),(8,20\text{–}22),(9,21\text{–}22)$ | 0 | 7 |
| [X6](../../../data/X6/modular/ordinary_axes_polar.csv) | 4 | $(2,7)$ | 1 | [1](../../../data/X6/modular/ordinary_axes_gv_polar.csv) |
| X6 | 5 | $(5,12\text{–}13)$ | 0 | 2 |
| [X8](../../../data/X8/modular/ordinary_axes_polar.csv) | 5 | $(3,8)$ | 1 | [1](../../../data/X8/modular/ordinary_axes_gv_polar.csv) |

For example, on X8 at $q^{-319/30}$ the two contributions are $-277785992883200$ and $-73287936$. Thus $\Omega_{5,3}[8]=-277786066171136$. The same integer enters the double cover at rank ten with factor $1/4$. This fixes a cover contribution while the corresponding rank-ten primitive index remains free.

## Reducing the problem to ordinary sheaves

Use $k=H^3$, $m_i=\chi(\mathcal O_X(i))$, and the existing upper bound $P(t)$ on $p_a-1$ for a curve of degree $t$, with $P(0)=0$. All twists are by $H$. In the [auxiliary test](../fixed_msw/CALCULATION.md#fixed-charge-map-test), the additional exclusions concern $(N,a,t,s)=(2,-2,0,r)$ for $r=4,5$. The positive side is torsion-free of rank two and determinant $-2H$. The negative side $T$ has $H^{-1}(T)=B$ of rank two and determinant $-(r+2)H$ and $H^0(T)$ supported in dimension at most one. The ordinary extreme-slope bounds give
$$
\mu_{\min}(A)\ge b+\sqrt{q_*}>-2,\qquad
\mu_{\max}(B)\le b-\sqrt{q_*}<2-r.
$$
The code checks the two strict inequalities at the test limit. A nontrivial ordinary slope filtration would have a rank-one extreme with integral slope violating them. Thus both sides have ordinary semistable sheaves.

We explain the negative-side bound because simply ignoring a finite or curve cokernel can change it. The nonpositive part has $\operatorname{Hom}(D,T)=0$ for every sheaf $D$ of dimension at most one, since these sheaves have infinite tilt slope. For $T^\vee=R\mathcal Hom(T,\mathcal O_X)$ the only possible cohomology before imposing this condition is in degrees one through three. This follows from the two sheaves of $T$, the depth of a torsion-free sheaf and the codimension of $H^0(T)$. Serre duality gives $\operatorname{Ext}^3(T,D)=0$. Testing at a point shows $\mathcal H^3(T^\vee)=0$ by derived tensor product and Nakayama. Then $\mathcal H^2(T^\vee)$ is supported at finitely many points. Indeed it has dimension at most one, and on any curve in its support the first cohomology after tensoring by a sufficiently negative twist of the structure sheaf of the curve would contribute to $\operatorname{Ext}^3(T,D)$. The degree-two cohomology after tensoring is the ordinary tensor product in that top degree. Lower degrees cannot cancel this contribution on a curve.

Consequently $E=\mathcal H^1(T^\vee)$ is a subsheaf of $B^*$ of the same rank and determinant, with quotient of dimension at most one. It is semistable and
$$
\chi(T)=\chi(E)-\operatorname{length}\mathcal H^2(T^\vee)\le\chi(E).
$$
Its second Chern character is fixed by $T$. The two deficits $x,y$ in the [filtered calculation](FILTERED_AXES.md) satisfy $L-x=R-y$. They give $Hc_2(A(1))=x$ and $Hc_2(E(-3))=y$ at rank four, or $Hc_2(E(-3))=\lceil k/2\rceil+y$ at rank five.

## A section test

Write $U(j,u)$ for the [rounded upper bound](../fixed_msw/bounds.py) on $H\mathrm{ch}_2$ of an ordinary semistable sheaf of rank $j$ and first Chern class $uH$. We use the previous strengthened quintic bound and [Koseki, Theorem 1.1](https://arxiv.org/pdf/2007.00044#page=2) on the weighted models.

For a positive-slope stable sheaf $V$ with $h^2(V)\ge p$, take $p$ independent classes in $\operatorname{Ext}^1(V,\mathcal O_X)$ and the corresponding extension by $\mathcal O_X^p$. Its middle term $W$ is torsion-free with $\operatorname{Hom}(W,\mathcal O_X)=0$. Every ordinary slope factor of $W$ has strictly positive degree. Otherwise its last semistable quotient would have nonpositive slope and the map from $V$ to the quotient would vanish if the trivial part mapped to zero. A nonzero image of the trivial part forces slope zero. It generates generically, because saturating this image leaves a quotient of nonpositive degree generated by $V$, which is impossible in positive rank. A generically generated torsion-free quotient with determinant zero has trivial double dual, contradicting $\operatorname{Hom}(W,\mathcal O_X)=0$.

**Even determinant.** For a rank-two semistable $F$ of determinant zero put $z=Hc_2(F)$. We test $\chi(F)\le P(z)$. In the strictly semistable case this follows from the two rank-one factors, since $P(a)+P(z-a)\le P(z)$ in the range used. For stable $F$, a section of $F(1)$ is saturated by stability and gives a rank-one quotient $I_C(2)$ with degree $k+z$. Twisting back gives $\chi(F)\le P(k+z)-k-z=P(z)$. Finite defects only decrease this upper bound.

Without a section, failure of the desired bound gives
$$
h^2(F(1))\ge p=1+P(z)+2m_1-z.
$$
Use the extension with $V=F(1)$, $N=p+2$. Its positive-degree factors have either degree two or degrees one and one. The first factor of a split cannot have rank one, since it would map into $V$ with slope at least one. The code uses the conclusion only if $p>0$ and
$$
\max\left(\{U(N,2)\}\cup\{U(a,1)+U(N-a,1):2\le a\le N/2\}\right)<k-z.
$$
This contradicts $H\mathrm{ch}_2(W)=k-z$. Undoing the twists gives the two bounds $P(x)+x-2m_1$ and $P(y)+2m_3-3y$.

**Odd determinant.** Write $V=E(-3)$ at rank five, with determinant $H$ and $z=Hc_2(V)$. It is stable. The first lattice possibility is $c=\lceil k/2\rceil$. The double dual has degree $z'\le z$ with $z'\ge c$. For $z'=c$, the rank-three extension bound $U(3,1)<k/2-c$ implies $h^2(V^{**})=0$. For $z'=c+1$, the rank-four bound $U(4,1)<k/2-c-1$ gives $h^2(V^{**})\le1$. In each extension $W$ is semistable because its positive factor degrees sum to one.

For the reflexive hull the third Chern number equals the nonnegative length of its first sheaf Ext into $\mathcal O_X$ by rank-two duality. Riemann–Roch gives $\chi(V^{**})=m_1+(c_3-z')/2$, large enough to force a section in both cases. Its zero scheme is pure of codimension two by reflexivity and stability, so $2P(z')\ge z'+c_3$. This is impossible at $c$. At $z=c+1$, the discrepancy from the hull is therefore finite and the section gives $\chi(V)\le m_1+P(z)-z$. Thus $\chi(T)\le m_3+m_4+P(z)-4z$.

## Verification

The [X5](../../../data/X5/modular/ordinary_axes_chern.csv), [X6](../../../data/X6/modular/ordinary_axes_chern.csv) and [X8](../../../data/X8/modular/ordinary_axes_chern.csv) trials include the preceding endpoints when applicable. Each row either rules out a side, or bounds the sum strictly below the target. The verifier uses the unexpanded tilt inequality with a second enumeration and checks the ordinary inequalities, deficits and completeness of the tested pairs. The accepted section contributions still require the preceding geometric and signed-locus assumptions.

Run in `code/python/msw_modular` with previous data installed. Omit `--gv` to use only geometric inputs. The last command recovers the previous coverage.

```sh
python -B ordinary_axes.py --gv
python -B verify_ordinary.py
python -B combined.py --gv --verify
python -B combined.py --gv --verify --without-ordinary-axes --dest earlier
```
