# A finite wall calculation for the nine quintic sign tests

We compute the total large-volume index on a smooth quintic with ample generator $H$ and $H^3=5$. The charge and grade select the terms in the wall sum. We compare with the two columns of the [sign audit](../../../../data/X5/modular/support_sign_audit.csv) only after summation. The test concerns the total index. The local weights require the separate [geometric argument](quintic_weights.md).

## Inputs and scope

We recover the rank-one DT inputs by the [DT/PT identity](https://arxiv.org/pdf/1002.4374#page=3). The PT inputs come from [the quintic PT numerators](https://github.com/HaibaraOperator/MSW-worldsheet-for-higher-rank-invariants/blob/550b911008cb489397e8dc4a8929d980197ac4ec/data/GV%26PT/X5/PT_X5.json). The program includes the needed prefixes. It uses the primitive quintic vanishings at residues $\pm2$ and grades $0,1$ as recorded in [X5.csv](https://github.com/HaibaraOperator/MSW-worldsheet-for-higher-rank-invariants/blob/550b911008cb489397e8dc4a8929d980197ac4ec/data/X5/X5.csv). The high-genus numerical inputs are used as supplied. The two tests share the same numerical PT data. Agreement therefore tests consistency under these inputs.

We work with the generalized DT invariant at large volume. Its identification with the protected trace is assumed as in the large-volume interpretation of the MSW index. All nine charges have $\gcd(r,d)=1$, so there is no proper cover. We use the tilt-wall formalism of [Feyzbakhsh, Proposition 2.2, Lemma 2.4 and the proof of Theorem 1.1](https://arxiv.org/pdf/2203.10617#page=6) and the BMT-free construction of the wall-crossing invariants explained in [Rekuski, Section 5](https://arxiv.org/pdf/2610.31399#page=9). We adapt the two separate wall arguments in [Alexandrov et al., Appendix A, Lemma 1 and the proof of Theorem 4](https://arxiv.org/pdf/2301.08066#page=44). We check the relevant lines below. Simply applying the unmodified numerical cutoff of Theorem 4 to these charges would be insufficient.

In our notation $v=(p,c,a,e)$ records rank, the integer coefficient of $H$ in the first Chern class, $H\cdot\mathrm{ch}_2$ and $\mathrm{ch}_3$. Thus $e^{tH}$ acts by the usual twist with $H^3=5$. Write $w=(\beta^2+\sigma)/2$. [Li, Theorem 2.8](https://arxiv.org/pdf/1810.03434#page=7) supplies the undeformed tilt inequality whenever $\sigma>\{\beta\}(1-\{\beta\})$. In particular it holds at every point above the parabola on an integral vertical. A finite-slope semistable factor has strictly positive $c-\beta p$. By the classical tilt discriminant, at the centre of a wall of squared radius $s$ it satisfies $c-\beta p\ge |p|\sqrt s$. Wall radii here refer to the horizontal half-width in the $(\beta,w)$ plane.

## The primary walls

Use the conjugate lift $\mu=d$, so that $b=-r/2-d/(5r)$ and $E=j+\{d^2/(10r)-rd/2\}$. In the other lift the roles of the positive and negative ranks interchange. The comparisons use the conventional charge conjugation of the MSW index.

For $v=(0,r,5rb,e)$ the centred third character is $5r^3/24-E$. Li's inequality empties the chamber just below

$$
 \sigma_*=\frac{r^2}{4}-\frac{6E}{5r}.
$$

Indeed all nine $\sigma_*$ exceed $1/4$, so the strict domain condition holds both on that line at the centre and just below it. Along the vertical $\beta=b$ every wall crossed from large volume has $s\ge\sigma_*$. The program verifies

$$
 \sqrt{\sigma_*}>r/4,\qquad
 b+\sqrt{\sigma_*}>-2,\qquad
 -b+\sqrt{\sigma_*}>r-1,\qquad
 5b\notin\tfrac12+\mathbb Z.
$$

The discriminant and the sum of the positive denominators force one factor of rank $+1$ and one of rank $-1$ on a genuine wall. Their respective first Chern coefficients are at least $-1$ and $r$. A remaining positive surface degree could only be one. This is impossible because a degree-one surface factor of the same slope would require $H\cdot\mathrm{ch}_2=5b\in\tfrac12+\mathbb Z$. The two possibilities for $(c_+,c_-)$ are therefore $(0,r)$ and $(-1,r+1)$. The same argument excludes strict slope semistability at large volume. A proper equal-slope decomposition cannot contain a degree-one factor. All of its factors would have degree at most $r-2$ and could never meet a genuine wall on this path, since a pair of opposite ranks would require degree at least $r-1$. Their sum would then stay semistable down to the empty chamber. Finite slope also excludes zero-dimensional objects as independent equal-slope factors. A quotient of dimension zero alone has infinite tilt slope and produces no genuine wall here.

For either choice of determinants let the degrees on the two sides be $a=A+x$ and $x\ge0$. The side of degree $a$ has sign $\epsilon$ for the rank, with the following data.

| $(c_+,c_-)$ | $A$ | $u$ | $\epsilon$ | Large-volume interpretation at $a$ |
|---|---|---|---|---|
| $(0,r)$ | $d$ | $-b$ | $+1$ | DT |
| $(-1,r+1)$ | $5r-d$ | $r+1+b$ | $-1$ | PT |

A factor of sign $\epsilon$, degree $a$, Euler label $m$ and determinant coefficient $c$ is the twist by $\epsilon cH$ of

$$
 R_\epsilon(a,m)=(\epsilon,0,-\epsilon a,-m).
$$

For the positive rank this is the class of an ideal sheaf. For the negative rank it is the shifted derived dual of a stable pair of class $(1,0,-a,-m)$. Dualizing reverses the odd Chern characters and the shift negates the class. This explains why the last component is $-m$ on both sides. The descriptions by ideal sheaves and stable pairs apply in the large-volume chamber. They need not apply on a more distant wall. In particular, no identification of a positive-rank object with the dual of an arbitrary ideal sheaf in another chamber is used.

Adding the two twisted classes and taking the Euler pairing gives

$$
 N=E-\frac{rA}{2}-\frac{A^2}{10r},\qquad
 m+m_0=N-rx,\qquad
 \gamma=r(A+x)+N-\frac{5r^3+25r}{6}.
$$

Here $m_0$ is the label of the smaller degree $x$. In either orientation the numerical wall has

$$
 s=u^2-\frac{2a}{5}=(r-u)^2-\frac{2x}{5}\ge\sigma_* .
$$

This gives the finite list of $x$. The signed contribution is $(-1)^\gamma\gamma$ times the two constituent indices. For the second orientation one can check the pairing directly after the common twist by $H$. The relative twist stays $r$ and the degree on the negative-rank side is now $x+A$.

The line of either rank-one factor, after removing its twist, has endpoint distances $u\pm\sqrt s$ from zero on the side $\beta=-\epsilon|\beta|$ for the larger degree. For the smaller degree replace $u$ by $r-u$. The inequality $s>(r-u-1)^2$ holds throughout the list. Thus the smaller-degree factor can be transported to the integral vertical where its normalized twisted degree is one. Distinct numerical walls for a nonzero rank all pass through its projected Chern character outside the open half-plane, so none crosses the interior of this line. At the vertical the twisted degree is the smallest positive integer and excludes an equal finite-slope splitting. This identifies the invariant with its large-volume value. If $s>(u-1)^2$, the same applies to the other factor.

For a large-volume constituent of degree $z$, the Euler label is bounded below by $-C(z)$, with

$$
 T(z)=\left\lfloor\frac{z(z+5)}{10}\right\rfloor,\qquad
 C(z)=
 \begin{cases}
 \lfloor 2z^2/15+z/3\rfloor,&z<5,\\
 T(z),&z\ge5 .
 \end{cases}
$$

This is [Appendix A, Theorem 2](https://arxiv.org/pdf/2301.08066#page=42) for stable pairs. For ideals one can use the Cohen–Macaulay curve after removal of isolated and embedded points. The image of a stable pair section is the structure sheaf of such a curve. Extra points in either description increase the Euler label. Both rank-one indices vanish at $z=1,2$ and Euler label at most zero. The degree-zero PT series is one and the full zero-dimensional DT series is retained.

## The second descent

When $s\le(u-1)^2$ it would be unsafe to identify the larger factor immediately with a large-volume count. Work in the normalized coordinates $z=-\epsilon\beta>0$. The line carrying that factor has equation $w=uz-a/5$. Li's inequality on such a line is $5z(2au+3m)\ge0$, hence

$$
 \alpha=-\frac{3m}{2a}\le u.
$$

This gives the lower bound $m\ge-\lfloor2au/3\rfloor$ used to make the list finite. The initial line contains the vertical $z=2$ because $s>(u-2)^2$ for every such primary channel. Alternatively its horizontal width exceeds one, giving an integral vertical. For all remaining candidates the script checks $\alpha>1+a/10$, $a\ge15$, and, with $t=\alpha^2-2a/5$,

$$
 t>1/4,\qquad t>(\alpha-2)^2,\qquad 9t>\alpha^2.
$$

Consequently every line $w=v z-a/5$ with $\alpha\le v\le u$ has endpoints $z_1<2<z_2$, $z_2-z_1>1$ and $z_2>2z_1$. The interval widens with $v$. Li's domain therefore holds at $z=2$ along the entire descent and for a small step below $\alpha$, where the inequality gives the empty chamber. Semistability is transported along a fixed numerical line as above. The descent can equally be performed on the integral vertical at $z=2$.

On any intermediate wall, orient the ranks by taking a factor of rank $-\epsilon p$ with $p\ge0$ and first Chern coefficient $c$, and the complementary factor of rank $\epsilon(1+p)$ with first Chern coefficient $-c$. Positivity along the line gives $p z_2\le c\le (1+p)z_1$. Hence $p=0$ and $c=1$. The remaining rank-one factor has minimal twisted degree at $z=2$, so it gives a large-volume invariant. The primitive surface has no further wall on moving up, since the width exceeds one and any opposite-rank pair would exceed its available degree. A decomposition into two positive surface degrees is impossible. This is the argument of Appendix A, Lemma 1 applied to both signs of the rank.

Write that remaining rank-one factor as $e^{-\epsilon H}R_\epsilon(k,\ell)$. Subtraction in the charge lattice gives the primitive surface factor

$$
 \left(0,1,-\epsilon(5/2+a-k),5/6+\ell-m-k\right).
$$

This computation works for either sign without assuming that derived duality preserves a finite-chamber index or erases zero-dimensional cohomology. Its slope in the $z$ coordinate gives $v=1/2+(a-k)/5$. The primary value $u$ cannot coincide with such a wall, since $a+5/2-5u$ is nonintegral in every case. The primitive energy equals $m-\ell+k+(a-k)/2+(a-k)^2/10$. Nonnegative primitive energy follows by applying the primitive rank-zero bound in [Appendix A, Remark 3](https://arxiv.org/pdf/2301.08066#page=47), or by taking half-width just above $1/2$ at the centre. At that width a primitive sheaf has no wall above it by the discriminant, and Li's domain holds. This proves the finite filter

$$
 \begin{aligned}
 a+5/2-5u &< k \le a+5/2-5\alpha,\\
 -C(k)&\le\ell\le m+k+T(a-k),\\
 j'&=m-\ell+k+T(a-k).
 \end{aligned}
$$

Every surviving pair has a vanishing rank-one index at $k=1,2$ with $\ell\le0$, or a vanishing primitive index at $a-k\equiv\pm2\bmod 5$ and $j'=0,1$. Consequently every possible wall jump between the empty chamber and this factor is zero. This is vanishing of the index. The argument does not infer emptiness of any moduli space from a vanishing index.

## Reproduction and results

Run `python code/python/msw_modular/quintic_sign/quintic_walls.py` from the repository root. The first optional argument is the path to `data/X5/modular/support_sign_audit.csv`. The script also checks the numerator prefixes and primitive vanishing inputs directly against the source files. The second optional argument writes a detailed CSV. All bounds use exact fractions.

| Step | Count |
|---|---:|
| Primary degree choices, both determinants included | 94 |
| Both factors reach a minimal vertical | 47 |
| Additional descent required for one factor | 47 |
| Euler assignments before the first vanishing filter | 197 |
| Vanishing smaller factor at degree one or two | 21 |
| Evaluated from large volume | 58 |
| Passed to the second descent | 118 |
| Of these, positive and negative ranks respectively | 30, 88 |
| No possible secondary Euler assignment | 113 |
| Remaining secondary Euler assignments across five cases | 10 |
| Low-degree rank-one vanishing | 7 |
| Primitive surface vanishing | 3 |

For the numerical check multiply the stored PT numerator of degree $a$ by $\prod_{h=1}^{a}(1-t^h)^{-2}$. Its coefficient of $t^{m+T(a)}$ equals $(-1)^m\mathrm{PT}(a,m)$. Multiplication by $\prod_{h\ge1}(1-t^h)^{200h}$ incorporates the zero-dimensional DT gas on the quintic. In the surviving terms

$$
 \mathrm{DT}(13,-18)=-200477903788750,\quad
 \mathrm{DT}(17,-32)=-570021224412500.
$$

There is one $x=0$ contribution for every target and a single additional contribution at $(r,d,j)=(6,13,23)$. Its factors are $\mathrm{PT}(1,1)=2875$ and $\mathrm{DT}(14,-25)=-138000$, with $(-1)^\gamma\gamma=139$. It contributes $-55148250000$. The nine totals agree with the fibre column of the [sign audit](https://github.com/HaibaraOperator/MSW-worldsheet-for-higher-rank-invariants/blob/550b911008cb489397e8dc4a8929d980197ac4ec/data/X5/modular/support_sign_audit.csv). Each differs from the stored column by the tabulated amount. No input data is replaced.
