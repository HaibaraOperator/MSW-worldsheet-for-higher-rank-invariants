# One and two marks on the net of quadrics at degree $3k$

[Combined data](COMBINED.md) · [Unmarked calculation](SCROLL.md) · [Rank-two square](../fixed_msw/CALCULATION.md#marked-square-flag-s2) · [Calculator](marked_nets.py) · [Verifier](marked_net_check.py)

| Variety | Degree | First extra loss and $B$ | Second extra loss and $B$ | New numerical entries | Series comparison |
|---|---:|---|---|---|---|
| X5 | 15 | 6, −52,591,546,132,036,700 | 7, −3,608,833,767,198,547,750 | [9 at ranks 6–10](../../../data/X5/modular/marked_nets_changes.csv) | [Both](../../../data/X5/modular/marked_nets_checks.csv) |
| X6 | 9 | 4, 601,784,353,308 | 5, 64,840,424,131,236 | [6 at 5–10](../../../data/X6/modular/marked_nets_changes.csv) and [5 at 6–10](../../../data/X6/modular/vertical_nets_changes.csv) | [Both](../../../data/X6/modular/marked_nets_checks.csv) |
| X8 | 6 | 3, −930,598,416 | 4, −521,093,544,056 | [6 at 5–10](../../../data/X8/modular/marked_nets_changes.csv) and [5 at 6–10](../../../data/X8/modular/vertical_nets_changes.csv) | [Both](../../../data/X8/modular/marked_nets_checks.csv) |

These predictions are conditional. They add 31 numbers under the hypotheses below. Omitting the two-mark calculations on the covers gives 21. The optional GV series was used to locate the discrepancy in the first two-mark count and motivated the extra vertical calculation. It does not enter the geometric formula. The six agreements therefore test consistency. They do not independently validate the geometry.

## Reduction and assumptions

Write $k=H^3$, $X$ for the threefold, $s=h^0(X,H)$ and $e=e(X)$. The net consists of the three minors of a two-by-three matrix of linear forms. Its curve has degree $3k$ and genus minus one $2m_3-3m_2=P_{3k}-k$ with $m_a=h^0(X,aH)$. For loss $i$ calculate the [ordinary hyperplane sum](BOUNDARY.md#hyperplane-flags-at-fixed-curve-polynomial) through residual degree $k-1$ and add the incidence below when $i=k+j$, $0\le j\le2$.

The [X5](../../../data/X5/modular/marked_nets_support.csv), [X6](../../../data/X6/modular/marked_nets_support.csv) and [X8](../../../data/X8/modular/marked_nets_support.csv) tests exclude first equations above degree two off those flags. At the last loss the only sectionless plane list remaining is the one excluded by the [square argument](../fixed_msw/CALCULATION.md#why-the-hull-is-a-square). This motivates using the unmarked matrix with finite quotients. On a proper net the dualizing module up to twist is the cokernel of its columns. Hence a length-$j$ mark is a length-$j$ quotient of two units killing all three columns.

We assume the signed fixed-polynomial calculation outside the ordinary flags is exhausted by this net and its compact presentations. This includes restoration of common factors and equal-slope cases, cancellation of free point terms and preservation of the dimension sign at collisions and singularities. The three-column dimension is $6s-12$. A cyclic mark adds four parameters and three relations, so including loss normalization the common sign is $(-1)^k$. The punctual split uses the even trace-chart sign as for the marked square. The vertical case below needs an additional assumption about the critical chart and which presentations it contributes. The tests on support and cell sums do not prove the signed identities.

## Counting the row conditions

Let $V$ be the three-space of columns in the kernel $W$ of evaluation on the mark, with $n=\dim W$. For each line $L$ of the two-dimensional target put $z_L=\dim(W\cap(L\otimes H^0(X,H)))$. Exclude intersections of $V$ with this space in dimension two or three. At most one line can fail the test, since two two-spaces in $V$ meet.

Use the cell polynomial $G(n,a)$ of the Grassmannian, with $t$ the affine-line class. The excluded polynomial for one line is
$$
 D(n,z)=G(z,3)+t^{z-2}G(z,2)G(n-z,1).
$$
The second term chooses the two-space in the special summand, one line in the quotient and its lift. Subtract these terms from $G(n,3)$ and divide by the group fixing the quotient data. In the table each expression such as $1[s]+t[s-1]$ stands for $D(n,s)+t D(n,s-1)$. The last two columns give the quotient at $t=1$.

| Marks with independent point evaluations | $n$ | Exclusions | Divisor | $s=4$ | $s=5$ |
|---|---:|---|---|---:|---:|
| None | $2s$ | $(1+t)[s]$ | $t^3-t$ | 58 | 170 |
| One | $2s-1$ | $[s]+t[s-1]$ | $t(t-1)$ | 59 | 206 |
| Two with one quotient row | $2s-2$ | $[s]+t[s-2]$ | $t(t-1)$ | 20 | 104 |
| Two separate points with distinct rows | $2s-2$ | $2[s-1]+(t-1)[s-2]$ | $t-1$ | 32 | 128 |
| Tangent with varying row | $2s-2$ | $[s-1]+t[s-2]$ | $t$ | 6 | 12 |
| Punctual split | $2s-2$ | $(1+t)[s-1]$ | $t^3-t$ | 13 | 58 |

Call the six results $a,b,c,f,g,h$ in order. For two distinct points the two quotient rows coincide or differ. On a tangent double point they give a constant row or one with a nonzero derivative. The last case is the quotient by the two full generator fibres at one point. Away from vertical defects the terms before the common sign are
$$
 a,\qquad be,\qquad
 (c+f)\binom e2+\big(3(c+g)+h\big)e .
$$
The program uses first derivatives at one. The verifier reconstructs the polynomial values from cell dimensions at positive integer arguments and extrapolates by finite differences.

## Vertical double points

Linear forms fail to separate a length-two scheme precisely on a vertical pair, including a vertical tangent. Its Euler number $v$ is zero on X5, $e$ on X6 by taking the residual point in a triple fibre, and four on X8. In the equal-row case the count becomes $b$. With different rows both systems vanish at one projected point, leaving $2h$ for two distinct marks and zero for a nonzero tangent derivative. This gives the same change $b+2h-c-f=b-c-g=33$ on the two covers.

The resulting ordinary count alone misses the series by $36$ on X8 and $-1\,836$ on X6 before the common sign. We test the following additional hypothesis. On a vertical pair with a common quotient row, retain the nonzero multiplier of the lost three column equations as a reverse map in the local critical presentation. Impose the subspace test on the arrows of this presentation and integrate its full affine fibre, with the same sign. Without this identification the second coefficients on the covers are left open. Use `--without-vertical-nets` to omit them.

More explicitly let $p$ be the projected point, $H_p$ the three-space of linear forms through it and $q$ the common quotient row. Write $M$ for the column map and $q'$ for a second row. Locally the normal variables are three differences of projected coordinates and one difference of quotient rows. On a tangent scheme these are the corresponding derivatives. A nonzero multiplier $u$ in the column space has first-order critical equations
$$
 qM(u)=0,\qquad q'M(u)(p)=0.
$$
Indeed $qM(u)$ already vanishes at $p$ and its three linear coefficients pair with the three coordinate differences. The reverse map is $u q$. A two-space mapping into $\ker q$ would still be forbidden. Any other target line must send its column subspace back to a space containing $u$, whose image is nonzero in $\ker q$. This is impossible for that line. Thus $qM$ has rank two, its image $B$ lies in $H_p$ and its kernel maps to a line $\ell\subset H_p$ by $q'M$.

Choose $B$ and $\ell$ independently. The nonzero multiplier fixes the relative scale. The remaining lift of $B$ to the other row modulo $\ell$ is affine after removing the shear by the first row. Its dimension is $2(4-1)-1=5$. The two base choices therefore give
$$
 e(\operatorname{Gr}(2,H_p))e(\mathbb P H_p)=3\cdot3=9 .
$$
The dimension of this family over the vertical base is $3+2+2+5=12$, consistent with the proposed sign. Including both vertical terms gives $(33+9)v$ before the common sign. As a check, enumerating the 11,811 three-spaces in a seven-space over the field of two elements gives 10,394 ordinary stable spaces and 3,136 spaces with a specified nonzero dual direction before the shear. The latter count equals $7\cdot7\cdot2^6$. These strata can overlap after forgetting the multiplier.

## Verification

| Threefold | Ordinary flags | Signed pieces | Curve coefficients |
|---|---|---|---|
| X5 | [Plane](../../../data/X5/modular/marked_nets_plane.csv) | [Incidence](../../../data/X5/modular/marked_nets_pieces.csv) | [Counts](../../../data/X5/modular/marked_nets.csv) |
| X6 | [Plane](../../../data/X6/modular/marked_nets_plane.csv) | [Incidence](../../../data/X6/modular/marked_nets_pieces.csv) | [Counts](../../../data/X6/modular/marked_nets.csv) |
| X8 | [Plane](../../../data/X8/modular/marked_nets_plane.csv) | [Incidence](../../../data/X8/modular/marked_nets_pieces.csv) | [Counts](../../../data/X8/modular/marked_nets.csv) |

```sh
python -B marked_nets.py
python -B marked_nets.py --gv
python -B combined.py --gv --verify --without-marked-nets --dest before
python -B combined.py --gv --verify --without-vertical-nets --dest middle
python -B combined.py --gv --verify --dest after
python -B marked_net_check.py --before before --middle middle --after after
```

The comparison uses successive stages. Disable later steps when reconstructing `after`. It checks every polar polynomial, including mixed products with other unknowns. The optional series branch is unchanged.
