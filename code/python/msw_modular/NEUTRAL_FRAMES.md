# Neutral coefficients at the first quadric and beyond

[Program](neutral_frames.py) · [Base tables](DUAL.md) · [Finite tests](dual_tests.py) · [Quadric sections](QUADRIC_FRAMES.md) · [Rank-four geometry](../fixed_msw/QUARTIC.md) · [Main guide](README.md)

This optional extension supplies 65 more equations for $d=0$. The geometric calculation gives 13 numerical predictions and 52 polynomials in shared curve factors. The separate GV calculation specializes all 52. The formulas also recover three previously stored numbers. No wall-crossing formula is used.

The geometric conclusions are **conditional**. The code verifies map bounds, finite sums and exact identities. It does not identify the local critical structure of every singular presentation. In particular, using the restored counts below across the degenerate loci requires an additional hypothesis.

| Model | Geometry only | With GV | First failed test | Incidences | Second presentation |
|---|---|---|---|---|---|
| X5 | [3 numbers and 19 polynomials](../../../data/X5/modular/neutral_polar.csv) | [22 numbers](../../../data/X5/modular/neutral_gv_polar.csv) | [Limits](../../../data/X5/modular/neutral_limits.csv) | [Pairs](../../../data/X5/modular/neutral_pairs.csv) | [Sections](../../../data/X5/modular/neutral_sections.csv) |
| X6 | [5 numbers and 19 polynomials](../../../data/X6/modular/neutral_polar.csv) | [24 numbers](../../../data/X6/modular/neutral_gv_polar.csv) | [Limits](../../../data/X6/modular/neutral_limits.csv) | [Pairs](../../../data/X6/modular/neutral_pairs.csv) | [Sections](../../../data/X6/modular/neutral_sections.csv) |
| X8 | [5 numbers and 14 polynomials](../../../data/X8/modular/neutral_polar.csv) | [19 numbers](../../../data/X8/modular/neutral_gv_polar.csv) | [Limits](../../../data/X8/modular/neutral_limits.csv) | [Pairs](../../../data/X8/modular/neutral_pairs.csv) | [Sections](../../../data/X8/modular/neutral_sections.csv) |

The ranges are inclusive grades $j$ for the added equations. Bold grades are numerical before GV. The check rows at X6 grade 6 and X8 grades 4 and 5 in rank four are excluded from all addition counts.

| Rank | X5 | X6 | X8 |
|---:|---:|---:|---:|
| 4 | **10–11** | **7** | — |
| 5 | **20** | **12** | **8** |
| 6 | 30–31 | **18–20** | **12–13** |
| 7 | 45–48 | 27–29 | **18–19** |
| 8 | 60–64 | 36–41 | 24–27 |
| 9 | 80–83 | 48–53 | 32–35 |
| 10 | 100–103 | 60–63 | 40–45 |

## Ordinary part and map test

Use $k=H^3$, $n=kr$, $h=\lceil (n-k)/2\rceil-1$, $U=m_r-kr(r-1)/2$ and the [two-orientation conventions](DUAL.md). Let $T=n+\operatorname{cap}_2(k,n)$ be the genus-minus-one ceiling for the quadric and put $f=P_n-T$. At grade $i=f+j$ the ordinary signed part is
$$
 R_i=\sum_{0\le x\le h,\ c_x\le i}
 (-1)^{m_r-rx-c_x-1}(m_r-i-rx)
 [t^{i-c_x}]\,p(t) B_x(t)^2,\qquad c_x=rx-2P_x .
$$
Here $p$ is the free point series. We use the corrected X5 inputs and extend the line factor by $B_1(j)=(j+1)N$ from the [isolated support calculation](FACTORS.md).

We keep the support and pole tests at the ordinary widths. There are two useful additional checks in neutral degree.

* In a full pair with $x>h$, the two curve degrees coincide. At least one curve has loss at most $\lfloor(i-c_x)/2\rfloor$. Require the hyperplane test to pass there. Interchanging the two ideals preserves the neutral charge. We assume the dual identification and the signed incidence rule continue to hold across the finite defects in this interchange.
* For a primitive torsion subsheaf of the positive source, the ordinary kernel of the map is torsion free, so this subsheaf injects into the surface sheaf. Its normalized degree is $\delta=-k(r-1)+x-y$. Slope semistability gives $\delta/k-1/2\le-r/2$, or $x-y\le k(r-1)/2$. The files label discarded cases `torsion_slope`. This is the reverse inequality to the one for the proper image.

The extra negative-twist types have $x=0$. We retain the full reverse unit, the degree-one proper reverse image and a degree-two missing support on either side with both ideal degrees zero. See `neutral_signatures.csv`. For a proper unit image of degree $r-1$, dualizing $\mathcal O_{r-1}(-1)$ against $\mathcal O_X(-r)$ gives $\mathcal O_{r-1}$, up to support notation. We assume the primitive lift and the restored projective contributions in both orientations, also for repeated components. The two missing units give the quadric charts. In rank four a second section is allowed and the equal matrix case must be treated separately. We use the direct octic classification for the extra signature in its known one-point check.
## Rank four

Write $s=m_2$ and $e=e(X)$. At the grade of the two-by-two quadratic matrix, and with one mark, the additions to $R_i$ are
$$
 \overline\Omega_{4,0}[2k]-R_{2k}
   =\frac{s}{4}-\frac{s(s-1)^2}{2},\qquad
 \overline\Omega_{4,0}[2k+1]-R_{2k+1}
   =-e\binom{s-1}{2}(2s-1).
$$
The first addition is the connected rational matrix count at one slope. The marked row chooses a plane of quadrics vanishing at the point, then a second row modulo the first. The [flag enumeration](../fixed_msw/fixed_quiver.py) checks both expressions, including 11 and 15 arrows for the one-point term. The multicover subtraction in the first row is $(-1)^{s-1}s/4$. The next row has no cover.

| Model | Grade | Ordinary part | Extra rational part | Integer index |
|---|---:|---:|---:|---:|
| X5 | 10 | −450900141598271000 | −5865/4 | −450900141598272470 |
| X5 | 11 | 6138457557515117100 | 527800 | 6138457557515644900 |
| X6 | 7 | 64233505979064 | 192780 | 64233506171844 |

We require the [matrix and pencil restoration](../fixed_msw/QUARTIC.md) to extend to these cases, including the second line or conic configurations in the quintic ordinary term. In particular we assume that the residual contribution after all ordinary incidences is exactly the uncut matrix integral, with zero determinants restored. The three agreement checks on the covers do not establish this for the new entries.

## Ranks five through ten

Let $C_j$ be the signed quadric section weight at excess $j$ given in [the fixed-section calculation](QUADRIC_FRAMES.md). Use
$$
 \overline\Omega_{r,0}[f+j]=R_{f+j}
       +(-1)^{U-1}(U-f-j)\sum_{a=0}^j p_{j-a} C_a .
$$
The coefficient on the right counts the second presentation once. We assume that these signed projective widths restore the deleted common flags on singular supports and the proper images exactly, and that no other contributions survive. At every available degree the independent check subtracts the hyperplane flags from the curve series through the requested grade. For the GV option this tests 29 second presentations, some of which use geometric inputs to the GV recursion. All 29 agree. Degrees absent from the curve series are left blank in `curve_series`. In particular the rank-ten predictions at $d=0$ do not require GV data in degree $10k$.

Here is the motivation at the first grade. Set $M=m_{r-2}$, $L=m_2+T-2n$, $W=U-f=L+M$. For $r=2a\ge6$ the ordinary open quadric presentation has the matrix
$$
 \mathcal O(1-r)\oplus \mathcal O(-a-1)
 \xrightarrow{\left(\begin{smallmatrix}Z&A\\B&Q\end{smallmatrix}\right)}
 \mathcal O(-1)\oplus \mathcal O(1-a).
$$
The quadric $Q$ has $s=m_2$ choices in Euler number. After removing multiples of $Q$, each degree-$a$ entry has dimension $L=m_a-m_{a-2}$. For $B=0$ the subsheaf $\mathcal O_Z(-1)$ has the same slope as the other piece $\mathcal O_Q(1-a)$, with reduced constant larger by $ka(a-2)/6$. Hence $B$ must be nonzero. The axis $A=0$ is still allowed for $Z\ne0$. In the restored count the choices of $B$ and $(A,Z)$ have weights $L,W$. The signed total is $(-1)^{s+L+W-3}sLW$, which also follows from the rank-two ground coefficient. Omitting the axis would lose the term of magnitude $sLM$.

When $r=2a+1$, the lower block is a linear two-by-two presentation, with each row and column of the bordering entries of degree $a$. Here $L=2(m_a-m_{a-1})$. Use the [split ground count](DUAL.md#first-quadric-contribution) for the distinguished frame and projectivize the opposite frame together with $Z$. At $r=5$ we stop after this ground calculation. At $r\ge6$ we stop before the first allowed positive residual, or earlier if a map or height exclusion fails. We assume the same signed incidence for each of the retained marked widths.

### A sharper genus bound on the quintic

At $n=45,50$ the [plane test](projection_height.py) can leave minimal equation degree six. Write $D$ for the dual surface ideal. At the relevant thresholds `no_section` excludes $H^0(D(-1))$. The estimate for $h^0(D(1))$ by [successive line restrictions](BOUNDARY.md#curves-meeting-a-hyperplane-in-large-degree) therefore stops after two terms. At each twist the globally generated image has degree bounded by the corresponding prefix of the slope polygon. Restrict the image to a general line and use the vanishing of its first cohomology there. The remaining kernel consists of sections one twist lower. After the second step it vanishes. The two bounds are $30+15=45$ and $33+18=51$, so $g-1\le 5n-m_5-m_1+h^0(D(1))$ gives 140 and 171. The unstable maxima are 119 and 154. The other minimal degrees must still pass all the earlier tests.

## Reproduction

Run from `code/python/msw_modular` with the earlier tables installed. Only the second command reads the optional curve expansion.

```sh
python -B neutral_frames.py --dest geometry
python -B neutral_frames.py --gv --dest with_gv
```

`neutral_terms.csv` is the polynomial for the **integer** index. A blank factor contributes one. `ordinary_constant` excludes the extra rational part, and `extra_bar_Omega` precedes multicover subtraction. The parameter in each row is the one to replace in the corresponding two-orientation table. Rows with status `check` are already numerical there. The files `neutral_limits.csv` report the first grade outside each tested interval. No coefficient at a failed test is inferred to vanish.
