# Two normalized sources at one Hilbert polynomial

[Combined results](COMBINED.md) · [Previous tests](OUTER_AXES.md) · [Tilt argument](TWIST.md) · [Generator](paired_axes.py) · [Checks](verify_paired.py)

This step adds **179 equations**. Each depends on at least one curve coefficient with geometry alone. The optional [GV substitution](GV_RECURSION.md) makes 150 numerical. No stability jump or wall-crossing formula is evaluated. The bounds on auxiliary maps and the signed count are separate. We use the hypotheses on [surface quotients](TWIST.md#the-two-rank-one-sides), [restriction and gluing](RESTRICTION_AXES.md#range-ties-and-the-signed-count), and the [two orientations](LINE_AXES.md#assigning-the-two-additional-pairs). The zero correction in the tilt inequality remains an extra assumption on X6 and X8.

| Model | Rank 7 | Rank 8 | Rank 9 | Rank 10 | Geometry / with GV |
|---|---:|---:|---:|---:|---|
| X5 | 14 | 13 | 19 | 20 | [66 equations](../../../data/X5/modular/paired_axes_polar.csv) / [37 numbers](../../../data/X5/modular/paired_axes_gv_polar.csv) |
| X6 | 13 | 14 | 23 | 19 | [69 equations](../../../data/X6/modular/paired_axes_polar.csv) / [69 numbers](../../../data/X6/modular/paired_axes_gv_polar.csv) |
| X8 | 4 | 10 | 13 | 17 | [44 equations](../../../data/X8/modular/paired_axes_polar.csv) / [44 numbers](../../../data/X8/modular/paired_axes_gv_polar.csv) |

The [quintic terms](../../../data/X5/modular/paired_axes_gv_terms.csv) left after GV occur at rank nine (9 positions) and ten (20). All new positions have zero divisor term. Replaying the final depth at each of 61 previous endpoints gives the same polynomial. We also test that the additional levels vanish at every earlier grade. The previous combined systems are recovered by omitting this step, including its changes to the bases for shared curve inputs.

## Normalization

Keep $H^3=k$, $m_s=\chi(\mathcal O_X(s))$ and $m_0=0$. For an auxiliary map of rank one and twist $a$ write $t$ for the torsion degree and $v$ for the missing degree. Put
$$
 c=r-t-v,\qquad \beta=d/(kr)-r/2-a,\qquad \beta'=-c-\beta.
$$
Remove the determinant from **each** rank-one source, $W_+=V_+(-t)$ and $W_-=V_-(-v)$. Their torsion slopes are at most $-h_+$ and $-h_-$ with
$$
 h_+=t-\beta,\qquad h_-=v-\beta',\qquad h_++h_-=r .
$$
Write $x,y$ for minus their second Chern characters paired with $H$. In the [two-sided calculation](TWIST.md#the-two-rank-one-sides) the deficits $p,q$ satisfy
$$
 x=p+kt(h_+-t/2), \qquad y=q+kv(h_--v/2), \qquad q-p=kc(\beta+c/2).
$$
Thus $y-x=d-kr\ell$ for $\ell=a+t$. Enumerate all integral $x$ with $0\le p\le L$ and $0\le q\le R$. In particular the search includes $t+v=3$ and the normalized twist $\ell=2$.

Use $C(a)=\chi(F(-a))=m_r-rd+P_d-i-ad+kra(r+a)/2$. Substitution of $\chi(V_+)=\chi(W_+)+m_t-tx$ and the reflected identity into the unshifted Euler bound gives
$$
 \chi(W_+)+\chi(W_-)\ \ge\ C(\ell)-m_r+ry .
$$
Both forms of this inequality are tested at every split. In particular, no genus bound for the shifted polynomial is used to change the loss.

First bound each characteristic by the sum of the ordinary torsion and ideal bounds, with the primitive restriction for a degree-one torsion sheaf when applicable. When those bounds $A,B$ fail to give a strict exclusion, apply the [fixed tilt inequality](TWIST.md#a-fixed-tilt-inequality) to one of the normalized sources. The required lower characteristic is $C(\ell)-m_r+ry$ minus the upper bound for the *other* source. Use the weak slope inequality for the quotient on the reflected side. At the recorded tilt every semistable bound and every remaining positive filtration is strictly below the requirement. The search stops at any unresolved auxiliary map. It never falls back on the historical loss for twist $-1$.

| Model | Maps including endpoint tests | Ordinary exclusions | Positive tilt | Reflected tilt | Section trials |
|---|---:|---:|---:|---:|---:|
| X5 | [1,014](../../../data/X5/modular/paired_axes_maps.csv) | 1,073 | [265](../../../data/X5/modular/paired_axes_tilt.csv) | 1,737 | [14,366](../../../data/X5/modular/paired_axes_sections.csv) |
| X6 | [1,062](../../../data/X6/modular/paired_axes_maps.csv) | 828 | [297](../../../data/X6/modular/paired_axes_tilt.csv) | 1,095 | [3,792](../../../data/X6/modular/paired_axes_sections.csv) |
| X8 | [685](../../../data/X8/modular/paired_axes_maps.csv) | 420 | [186](../../../data/X8/modular/paired_axes_tilt.csv) | 537 | [923](../../../data/X8/modular/paired_axes_sections.csv) |

Counts of exclusions refer to integral splits. Multiple splits may occur in one map. Auxiliary degrees are at most 87, 52 and 35 respectively, within the [previous genus checks](OUTER_AXES.md). Keep the original charge, support and cut tests on the actual summands and the original strict ordering on replacements. The verifier enumerates the unshifted deficits, recomputes the necessary characteristics and checks all 4,117 tilt exclusions and the recorded section choices. This does not establish the signed identification of the moduli on singular strata.

## Reproduction

The combined tables in this stage use the earlier inputs through the [rank-seven correction](SEPTIC.md). To reproduce their incremental change, keep later extensions disabled. The first command needs only the geometric curve inputs. The second also evaluates the optional GV branch.

```sh
python -B paired_axes.py
python -B paired_axes.py --gv
python -B verify_paired.py
python -B combined.py --gv --verify
python -B combined.py --gv --verify --without-paired-axes --dest previous
```
