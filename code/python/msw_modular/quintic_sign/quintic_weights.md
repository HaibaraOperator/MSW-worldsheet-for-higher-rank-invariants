# The support sign in degrees 13 and 17 on the quintic

This calculation isolates a sign in the [residual-curve calculation](https://github.com/HaibaraOperator/MSW-worldsheet-for-higher-rank-invariants/blob/550b911008cb489397e8dc4a8929d980197ac4ec/code/python/fixed_msw/QUINTIC_FLAGS.md). It uses the families and the stability tests described there for a general quintic. The multiplier below assumes the stated residual families, their deformation spaces and the indicated identifications at the omitted parameters. Exhaustion of all sheaves of the given charge is a separate issue. The [wall sum](quintic_walls.md) checks the total index.

Write $P_d=g_{\max}(d)-1$, so that $P_{13}=21$ and $P_{17}=35$. At loss $i=3$ put $m=i-P_d$, $\ell=5-d-m$, $V=h^0(\mathcal O_X(r))-rd+P_d$ and $U=V-i$. Let $N=2875$ and $C_2=609250$. Here $r=6,\ldots,10$ at degree 13 and $r=7,\ldots,10$ at degree 17.

## The sign of a projective extension

Suppose $A,B$ are simple objects in a common heart with both cross Hom groups zero. Let $p=\dim\operatorname{Ext}^1(A,B)$ and $q=\dim\operatorname{Ext}^1(B,A)$. The Behrend identity for extensions gives

$$
 \int_{\mathbb P\operatorname{Ext}^1(A,B)}\nu\,de
 -
 \int_{\mathbb P\operatorname{Ext}^1(B,A)}\nu\,de
 =(-1)^{p-q-1}(p-q)\nu_A\nu_B.
$$

We use the Behrend functions of the simple moduli after removing the common scalar. Indeed, the [stack identity, Theorem 2.7](https://content.algebraicgeometry.nl/2020-3/2020-3-008.pdf#page=8) has sign $(-1)^{\chi(A,B)}=(-1)^{q-p}$. Removing the scalar changes each single-object weight by a minus sign. The two on the right cancel, leaving the additional minus sign on the left. Nonzero extensions here are simple because the two cross Hom groups vanish. In particular the reverse projective integral enters the forward count with coefficient $+1$.

## The low section and the missing parameters

Let $J$ be the rank-one torsion-free sheaf of degree $d$ on the hyperplane section $S$. In the heart tilted at slope zero take $A=\mathcal O_X[1]$, $B=J$. The only cross Hom requiring a check is dual to $H^2(J)$, which vanishes by surface duality since $d>5$. Hence $p=h^0(J)$, $q=h^1(J)$ and $p-q=\ell$. For an ordinary section, the forward extension is $[\mathcal O_X\to J]$. Its derived dual shifted by one and twisted by $-1$ is a stable-pair complex. Indeed, $Q=J/\mathcal O_S$ is pure since it embeds in the Cohen–Macaulay quotient $J^{**}/\mathcal O_S$. Surface duality gives the stable pair

$$
 \mathcal O_S\longrightarrow\mathcal E xt^1_S(Q,\mathcal O_S)
$$

with finite cokernel $\mathcal E xt^1_S(J,\mathcal O_S)$. The ambient complex follows by dualizing the hyperplane resolution of $\mathcal O_S$. Conversely the sheaf of a pair whose curve is contained in $S$ is annihilated by its equation by purity, and the extension on $S$ is recovered by duality. This hyperplane is unique since two distinct ones intersect on $X$ in degree five. Duality, shifts and twists preserve the deformation germ. The ordinary term of the projective integral is therefore $(-1)^{\ell-1}\ell\nu_J$.

At a missed value the residual classification gives

$$
 0\longrightarrow L\longrightarrow J\longrightarrow\omega_R\longrightarrow0,
 \qquad
 L=\mathcal O_S(2)\quad\hbox{or}\quad
 \mathcal H om_S(I_{M/S},\mathcal O_S)(3)
$$

in degrees 13 and 17 respectively. Here $R$ is the plane cubic or a line and $M$ is a line in the second case. In either case $H^{1,2}(L)=0$ by duality and restriction to the line when present. Thus $q=1$ and the reverse extension is determined by $J\to\omega_R$ and the trace of $R$. Set $K=\mathcal H om_S(L,\mathcal O_S(1))$. Dualizing the reverse triangle with $R\mathcal H om_X(-,\mathcal O_X)[1]$ gives

$$
 B_v=\ker(\mathcal O_X\oplus K\xrightarrow{(1,-v)}\mathcal O_R),
 \qquad 0\ne v:K\to\mathcal O_R.
$$

Indeed the shifted dual of $J$ is the fibre of $K\to\mathcal O_R$, and the dual trace adds restriction of the unit. These $B_v$ are precisely the excluded parameters in the residual families. Their contribution is their intrinsic weight in the whole extension family, with no extra sign from restoring a deleted subset.

* In degree 13 the plane-cubic presentation is a column $\mathcal O_X(-2)\to\mathcal O_X(-1)\oplus I_R$. Its first component is a hyperplane, its second a quadric through $R$ modulo the two shifts by the first component. It gives a projective bundle with dimensions $4+6=10$ per rigid residual cubic. The omitted choices have the same full deformation dimension. The presentation lifts uniquely up to a scalar by vanishing of higher cohomology of the target twisted by two. Choosing the first summand lifts since $H^1(I_R(1))=0$. Its two choices of infinitesimal lift are the two shifts, and the deformed extension splits by $H^1(\mathcal O_R(1))=0$. Adding the separate residual-line family of dimension $1+9=10$ gives $E_{13}=(35+20N)C_2$.
* In degree 17 the full extension family over a hyperplane through $M$ is $\mathbb P\operatorname{Ext}^1_X(I_{M/S}(-2),I_R)$. The vector dimension is 20 also for $M=R$. Pulling back to $I_M(-2)$ gives an extension $W$ by $I_R$ and a lift of the relation $\mathcal O_X(-3)\to I_M(-2)$. The dimensions of the extension, lifted column and changes of splitting are $(1,31,12)$ for distinct lines and $(4,31,15)$ for equal lines. These follow by the normal bundle $\mathcal O(-1)^{\oplus2}$ and restriction of forms to a line. The presentation lifts by vanishing of higher cohomology of $W(3)$ and its filtration lifts uniquely by $\operatorname{Ext}^{0,1}(I_R,I_M(-2))=0$. The whole germ thus has dimension $2+19=21$ even at a deleted parameter. This gives $E_{17}=-60N^2$.

Both additions first occur at loss three. Consequently

$$
 \mathrm{PT}(d,m)=(-1)^{\ell-1}\ell\,h_{1,2}[5]+E_d,
 \qquad h_{1,2}[5]=217571250023750 .
$$

The [rank-one DT/PT identity](https://arxiv.org/pdf/1002.4374#page=3) multiplies the stable-pair series by $M(-q)^{-200}$. Its constant coefficient is one, so the new term at its first occurrence remains $E_d$.

## The high section

In the heart tilted at slope $-r$, take $A=\mathcal O_X(-r)[1]$ and $B=I_W$ for a subscheme with one-dimensional part of degree $d$ and $\chi(\mathcal O_W)=m$. Then $H^2(I_W(r))=0$. Otherwise duality on the pure curve gives an injection $\mathcal O_{C'}(r)\hookrightarrow\omega_{C'}$ on a subcurve of degree $x\le d$, forcing $rx\le2p_a(C')-2\le x(x+5)/5$ by the [quintic genus bound](https://arxiv.org/abs/2210.13411), impossible here. Thus both cross Hom groups vanish and $p-q=\chi(I_W(r))=U$. Forward extensions give $I_{W/P}$ with $P$ a degree-$r$ support. The support multiplier of the ordinary ideal contribution is exactly $(-1)^{U-1}U$, even when $h^1(I_W(r))$ jumps.

One can also check smooth pullback on the new open families. For the line residual the two terms flanking $I_W(r)$ are $I_R(r-1)$ and either $I_{C/S}(r-2)$ for the conic $C$, or $I_{M/S}(r-3)$ for the line $M$. For the plane cubic use the column presentation twisted by $r-1$. Restriction surjectivity and vanishing of higher cohomology in these twists give $H^{1,2}(I_W(r))=0$. In the support sequence the reverse extension by $\mathcal O_X(-r)$ is therefore unique up to scaling and unobstructed. The moduli germ is a projective bundle over the ideal germ of relative dimension $U-1$.

At $(r,d)=(6,13)$ the complementary matrix family, including the reverse integral at a missed support, is separate. Its signed contribution in the stated model is $(-1)^{155}\,3\cdot16\cdot(20+119)N^2=-55148250000$. That term is unchanged.

It follows that the residual summand is $(-1)^{U-1}UE_d$. Factoring out $(-1)^{V-1}U$ requires $(-1)^i E_d$ in the convolution. The [archived comparison](https://github.com/HaibaraOperator/MSW-worldsheet-for-higher-rank-invariants/blob/550b911008cb489397e8dc4a8929d980197ac4ec/data/X5/modular/support_sign_audit.csv) records this prescription in the column `fibre_Omega`. The companion script [quintic_weights.py](quintic_weights.py) verifies all nine changes and six even-loss controls using the PT numerator data. It checks the normalization under the stated geometric inputs. It leaves the historic tables and downstream modular series unchanged.
