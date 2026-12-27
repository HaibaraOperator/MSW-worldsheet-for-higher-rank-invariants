# Sections of the rank-two auxiliary sheaf

[Negative twists](TWIST.md) · [Generator](twist_sections.py) · [Verification](verify_twist.py) · [Results](COMBINED.md)

Seven positions previously held for review survive the first Euler test only at equality. The following additional test excludes the corresponding map. It uses geometry alone and the same numerical inequalities, including the zero-correction assumption on X6 and X8. In the [combined tables](COMBINED.md), the seven positions are equations in geometric curve factors. All seven become numerical with the optional GV substitution.

| Model | $(r,d,j)$ | $(c,z)$ | $\chi(E)$ | $N$ | $H\mathrm{ch}_2(E(1))$ | Extension ceiling | Curve degree | Required $g-1$ | Upper bound |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|
| [X5](../../../data/X5/modular/twist_sections.csv) | $(5,1,21)$ | $(0,6)$ | 5 | 11 | −1 | −3 | 11 | 16 | 15 |
| X5 | $(5,2,22)$ | $(0,7)$ | 6 | 11 | −2 | −3 | 12 | 18 | 16 |
| X5 | $(6,6,36)$ | $(1,6)$ | 5 | 16 | 13/2 | 5/2 | 16 | 27 | 26 |
| X5 | $(6,7,36)$ | $(1,7)$ | 6 | 16 | 11/2 | 5/2 | 17 | 30 | 29 |
| [X6](../../../data/X6/modular/twist_sections.csv) | $(6,4,22)$ | $(1,4)$ | 4 | 13 | 7/2 | −1/2 | 10 | 17 | 14 |
| [X8](../../../data/X8/modular/twist_sections.csv) | $(6,3,14)$ | $(1,3)$ | 5 | 14 | 2 | 0 | 7 | 13 | 9 |
| X8 | $(7,1,20)$ | $(1,3)$ | 5 | 14 | 2 | 0 | 7 | 13 | 9 |

## The equality

In the notation of the [rank-two test](TWIST.md#rank-two), the only remaining trials have $\ell=m=4$ or $5$, $j_{\rm tors}=0$, $Q_0=0$. The rows for $v=0,1,2$ give the same test. The `split` column bounds an ordinary unstable filtration of the rank-two sheaf $A$ by adding its two twisted ideal ceilings, with the last quotient required to be tilt positive. It is always below the `needed` column or empty when no such split is possible.

Set $E=A(\lceil\ell/2\rceil)$, $c=c_1(E)/H$ and $z=Hc_2(E)$. Thus $c=0$ or $1$. The ordinary semistable upper bound used in the audit must be an equality. It is $P(z)$ for $c=0$ and the [unit-denominator bound](SECTION_AXES.md) for $c=1$. In particular $E$ has no point defect. The preimage in $E^{**}$ of a nonzero finite subsheaf of $E^{**}/E$ would have the same slopes and second class and larger Euler characteristic. This would violate the very same bound. Thus $E^{**}/E$ either vanishes or is pure of dimension one. The depth sequence gives depth at least two for $E$ at closed points, since a reflexive sheaf has that depth and a pure curve sheaf has depth at least one.

## Strictly semistable case

Only $c=0$ needs consideration. In the two applicable rows, $P(x)+P(z-x)<P(z)$ for $0<x<z$. Equality requires ordinary factors $\mathcal O_X,I_Z$ with $Z$ an extremal curve, in some order. A point defect in either factor is excluded by the genus equality.

The quotient $I_Z(-2)$ of $A$ would have tilt numerator $2k-z-2ku+n\le0$, impossible for the positive part. In the reverse order an extension of $\mathcal O_X$ by $I_Z$ splits. Indeed $h^0(\mathcal O_Z)=1$. Otherwise subtract a constant from a nonconstant function to make its restriction zero on one reduced component. Its image ideal and quotient in $\mathcal O_Z$ are cyclic, both have positive degree by purity and the choice of constant, and their Euler bounds contradict strict superadditivity above. Thus $H^1(I_Z)=0$. Splitting again gives the forbidden quotient.

## Stable case

There is no section of $E$. This follows by stability for $c=0$. For $c=1$ a section would give a torsion-free rank-one quotient and $\chi(E)\le m_1+P(z)-z$, strictly below the required value.

Set $L=E(1)$ and $N=2+\chi(L)$, where
$$
 \chi(L)=\chi(E)+2m_1+kc-z,\qquad
 H\mathrm{ch}_2(L)=k+3kc/2-z.
$$
If $H^0(L)=0$, then $h^2(L)\ge\chi(L)>0$. Serre duality gives an extension by $\mathcal O_X^{N-2}$ using independent classes. The [ordinary extension argument](ORDINARY_AXES.md) gives strictly positive degrees for its ordinary slope factors. Their slopes are at most $(2+c)/2$ by the sequence. For $c=0$ a degree-one rank-one factor would have to be the first and could map neither to $L$ by stability nor into the kernel. Enumerate the partitions of degree $2+c$ and total rank $N$, summing [the refined ordinary bounds](../fixed_msw/bounds.py). The result is strictly below $H\mathrm{ch}_2(L)$ in each row.

Consequently $L$ has a section. It has no divisorial zero since $H^0(E)=0$. Its quotient is $I_C(2+c)$ with $\deg C=z+(1+c)k$. The local depth sequence for this section implies that $C$ is pure. The absence of sections of $E$ and the vanishing $H^1(\mathcal O_X(-1))=0$ exclude equations of degree $1+c$ or less. The exact sequence with kernel $\mathcal O_X$ gives
$$
 g(C)-1=\chi(L)-m_{2+c}+(2+c)\deg C
$$
because $\chi(\mathcal O_X)=0$.

Use the [first-equation bounds](minimal_surface.py) from degree $2+c$ through ten and the Hilbert tail from eleven on. For the last two X5 rows the cubic bound needs the semistable projection test and the unstable alternatives. A degree-one residual cannot have first equation of degree two since it is a pure line. The verifier recomputes the bound from these alternatives. The strict gaps in the table exclude all the remaining trials.

Run the [audit and verification](TWIST.md#reproduction) to regenerate the ledgers. `twist_two.csv` contains the unrefined Euler trials. `twist_ideal.csv` uses `sections` for a trial excluded here. Neither the genus tests nor the ordinary extension comparison uses a change of chamber.
