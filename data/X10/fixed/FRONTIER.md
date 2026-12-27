# An unsuccessful test of three further rank-four equations

The discrepancy below applies to the previous middle coefficient. Both proposals agree with the [updated rank-four equations](CLOSURE.md).

[Excluded trial solutions](frontier_excluded.csv) · [Closest integral tests](frontier_nearest.csv) · [Neutral terms](frontier_neutral.csv) · [Charged terms](quintic_six_candidate.csv) · [Kernel diagnostic](frontier_kernel.csv)

**None of the estimates on this page is used as a coefficient input.** The calculation tests possible continuations of the fixed degree counts, under the same flag and modular conventions. There is no independent value for the last integer here. The file frontier_four.py can be run after the ordinary rebuild. It only writes diagnostic tables.

Use $A=\Omega_{4,0}[8]$, $Z=\Omega_{4,1}[8]$, $X=\Omega_{4,2}[6]$, $Y=\Omega_{4,2}[7]$ throughout. The two high-loss trial counts are deliberately underdetermined geometrically. Their integer outputs illustrate why divisibility by the diagonal alone is not a sufficient check.

## Two trial counts

| Degree | Loss | Lowest genus | Estimated ordinary count | Diagonal | Trial primitive index |
|---:|---:|---:|---:|---:|---:|
| 24 | 188 | 113 | 23082584628019 | 38 | $A=-265929184017572500$ |
| 25 | 205 | 121 | −247732779974548 | 42 | $Z=417290412595333424$ |

At degree 24 the section baseline is 23082600200850. The provisional extra strata total −15572831. These terms assume a decomposition into independent extensions, the double-ideal incidence, and a residual count at the lowest equality. In particular the candidate coefficient −53815 of the rank-two term is inferred from a numerical residual. Its geometric classification is still open. To obtain it, remove free points from the degree-16 flag counts at losses 72–76. Remove the contribution $(22-i)\rho_{4,0,i}-\binom{23-i}{2}p_i$, where $p_i$ is the free point coefficient. The residuals are $0,0,2450,-1076964,229060506$. In the related degree-six test define $F_i=(10-i)\rho_{2,0,i}$ for $0\le i\le2$. After removing points and this contribution, the residual series starts with $0,68,-20478$. Call it $R$. The coefficients of $F^2/2+RF$ at losses 0–2 are $2450,-1083880,232557036$. Under the provisional splitting, the last residual then gives
$$
229060506-232557036-288(6916)
=297+13(11)(-11500)-6310(12)(33)+25K.
$$
This is the source of $K=-53815$. The proper cover in the final neutral trial is $-3429408$. It has already been subtracted.

At degree 25 the trial uses the leading section count with lower equal-slope factors and four further candidate incidences. Their net correction is $202872+504+34128+34776+4410=276690$. Singular flags and their signed weights are unresolved at this order. Both degree tests multiply back to their candidate counts in the explicit ordered flag calculation.

## Why the trial pair fails

The first degree-26 equation and the modular equation require
$$
Z=-299681282438498172-2A-50672t,\qquad t\in\mathbb Z.
$$
Substitution gives $t=-46278331749671649/12668$. Equivalently the numerator before division by 50672 has remainder 1708. Thus the proposed pair already fails before using the second degree-26 equation. With that second equation each proposed value separately misses the integer lattice. The closest neutral value differs by $-386042$ and the closest charged value by $-13106140$. Those are taken at different integers. The failure does not identify which earlier assumption or which omitted stratum is responsible. Rounding either value would supply an unfounded extra assumption.

## A falsifiable next test

At degree 26 and loss 224 the flag calculation uses genus 128 and higher, with the genus-131 boundary kept affine. On imposing the two degree-26 equations and the modular relation it requires
$$
W_{26,224}=-210443580766722220823016-14574259553280s.
$$
The new loss already uses the rank-five charged input at grade five. Explicit ordered flags check the constant and the closest-to-zero case. The dependence is affine because only one rank-four or rank-five term can occur in a chain of total surface degree at most five. The only variable curve term has full degree 26. The lowest possible absolute value for any integer $s$ is $573601313256$, obtained as $-573601313256$ at $s=-14439401192$. No value in this residue class has been justified by a geometric classification. An independent upper bound smaller than this minimum would refute the set of simultaneous assumptions used in this test. The minimum is a consistency bound and provides no criterion for choosing $s$.
