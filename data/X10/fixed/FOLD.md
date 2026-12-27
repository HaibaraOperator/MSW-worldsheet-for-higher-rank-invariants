# Closing rank four without GV inputs

[Grade seven](fold_seven.csv) · [Grade eight](fold_adjacent.csv) · [Subspace equations](fold_ranks.csv) · [Rank-two reflection](fold_m4.csv) · [Ordinary checks](fold_ordinary.csv) · [Separate calculation using periods](CLOSURE.md)

In the fixed incidence model, all 26 polar positions at rank four are now numerical without a GV curve table or a wall-crossing formula. This uses low-rank worldsheet traces, the fixed geometric starting data, section choices on the decantic and the modular reconstruction. Four new primitive results in this branch are

| Representative $d$ | Grade $j$ | $\Omega$ | $\bar\Omega$ |
|---:|---:|---:|---:|
| 0 | 7 | 339491525883004 | 339491525883004 |
| 1 | 7 | −944242946982128 | −944242946982128 |
| 0 | 8 | −265929184017572500 | −265929184021001908 |
| 1 | 8 | 417290412595333424 | 417290412595333424 |

The difference in the third row is the proper cover $-3429408$. The earlier period evaluation was known during development. Its values helped identify the relevant strata. The separate calculation and the [file-access audit](geometry_inputs_used.csv) establish computational independence of the curve inputs. Agreement is a consistency test with substantial common assumptions.

## Where the information comes from

At grade seven the two unknowns are calculated by fixed flags. The remaining pair at grade eight is subject to one modular constraint. To supply the last scalar use geometry to determine the first **nonpolar** middle coefficient. This matters because the worldsheet reconstruction relates that coefficient to both polar charges. Neither the period constraint alone nor the absence of additional negative-energy states would select the final scalar.

The assumptions before grade seven remain in force. In particular these are signed ordinary Euler weights in a model for the MSW index. The compact virtual measure, finite-point duality including singular hulls, and the excess-section prescription in [the equal-ratio model](MIDDLE.md) require independent geometric justification. We also detail the new incidence assumptions below. Equal-slope logarithms use flags in one fixed object. They share algebra with Hall-algebra methods. No identity transporting a known spectrum between two stability conditions is supplied as input.

## Grade seven at translated width four

Let $p_i$ be the degree-zero point coefficients, $p=\sum_i p_i x^i$, $P=231200$ the degree-one Euler count, and $J=-12215785600$ the connected count at degree two. Triples store rank, first degree and twice the second character. $R$ denotes the auxiliary rank in a section space. It is distinct from the divisor rank. The new terminal rows have Euler characteristic $N=7$.

### The neutral row

The [two shorter widths](FOUR.md) have ranks $-2,\ldots,2$. At $N=4,3$ their respective vectors are
$$
 (3,12,18,12,3),\qquad
 (231200,923072,1382016,919616,229472).
$$
Compute the middle entries by removing a rank-one incidence from the rank-two trace. The right-hand entries come from the degree-two ordinary series and a two-generator degree-one quotient. Remove one or two free point factors to get the opposite entries.

Write $C_R$ for the half-bracket of these vectors. For an ordered pair of indices $a<b$ with $a+b=R$, weight the product by $(aN_b-bN_a)/2$ and sum the two distributions of $4,3$. Only these proper widths can occur at equal ratio. The extreme rank five is excluded by the cost-two test for degree one at rank five in [the restriction calculation](SEVENTH.md), using the filled kernel and its dual.

For the stripped extreme at rank four consider four independent sections of a degree-two sheaf of characteristic three. Under the same saturation convention as the lower section tests, a stable object needs excess cohomology and the 12 dual intersections contribute. A pair of degree-one sheaves can contribute through a canonical pencil with two sections and a factor of characteristic two. Each factor then has half the sections. The specific lift hypothesis is as follows. Write $\alpha,\alpha+u$ for the extension dimensions and $u$ for the one-way Hom dimension. The high subobject admits all lifts. Subtract the translations on the split object and include $2-\alpha$ for the full canonical lift on the dual. With the balanced half weight this gives $((\alpha+u)-u+2-\alpha)/2=1$ per pair. This continuation of the low-degree lift convention is conditional even where the section dimensions are known.

Thus $t=12+3P=693612$. The rank-four logarithmic coefficient at the preceding order was $21/4$. Restoring four point factors on the positive side gives
$$
 Y_R+C_R=(t+4p_1\,21/4)\binom7{4-R}+t\binom7{3-R}.
$$
The [nine ranks](fold_neutral.csv) satisfy the point reflection in both directions. They give $Y_0=135408168$ and $Y_1=125604288$. To obtain the surface coefficient add the four [rank-one terms](fold_terms.csv) and the [two-line correction](MULTI.md), then apply the sign. The ordinary rank-one row at degree eight and loss 19 gives a separate check on $Y_1$.

### The charged row

At second character $+1$, the original extremes are $4,-6$. The negative rank six would require a degree-two rank-six sheaf of Euler characteristic at least eight, beyond the maximum of seven. Rank four after twisting by $-1$ gives a degree-one quotient with four sections. This gives $Y_4=P$. Rank three untwists to $(3,1,-3)$ of characteristic $-1$. The stripped ordinary rank-three term vanishes by the support argument in [the preceding calculation](FOUR.md). Inverting the unit choices at characteristic $-1$ multiplies the ordinary series in the rank variable by $1+y$. The second term is the degree-one tail of the stripped rank-two count, so $Y_3=12P$. Higher characteristics contribute no free points at rank three.

At rank $-5$ the twist uses $(5,1,-5)$ at characteristic five. The only ordinary flags at this bound have units and one residual charge. The stripped value is
$$
 -575+5(-2862+5\cdot575)=-510.
$$
The remaining proper pair is $(-1,1,1),(-4,3,1)$ at parameter two with characteristics $1,6$. Twisting the second factor and using the degree-one rank-four ceiling gives $12/\binom43=3$. For the first, twisting by one gives characteristic $-1$ on the shifted object. The dual curve has characteristic $+1$, hence loss **two**. Use the full single-generator count $P^+_{1,2}=231203$. Using only the pencil would miss $3P$. The fixed extension pairing in this order is $-1$. Removing it gives $Y_{-5}=-510+3(P+3)=693099$. Here one assumes the saturated negative extension and finite correction identify these two contributions even at singular supports.

No proper equal-ratio width remains. The [polynomial](fold_charged.csv) has the three multipliers $Y_{-5},Y_3-7Y_4,Y_4$ at exponents $2,3,4$. This gives $Y_0=63107079$ and $Y_1=37219693$. Add the shorter rank-one terms and the repeated line from [the preceding grade](FOUR.md). The ordinary trace at degree seven and loss 15 checks $Y_1$.

## A fourth second Chern number

Use the [fixed determinant reflection](REFLECTION.md) at rank two, now with a quotient of degree up to three. $M_c(n)$ denotes the stripped ordinary count with determinant one, second Chern number $c$ and characteristic $n$. For a pure curve of degree $d$ and characteristic $k$ assume the connected quotient difference is $(2k-d)J_d(k)$. In the positive representative set
$$
 A(k)=(2k-1)_+ P,\quad B(k)=(2k-2)_+ (J-\mathbf1_{2\mid k}P/4),\quad
 D(k)=(2k-3)_+ (J_3+\mathbf1_{3\mid k}P/9).
$$
Here $J_3=1700894366474400$ is obtained by subtracting products in the [geometric cubic](reflection_cubic.csv). The connected degree-three quotient hypothesis extends the earlier degree-two test. With products of kernels denoting convolution, put $(K M)(n)=\sum_j K(j-n)M(j)$. Removing disconnected quotients gives
$$
 T=A M_3+(B-A^2/2)M_2+(D-AB+A^3/6)M_1,\qquad
 M_4(n)-M_4(2-n)=T(n)-T(2-n).
$$
The signs follow by expanding the inverse exponential of the marked quotient series and taking its positive degree part with a minus sign. The reflected hull and products on the symmetric part cancel by assumption.

For the triple $(2,1,-7)$ write $i=9-n$. The ordinary shorter terms are
$$
 nP^+_{4,i}-\frac{n(n+1)}2\rho_i+
 \sum_{j=0}^{i-4}(11-2j)\rho_j K_{i-3-j},
 \qquad K_1=3,\quad K_s=\binom s2P\quad(s>1).
$$
Here $\rho$ is the signed rank-one trace. The kernel is stripped before convolution. The complementary term is the coefficient of $p^{-2}Y_{3,2}$ at deficit $6-n$. At $n=2$ all terms were previously obtained. At zero the direct curve term drops out. The [exact subtraction](fold_m4.csv) gives $M_4(0)=24459200483416004$ and the stripped terminal $8760118450972136$.

## Widths three and four at deficit six

Use second character $-h/2$, $N=3h-6$. Continue the width-two, two-generator count to characteristic $n=4$. For $3\le n\le5$ the assumed incidence rule is
$$
 \binom n2(J-\mathbf1_{2\mid n}P/4)+36\mathbf1_{n=3}
 +\sum_{-1\le a<n/2}\frac{n-2a}{2}P^+_{1,a+1}P^+_{1,n+1-a}
 +6(n-1)P+c_nP^2 ,
$$
with $(c_3,c_4,c_5)=(0,2,6)$. The canonical low pencil gives two lifts per high section. A regular two-section low factor gives the same $2(n-2)$ per pair, with half weight when the two characteristics coincide. This yields $193459800400$ at four. The case five is only needed for the later GV-assisted extension.

At each width use the negative ranks from shorter widths after point removal. The two largest ranks have ended after stripping, by [the preceding dual estimates](MIDDLE.md). At $R=2h-2$ the final quotient test leaves ordinary slope semistability. A curve defect can have degree at most one. We assume the same ordinary identification and finite transpose formula on the equal factors. The two stripped terms are
$$
 [x^6]p^{-4}Y_{3,4}=45+27P,\qquad
 [x^6]p^{-6}Y_{4,6}=363+8P.
$$
For the first, the dual at its upper characteristic six gives $3\binom64=45$. The filled lower-cost family is dual to $(4,1,-3)$ at four with count 3. The assumed maximal hull has characteristic six, so the degree-one quotient contributes $3(4(6-3)-3)P$. For the second, the dual at characteristic eight uses two equal four-section blocks. The two-plane computation of [the neutral subspaces](FOUR.md) gives $363$. The all-quadrics hull has count one and characteristic eight. Its quotient contributes $(6(8-6)-4)P$. This uses the hypothesis that these filled strata exhaust the indicated defect terms. The estimates and small-width counts separately do not prove that hypothesis.

Width three also has its known surface term and the reflected $R=2$ just computed. Seven constraints on six coefficients are consistent. Width four then has six independent inputs and six coefficients. The [equations](fold_ranks.csv) verify the required root multiplicity at $-1$. The two ordinary predictions are $W_{6,13}=749371224593388769$ and $W_{10,31}=8746218753788377348$. The [middle row](fold_middle.csv) yields $\bar\Omega_{4,2}[8]=-3087072330648056743$.

## Solving the modular ambiguity

Insert the known polar data, including the two grade-seven values, into the rank-four worldsheet reconstruction. With $A=\Omega_{4,0}[8]$ the two affine rows become
$$
 \bar\Omega_{4,2}[8]=-8937514379034651743-22A,\qquad
 \Omega_{4,1}[8]=-114567955439811576-2A.
$$
The coefficient $-22$ makes the first equation invertible. The [integer solution and a unit perturbation](fold_adjacent.csv) fix the last pair. A separate [Jacobi calculation](closure_rank4_j256.csv.gz) through grade 256 tests the affine reader and the four anomaly contributions. Its input polar data agree with this calculation.

The source files quartic_seven.py and fold_sections.py are in the [calculation archive](../../../code/python/x10_fixed/calculation.zip). All numerical identities here are exact checks of the model. The unproved compact identifications remain necessary for an interpretation as MSW invariants.
