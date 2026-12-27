# Section counts that extend the curve series

[Results](RESULTS.md) · [Terminal geometry](ENDPOINT.md) · [Geometric curve coefficients](endpoint_curves.csv) · [Period tests](endpoint_tests.csv) · [Source and case notes](../../../code/python/x10_fixed/calculation.zip)

Three fixed geometric computations add ordinary counts $W_{D,i}$, where $D$ is the curve degree and $i$ the loss from the top term. A rank-one equation with coefficient one then determines the corresponding curve coefficient. The calculation is conditional on the incidence and virtual weights described below. The comparison uses period values only after the geometric calculation has finished. Those values were already available during the development of the model.

## The first disputed cubic term

The rank-one and charged rank-two worldsheet expansions supply the two surface series in a fixed width-two calculation. The auxiliary ranks range from minus two through four. The [seven-rank data](cubic_six_ranks.csv) include the terminal count, correction for lower-width flags and resulting polynomial coefficient. The [point integral](cubic_six_stripped.csv) removes free point factors on the positive higher-rank terms. At the last order the polynomial has only one forced zero. It takes a separate geometric input to determine the rank-one coefficient.

That input comes from the opposite rank-two object. Let $J$ be the Euler count of stable pure sheaves of degree two and characteristic three. The degree-two pair input is $70065315212$. After subtracting $106712672000$ from reducible pairs and 12 from the maximum-genus intersections, division by three gives $J=-12215785600$. For two sections the ordinary count is
$$
 3J+3\cdot12+2774400+53163515200=16518932836.
$$
The third summand counts an exceptional canonical pencil. The fourth is the half difference of the [two orders of degree-one flags](cubic_six_pairs.csv). See [individual terms](cubic_six_negative.csv) and the source note cubic-six-sections.md.

| Loss | Ordinary $W_{3,i}$ | Geometric $P^+_{3,i}$ |
|---:|---:|---:|
|0|0|18|
|1|13|−2862|
|2|−6310|1085254|
|3|3510028|621460474|
|4|−1062986774|42923769036|
|5|213008748980|1087372866928|
|6|−192967103003984|−163511575952096|

The [unit inversion](cubic_six_totals.csv) recovers all six lower controls and changes the old loss-six term by $1017264840$. At loss seven the Euler characteristic is zero and the forced zero of the polynomial disappears. This explains the stopping point of this test. The later inputs are retained from the preceding construction.

## Width three and the next quartic and quintic counts

At first degree three, second character $1/2$ and Euler characteristic four there are six possible universal families. Their [section multiplicities](width_three_grass.csv) give
$$
 3Y_1=2Z+10U-5V,\qquad 3Y_{-1}=2Z-5U+10V.
$$
Here $Z=-38249172350$ is a [rank-three surface residual](width_three_residual.csv). The [two extremes](width_three_extremes.csv) are $U=-198832000$ and $V=-12211623964$. The negative extreme includes a sheaf of degree one in degree-zero cohomology. Its contribution cancels a dependence on a connecting map, as illustrated by [these flag dimensions](width_three_extensions.csv). The resulting [ordinary integrals](width_three_totals.csv) are $28757638350796$ at degree four and loss seven, and $232036857316$ at degree five and loss nine. See width-three-next.md in the archive.

## Widths three and four with smaller equal-ratio subobjects

For translated width $h$, second character $-h/2$ and Euler characteristic $N=3h-e$, the section model uses a Laurent polynomial in the presentation rank. It is the logarithm of the fixed subspace flags ordered by the ratio of rank to width. The [calculation](equal_sections_ranks.csv) is checked twice, once with iterated commutators and once by cutting words into ordered lists. The key additional hypothesis is divisibility by $(1+y^{-1})^N$ after the lower-width terms are included. This models virtual sections of Euler characteristic $N$. It is exact for an ordinary space of $N$ sections. The generalization to excess sections is an assumption. It needs justification on the compact strata.

At deficit $e=0,1,2$ the quotient has at most two terms. Its [input rows](equal_sections_seeds.csv) come from the rank-zero trace and the preceding width after point removal. The positive row predicts the [following ordinary counts](equal_sections.csv).

| Degree | Loss | Terminal | Short contribution | Total |
|---:|---:|---:|---:|---:|
|6|9|27754984|0|27754984|
|10|26|−276718|66|−276652|
|10|27|222773899|4818912|227592811|

Using the full dimension of sections including the excess in the symmetric Gaussian factor would give $27386272$ for the first row. This fails the period test by $368712$. Both degree-ten rows test the same virtual prescription used at degree six. All the calculations here use subobject flags at a single limiting centre for each translated character. The derivation assumes their projective extension weights and their connection to the compact MSW index. It does not establish a general reconstruction theorem.
