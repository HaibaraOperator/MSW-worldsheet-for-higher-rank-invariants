# Extra curve coefficients from rank-two sections

[Polar tables](DUAL.md) · [Section calculation](quadric_frames.py) · [Height test](projection_height.py) · [Flag calculation](dual_curves.py) · [Optional GV recursion](GV_RECURSION.md)

We fix the curve Hilbert polynomial throughout. There are two steps. First, the kernel of a surface quotient has its **own genus bound**. Second, on the locus with a first quadric we count **sections of a rank-two object**, including pairs of primitive factors of equal slope. The second step uses additional geometric hypotheses. Neither step needs GV data.

| Model | Excluded restriction cases | Rank-two section counts | Last accepted grades |
|---|---|---|---|
| X5 | [Kernels](../../../data/X5/modular/dual_kernel_bound.csv) | [Contributions](../../../data/X5/modular/dual_quadric_frames.csv) | [Cutoffs](../../../data/X5/modular/dual_quadric_limits.csv) |
| X6 | [Kernels](../../../data/X6/modular/dual_kernel_bound.csv) | [Contributions](../../../data/X6/modular/dual_quadric_frames.csv) | [Cutoffs](../../../data/X6/modular/dual_quadric_limits.csv) |
| X8 | [Kernels](../../../data/X8/modular/dual_kernel_bound.csv) | [Contributions](../../../data/X8/modular/dual_quadric_frames.csv) | [Cutoffs](../../../data/X8/modular/dual_quadric_limits.csv) |

## A second bound on an unstable restriction

Use the [reverse extension](BOUNDARY.md#hyperplane-flags-at-fixed-curve-polynomial) $0\to T\to A\to I_Z\to0$ at degree $n$, loss $i$. Suppose its pure restriction $K$ on $S$ is unstable. Its minimum quotient $T'$ receives a nonzero map from $T$. Both have rank one on the integral hyperplane, so this map is injective. The composite $A\to K\to T'$ is onto. Its kernel injects into $I_Z$, has rank one and trivial determinant, hence is an ideal $I_{Z'}$. A zero-dimensional defect can only decrease the characteristic of the ideal.

Let $b$ be the degree left after removing the torsion in the restriction, as in the earlier bound, and let $-y$ be the degree of the maximal term, measured relative to the hyperplane unit. Subtracting the Chern characters gives $\deg Z'=b+y$. Thus the proposed reverse case can occur only if
$$
 i \ge P_n-P_{b+y}-P_{n-b-y}-(b+y).
$$
This works whether or not $b+y$ is within the chosen range for the forward flags. For example, at degree 33 and loss 38 on X5 the old obstruction has $b=10,y=4$ and the ideal requires at least loss 40. The [code](surface_flags.py) records the discarded cases. In [the surface calculation](hyperplane_rank2.py) use the smaller of $P_{b+y}$ and $P_b+b+P_y$ in the corresponding upper bound. This works for each of the two primitive restrictions separately.

## When the quadric calculation is used

Write $U(n)=n+n^2/(4k)-E_2(n)$, $f=P_n-U(n)$, $L=m_2+U(n)-2n$. The [first quadric grade](DUAL.md#first-quadric-contribution) is loss $f$. For extra loss $j>0$ we require $n\ge 6k$ and both tests below, starting at one and stopping at the first failure.

1. At genus minus one at least $U(n)-j$, the [profile search](projection_height.py) excludes first equations of degree at least three off the large hyperplane cuts. The reverse bound must have passed at all losses strictly below $f$.
2. A section through an ideal of positive residual degree $x$ in the quadric description has upper bound $U(n-x)+P_x+2x$. Here $0<x<(n-2k)/2$ is the strict proper-residual range in the section model. The estimate adds the characteristic bound for the ideal, the rank-two bound and the shift by two. We require
$$
 j < \min_x\big[U(n)-U(n-x)-P_x-2x\big].
$$
The cutoff files give the minimizing residual and the first rejected loss relative to $f$. A failed test does not establish the existence of a curve.

At these degrees two independent quadrics without a common factor cut degree $4k<n$. If they have a common linear factor, the residual cut has degree at most $k$, already in the hyperplane range. The remaining quadric is unique. A destabilizing proper part of its ideal is covered by the large hyperplane cuts. These exclusions motivate the fixed section model. They do not settle its signed local weights.

## Sections at a fixed polynomial

We assume the hyperplane summands of [the earlier calculation](BOUNDARY.md#hyperplane-flags-at-fixed-curve-polynomial) use the same local identifications through the tested losses. After removing them, take the quotient of $I_C(2)$ by the equation of the quadric. We require the remaining primitive and rank-two section descriptions to exhaust the signed integral, including the positive residual test above, the restoration of degenerate presentations and the cancellation of the common point series. We use the signed projective Euler count for the section spaces, including their excess at singular or nonreduced supports. These are stronger hypotheses than the profile tests.

At folded residue $d$ of $n$ modulo $2k$, write $j_0=\lfloor E_2(n)\rfloor$. A rank-two object contributes the projective term
$$
 (-1)^{f+L-1}(L-j)\,\bar h_{2,d}[j_0+j].
$$
If $x=(n-k)/2$ is integral there can be two rank-one factors of the same reduced degree. Put
$$
 g=P_n-P_x-P_{n-x}-x-f,\qquad w=m_1+P_x-x,\qquad L-g=2w.
$$
Let $a_i$ be the rank-one coefficient of degree $x$ at loss $i$ from its first allowed grade. With $u_i=(w-i)a_i$, the additional term is
$$
 \frac{(-1)^{f+L}}2 \sum_{i=0}^{j-g} u_i u_{j-g-i}.
$$
The sum is empty below $g$. For distinct factors the two nonzero restrictions of the frame give a product of projective spaces. Each unordered pair occurs twice in the ordered sum. When the grades agree, the rank-two rational coefficient already contains $a_i/4$ from the double cover. Removing the common sign, the diagonal of the sum together with that cover is
$$
 \tfrac12\left((w-i)^2a_i^2-(w-i)a_i\right)
 =\binom{a_i}{2}(w-i)^2+a_i\binom{w-i}{2}.
$$
The two terms correspond to distinct objects and to the Grassmannian of two independent sections on a repeated object. For signed $a_i$ this uses the indicated signed symmetric-power convention. The code checks the primitive cover and the Grassmannian identity separately. At $j=0$ the total is also checked against the independent split and nonsplit presentation.

For unequal grades we assume the two deleted nonsplit section loci have opposite contributions after counting the common projective term. On distinct simple factors with zero cross Hom, the two extension dimensions are equal by the vanishing Euler pairing at equal slope. Deleting sections in the lower factor in one presentation and retaining the quotient restrictions in the other gives the same projective count. We require this matching of signed integrals also when cross Hom jumps, including coincident surfaces and marks. This last local assertion is a hypothesis. No stability parameter is varied, and no wall-crossing identity or reference D4 index is used.

For example, at $(k,n,j)=(5,33,1)$ the projective term is $114\,486\,147\,000$ and the unordered pair adds $9\,522\,000\,000$. The sum $124\,008\,147\,000$ is the extra term above the hyperplane flags. The factors and signs are computed before any GV substitution.

## Scope of the comparison

There are 60 additional equations for curve factors, 23 on X5, 25 on X6 and 12 on X8. Twenty use a nonzero unordered-pair term. Thirty are within the degree ranges of the optional GV recursion. Of those, 27 have a separately supplied diagonal and agree, while three are inputs to the recursion. Shared lower coefficients and previously inferred top genera make this a consistency check. The other 30 equations are outside the degrees with a complete GV expansion in this calculation. With only the improved ideal bound and the ground quadric case there are eleven undetermined polynomial values after GV. Including the additional quadric equations supplies all eleven.

## Reproduce

```sh
python dual_release.py --ground-only --dest before
python dual_release.py --dest rebuilt
python dual_release.py --dest optional --gv-root "../../../data/GV&PT"
```

The first command retains the improved ideal bound but omits the extra quadric grades. The second uses the section hypotheses as well. The third first regenerates that result, then runs the [separate GV calculation](DUAL.md#optional-gv-series). When a top genus is supplied by the geometry it is excluded from the comparison count.
