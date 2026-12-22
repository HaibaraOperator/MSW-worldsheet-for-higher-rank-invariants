"""Fixed-slope calculation of the second loss in X8 rank four, degree four.

The numerical checks separate the four components of the correction.
The common weight on the incident strata is a hypothesis, see CALCULATION.md.
"""

from math import comb

from fixed_quiver import quiver
from geometry import m, start, support
from projection import profiles, reverse, sections


def no_section_profiles(r, d, i):
    k = 2
    return tuple(
        (u, B)
        for u, B in profiles(k, r, d, start(k, r, d) + i)
        if (G := reverse(B, r + 3))[0] != (1, -1) and sections(G, 1) <= u
    )


def square():
    """Linear square restricted to nonzero determinant at a single slope."""
    s = 4
    # A left or right linear kernel spanning four dimensions gives the
    # complement of the lines on the Klein quadric. Each size-three
    # singular simple propagates through the one-by-one quotient stack.
    singular_simple = 2 * (comb(6, 2) - s * comb(s - 1, 2))
    propagated = comb(s, 3) * s * (3 * (s - 2))
    return quiver(s, 4)[4][0], singular_simple, propagated


def correction():
    """Add to the ordinary low calculation including its nonplanar part."""
    r = d = 4
    if no_section_profiles(r, d, 2) != ((0, ((4, -4), (4, -20))),):
        raise ArithmeticError("Unclassified plane profile at the middle residue")
    k = 2
    s = m(k, 1)
    b = m(k, 2) - s
    W = support(k, r, d) - 2
    if W != r * (m(k, 2) - m(k, 1)) or W != m(k, 3) - 2 + b:
        raise ArithmeticError("Reduced polynomials differ")
    # The original CI incidence has at least one missed direction over
    # every vertical pair, and one more when the pair is on the curve.
    high = 4 * (s * b + (s - 1) * (b - 1))
    # After the connected logarithm use just one orientation of the
    # extensions, accounting for the extra direction over a vertical pair.
    proper = 4 * (s - 1) * (m(k, 3) - 1)
    # Skew lines already occur in the low count with multiplicity W.
    # Each orientation has one more support section.
    skew = 3
    low_jump = skew
    other = skew * (W + 1)
    full, deleted, propagated = square()
    if high + proper - propagated != 4 * (s - 1) * W:
        raise ArithmeticError("Mixed connected contribution")
    if low_jump + other - deleted != skew * W:
        raise ArithmeticError("Singular square correction")
    return full + deleted + propagated - high - proper - low_jump - other


def graph_minors():
    """Torus fixed stable pairs of rows on three columns.

    Return the monomial pairs indexing their three signed maximal minors.
    Their signs do not change the dimension of the determinant image.
    """
    from itertools import combinations, product

    for x, y, z in combinations(range(4), 3):
        yield (y, z), (x, z), (x, y)
    for i, j in combinations(range(4), 2):
        for a, b in product(range(4), repeat=2):
            if a != i and b != j:
                yield (i, b), (a, b), (a, j)


def graph_base():
    """Euler number from an independent Grassmannian quotient calculation."""
    from fixed_quiver import at_one, gaussian, mul

    # Bad three-planes meet the four-space over a unique output line
    # in dimension 2 or 3. Divide the first Taylor term by |PGL_2|.
    good = at_one(gaussian(8, 3), 1)
    for j in (2, 3):
        p = mul(gaussian(4, j), gaussian(4, 3 - j))
        a, b = at_one(p, 1)
        good[0] -= 2 * a
        good[1] -= a + 2 * (b + a * (4 - j) * (3 - j))
    if good[0] or good[1] % 2:
        raise ArithmeticError("Grassmannian quotient")
    return good[1] // 2


def graph_matrix():
    """A graph ideal and two linear rows, with zero determinants removed."""
    from itertools import combinations_with_replacement

    # The projected line is x2=x3=0 after a coordinate change.
    q = [t for t in combinations_with_replacement(range(4), 2) if max(t) >= 2]
    if len(q) != 7:
        raise ArithmeticError("Quadrics through a graph")
    ranks = []
    for minors in graph_minors():
        monomials = {tuple(sorted(t + u)) for t in q for u in minors}
        ranks.append(len(monomials))
    if len(ranks) != graph_base() or max(ranks) > 3 * len(q) - 4:
        raise ArithmeticError("Linear rows or lower pivot")
    return sum(ranks)


def adjacent(low, excess, N):
    """X8 rank four, degree three. Flag V includes the matrix hypothesis."""
    if no_section_profiles(4, 3, 2) != ((0, ((3, -3), (1, -2), (4, -20))),):
        raise ArithmeticError("Additional plane profiles")
    k = 2
    s = m(k, 1)
    z = s - 2
    h = m(k, 2) - s - 1
    # Only ordinary coordinates occur in the degree-three multipliers.
    high = z * (s - 1) * (1 + 2)
    proper = z * (s - 1)
    coincident = z * (2 * 2 - 2)
    nonplanar_low = 2
    nonplanar_high = 2 * (s * h - 2 * z) + 2
    jumps = high + proper + coincident + nonplanar_low + nonplanar_high
    return low + excess + N * (jumps + graph_matrix())
