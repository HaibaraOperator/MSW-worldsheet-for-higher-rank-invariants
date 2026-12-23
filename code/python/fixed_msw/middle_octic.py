"""Second losses on X8 at degrees three and four, at a fixed polynomial.

The numerical checks include two counts of the degree-three contribution.
See CALCULATION.md and OCTIC.md for the deformation and sign arguments.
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
    """X8 rank four, degree three. Flag V has a separate marked calculation."""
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


def cubic_matrix():
    """No-section cubic. Count the determinant image in two ways."""
    from collections import Counter
    from itertools import combinations

    vertices = range(4)
    edges = tuple(combinations(vertices, 2))
    ranks = []
    for pencil in combinations(edges, 2):
        image = set()
        for u in edges:
            degrees = Counter(sum(pencil + (u,), ()))
            if u in pencil or len(degrees) < 4:
                continue
            # A spanning tree gives one determinant monomial.
            for a in (2, 3):
                image.add(tuple(degrees[i] - 1 + (i == a) for i in vertices))
        ranks.append(len(image))
    # Vary the graph line in Gr(2,4). The two ordinary orbits are
    # pencils contained in the Klein quadric and its transverse secants.
    lines = 4 * comb(3, 1)
    secants = comb(6, 2) - lines
    base = comb(4, 2)
    contained = comb(3, 2)
    flags = lines * (5 * contained + 6 * (base - contained))
    flags += secants * (2 * 6 + (base - 2) * 8)
    if flags != base * sum(ranks):
        raise ArithmeticError("Cubic graph incidence mismatch")
    return sum(ranks)


def cubic(low, excess, N):
    """Rank-three middle, loss two. The ordinary determinants are cubic."""
    if no_section_profiles(3, 3, 2) != ((0, ((2, -1), (1, -1), (1, -4), (2, -9))),):
        raise ArithmeticError("Additional cubic profiles")
    s = m(2, 1)
    high = (s - 2) * (s - 1) * 3
    proper = (s - 2) * (s - 1)
    simultaneous = (s - 2) * (4 - 2)
    nonplanar = 2 + 2
    return low + excess - N * (high + proper + simultaneous + nonplanar + cubic_matrix())


def first_middle_cubic():
    """Complement of a graph pencil, X8 rank three at the first loss.
    Count the fixed-target matrices before deleting zero determinants.
    """
    from bounds import middle
    from geometry import P, lines, sign

    k = 2
    r = d = 3
    if not middle(k, r, d, 1) or any(2 * P(k, t) >= r * t for t in range(1, d + 1)):
        raise ArithmeticError("Middle pencil section")
    x = support(k, r, d) - 1
    s = m(k, 1)
    z = s - 2
    n = (z - 1) + (s - 2) + x
    if not (r * (s - 1) < x and r * (m(k, 2) - 1) > 2 * x):
        raise ArithmeticError("Middle slope")
    # Normalize O^2 -> O_L(1). The two columns have degrees 1,2.
    linear = 2 * s - 3
    quadratic = 2 * m(k, 2) - 4 - s
    if linear - 1 + quadratic - 1 != n or quadratic != x or n + 2 + 1 - 4 + 1 != n:
        raise ArithmeticError("Middle cubic smoothing")
    proper = 2 * z
    # In a proportional linear column the quadratic partner can give
    # a zero determinant in the quadratic graph ideal modulo H.
    delete = proper * (m(k, 2) - 3 - s)
    lost = 2 * z * (s - 1)
    if delete != lost or quadratic - (m(k, 2) - 3 - s) != m(k, 2) - 1:
        raise ArithmeticError("Middle cubic incidence")
    return sign(n) * lines(k) * (linear * quadratic - delete + lost)


def checked_square():
    """Rank four, degree four. Rebuild the middle correction from
    the two h^1 jumps, the fixed square and the extension dimensions.
    """
    from math import comb

    k = 2
    r = 4
    s = m(k, 1)
    conics = m(k, 2) - s
    # Ground flag and one more rank from the exceptional columns.
    V = support(k, r, r)
    n = (s - 1) + (conics - 1) + V - 1
    square_dim = (s - 2) * r * r + 1
    if n != square_dim or n + 4 + 1 - 6 + 1 != square_dim:
        raise ArithmeticError("Square and singular vertical pair")
    # The alternating resolution at a skew or plane target.
    W = 4 * m(k, 2) - 4 * s + 1
    base = s * (comb(s, 2) - s)
    if base + W - 1 + 1 != square_dim or W != V - 1:
        raise ArithmeticError("Resolution columns and reverse")
    # The equal-polynomial primitive factor and the marked cubic.
    if r * conics != V - 2 or r * (m(k, 3) - 2) != (r - 1) * (V - 2):
        raise ArithmeticError("Reduced constant at the split locus")
    # Two lifts of a full fibre impose just one support value.
    on = s * (s - 1) * (conics - 1)
    off = s * s * conics - on
    excess = off + 2 * on
    proper = s * (s - 1) * (m(k, 3) - 1)
    # The square determinant has two orientations of a spanning
    # linear kernel, and the factors of sizes one and three.
    stable = 2 * (comb(comb(s, 2), 2) - s * (s - 1))
    u = 3 * (s - 2)
    product = comb(s, 3) * s
    for h in (conics, conics + 1, u):
        # q=1 first derivative for extension orders minus split flags.
        # Expand in u=q-1. Compare the connected numerator divided
        # by u with the geometric series for projective dimension h minus one.
        for j in range(h):
            if 2 * comb(h, j + 1) - comb(h, j + 1) != sum(comb(i, j) for i in range(j, h)):
                raise ArithmeticError("Extension and fixed flag ranks")
    skew = comb(comb(s, 2), 2) - s * (s - 1)
    direct = quiver(s, r)[r][0] + stable + u * product - excess - proper - skew * (1 + W)
    short = quiver(s, r)[r][0] - (s * (s - 1) + skew) * (V - 2)
    if direct != short:
        raise ArithmeticError("Restored determinant terms")
    return direct


def short_grade_identities():
    """Exact polynomial identities for two marks when all forms are ordinary."""
    from octic_five import Polynomial, symbols, vertical_chart

    if not vertical_chart():
        raise ArithmeticError("Fibre-algebra normal form")
    one = Polynomial({(): 1})
    p, q, w, j, rho, F, G, A, B, C, D = symbols(11)

    # x=1 at the two points. u^2=w+(j-rho)u and v=u+rho.
    def mul(X, Y):
        return (X[0] * Y[0] + w * X[1] * Y[1], X[0] * Y[1] + X[1] * Y[0] + (j - rho) * X[1] * Y[1])

    y = mul((rho, one), mul((p, q), (F, G)))
    if y[1] != (p + j * q) * F + (j * p + (w + j * (j - rho)) * q) * G:
        raise ArithmeticError("Linear coefficient of the ordinary normal")
    if mul((p, q), (A, B))[0] - mul((Polynomial(), one), (C, D))[0] != p * A + w * (q * B - D):
        raise ArithmeticError("Canonical and vertical equation")
    # Two distinct lifts. Eliminate the value of the high coefficient at
    # the second point and replace the centres by the projected differences.
    u, v, X, Y, d, E, F, H, a, b, f, g, R, T, yq = symbols(15)
    yp = -a * (g + d * R + (X - Y) * T)
    fq = f - d * u - (X - Y) * v
    Aq = b * fq
    Ap = Aq + d * H + (X - Y) * E + (yp - yq) * F
    L = yq + a * g
    Z = X - a * b
    W = Y - a * b
    H0 = H - b * u - a * R * F
    E0 = E - b * v - a * T * F
    if L * b + W * g != yq * b + Y * g or X * f - a * Ap != Z * (f - a * E0) + a * (
        W * E0 + L * F - d * H0
    ):
        raise ArithmeticError("Two lifts over a common projection")
    # Trace determinant. Clear the denominator 1-R*d[2] from the
    # change of variables that absorbs a residual mixed term.
    l1, l2, l3, d1, d2, d3, z1, z2, z3, r, t, s, c = symbols(13)

    def det(L, D, Z):
        return (
            L[0] * (D[1] * Z[2] - D[2] * Z[1])
            + L[1] * (D[2] * Z[0] - D[0] * Z[2])
            + L[2] * (D[0] * Z[1] - D[1] * Z[0])
        )

    L, D, Z = (l1, l2, l3), (d1, d2, d3), (z1, z2, z3)
    scale = one - r * d3
    Lp = (scale * l1 + r * d1 * l3, l2 + t * c * r, l3)
    Zp = (scale * z1 + r * d1 * z3, z2, z3)
    moved = det(Lp, D, Zp) + scale * (s * Lp[1] + t * c * Zp[0])
    original = det(L, D, Z) + s * l2 + t * c * z1
    if moved != scale * (original + s * t * c * r):
        raise ArithmeticError("Missing sheet derivative in the split pair")
    return True


def marked_degree_three(r):
    """Second evaluation of the two short octic sectors.

    Count the marked matrices before deletion in the positive chart, then
    restore the vertical and punctual fibres and the CM and unsectioned strata.
    """
    from geometry import MODELS, lines, sign

    if r not in (3, 4) or not short_grade_identities():
        raise ValueError(r)
    k = 2
    s, e = m(k, 1), MODELS[k][2]
    z = s - 2
    D = k * r - 3
    V = support(k, r, 3)
    n = (z - 1) + (s - 2) + (V - 1)
    J = support(k, r, D) - 1
    # A full fibre outside the projected line, plus one direction
    # over the pencil, in addition to the punctual restoration.
    ground = z * (s - 1)
    restore = ground * (2 + (s - 2) + 2)
    moved = 2
    if r == 3:
        # ker[O^2 -> O_L(1)], then a coprime pencil of quadrics.
        h = 2 * s - 3
        W = 2 * m(k, 2) - 4 - s
        if J != W or n != h - 1 + W - 1:
            raise ArithmeticError("First pencil dimension")
        gross = (2 * e + 2) * (h - 1) * (W - 1) + 2 * (h * W - (h - 1) * (W - 1))
        first = 2 * z
        second = 2 * m(k, 2) - 5 - s
        if n != 2 + first - 1 + second - 1 or J - 1 != second:
            raise ArithmeticError("Second pencil dimension")
        delete = 2 * z * (m(k, 2) - 3 - s)
        coprime = (comb(3, 2) - 2) * (first * second - delete)
        # Plane torsion, a vertical pair and a quadratic column.
        rank = m(k, 2) + 3 * s - 3 - s - 3
        base = (z - 1) + (s - 2)
        vertical = z * (s - 3) * (rank - (m(k, 2) - s - 3))
        unsectioned = cubic_matrix()
        dim = (4 * m(k, 2) - m(k, 3) - 8) + 2 * comb(s, 2) - (1 + 4 + 2 * z)
    else:
        h = m(k, 2) - 3 - z
        W = m(k, 3) - 4 + m(k, 2) - s
        if W != J or n != (s - 1) + (h - 1) + (W - 1):
            raise ArithmeticError("First graph dimension")
        gross = ((s - 1) * h + s * h - s + 1) * e * (W - 1) + 2 * s * h * W
        second = m(k, 3) + m(k, 2) - 5 - s
        if n != 1 + (s - 2) + h + (second - 1) or second != J - 1:
            raise ArithmeticError("Coprime graph dimension")
        torsion = m(k, 2) - s - 3
        coprime = 2 * ((s - 1) * second - z * torsion)
        # Alternating resolution with one fixed row and a cubic column.
        rank = 4 * m(k, 2) - 4 * s + 1 - 3
        base = (s - 1) * (comb(s, 2) - s)
        vertical = 2 * rank + z * (s - 3) * (rank - torsion)
        unsectioned = graph_matrix()
        dim = 3 * (m(k, 2) - 3 + 2 * s) - 9 - (1 + 4 + 2 * z) + 1
    if rank != J or base + rank - 1 + 1 != n or dim != n:
        raise ArithmeticError("Extra reverse or no-section dimension")
    for marks, rank, dim in ((1, 4, n), (2, 4, n + 2), (2, 6, n)):
        if n + 2 * marks + 1 - rank + 1 != dim:
            raise ArithmeticError("Point smoothing dimension")
    if r == 3 and not r * (s - 1) < V - 2 < r * (m(k, 2) - 2) // 2:
        raise ArithmeticError("Middle constant inequality")
    return sign(n) * lines(k) * (gross + restore + moved + coprime + vertical + unsectioned)
