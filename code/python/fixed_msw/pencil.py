"""Small residual systems at a fixed pencil subcurve.

For the degree-eight quintic and degree-five sextic the direct tests are
in pencil_checks and CALCULATION.md. Flag P retains additional assumptions.
"""

from fractions import Fraction
from math import comb

from bounds import primitive_bound
from geometry import MODELS, P, lines, m, sign, support


def simple(s, product, vanishing, cost):
    """One projective linear relation with independent entries."""
    n = 2 * s - product
    return sign(n - 1 + cost) * (n - 2 * vanishing)


def pair_surface(k):
    """Euler number of a smooth degree-five surface in ordinary P^3."""
    if k != 5:
        raise ValueError(k)
    return k * (k * k - 4 * k + 6)


def second_quintic(e, N, C, U):
    """Degree seven. Correct the regular primitive reduction at cost two."""
    S = pair_surface(5)
    # Ground conic. One quotient killing the unit, its flags, and
    # the double-divisor adjustment. Six nonfree generator incidences.
    z, Y, J = 2, -4, 6
    M = (z - 1) * e + Y + J
    marked_ground = 2 * M + (2 * z - J) + 2 * z
    # A simple conic relation of cost one, with a canonical mark.
    pencil_points = 2 * (e - Y) + 2
    residual_points = 2 + (2 - J)
    conic_marks = pencil_points + residual_points
    # Coprime quadratic pencil on a conic and its independent relation.
    quadratic = (3 - 2) * (5 - 2 * 2)
    # Distinct lines. Integrate the marked blowup, remove the ordinary
    # marked primitive part, and add the two possible degree-one pencils.
    pencil_over_pair = 4 * e + 2 * S + 2 * 4
    other_marks = 2 * (8 + 4)
    marked_pair = -(pencil_over_pair + other_marks) + 2 * S
    pair_pencils = -2 * 2
    # Double line. Three singular hyperplanes with a cyclic quotient.
    # Each has four planar section choices. Include the independent
    # pencils over the conormal directions, then remove the ordinary term.
    cyclic = 3 * 4
    independent = 2 * 2 * 2 - 3 * 2
    ribbon = -cyclic - independent + 2 * 3
    # The kernel I_B I_L over a repeated line has a full projective
    # line of canonical marks everywhere on L, including the contacts.
    pencil_marks = 3 * 2 + (e - 2)
    repeated = -(pencil_marks + 3 * 2)
    return (
        (marked_ground + conic_marks + quadratic) * C
        + (marked_pair + pair_pencils) * U
        + (ribbon + repeated) * N
    )


def correct(k, d, i, regular, C, T):
    """Input is the regular planar expression, including the primitive marks."""
    N, s, e = lines(k), m(k, 1), MODELS[k][2]
    U = comb(N, 2)
    b = list(regular)
    if (k, d) == (5, 7):
        # The ordered hyperplanes lie in P^2 x P^2 blown up at one point.
        pair = -(3 * 3 - 1 + 4) + 3
        marked = 2 * (s - 3)
        repeated = -comb(s - 2, 2)
        b[1] += (marked + simple(s, 4, 2, 1)) * C + pair * U + repeated * N
        if i == 2:
            b[2] += second_quintic(e, N, C, U)
    elif (k, d, i) == (5, 8, 2):
        # At cost two the simple relation belongs to a twisted cubic.
        # The residual elliptic family has Euler number zero.
        b[2] += (2 + simple(s, 5, 1, 2)) * T - 3 * 2 * N * C
    elif (k, d, i) == (3, 5, 2):
        # One repeated graph target and one disjoint elliptic pencil
        # per line. They have different generic multiplicities on the graph.
        repeated = N
        elliptic = N
        b[2] += (-2 + simple(s, 4, 1, 2)) * C + 2 * 2 * U + repeated + elliptic
    else:
        raise ValueError((k, d, i))
    return b


def pencil_checks(k, r, d, C, T):
    """Finite comparisons for the degree-eight or degree-five calculation."""
    if (k, d) not in ((5, 8), (3, 5)):
        raise ValueError((k, d))
    s = m(k, 1)
    target = P(k, d) - 2
    # The nonconstant-functions alternative, and the support of a
    # section of the canonical sheaf with two linear twists removed.
    if (
        s + (6 if k == 5 else 4) <= 2 * d - target
        or [x for x in range(1, d) if P(k, x) >= x] != [k]
        or target >= d
    ):
        raise ArithmeticError("Pencil subcurve bound")
    for x in range(1, d):
        if P(k, x) + P(k, d - x) >= target and (k != 3 or k not in (x, d - x)):
            raise ArithmeticError("Split with nonconstant functions")
    # Cost-two primitive CM vanishing. A nonvanishing H^1 leads to
    # a low-degree ideal by the linear relations counted here.
    a = d - k
    n = int(primitive_bound(k, d)) - 2 + 1
    rel = (s - 1) * n - int(primitive_bound(k, d + k)) + 2
    if (a, n, rel) not in ((3, 4, 5), (2, 3, 2)) or rel <= comb(n - 1, 2):
        raise ArithmeticError("Primitive relations")
    U = support(k, r, d)
    # Twisted cubic or conic. One mark with a unique supporting hyperplane.
    h1 = s - 2 + U - 2
    first_family = 2 * s - (5 if k == 5 else 4) - 1
    if first_family + U - 3 != h1:
        raise ArithmeticError("Rational smoothing dimension")
    # Residual elliptic curve. Two marks, with a pencil of hyperplanes.
    h0 = 1 + (s - 1) + (U - 1)
    elliptic_family = 2 * s - (5 if k == 5 else 4)
    if elliptic_family + U - 3 != h0 - 2:
        raise ArithmeticError("Elliptic smoothing dimension")
    if k == 5:
        return (2 + 3) * T - 6 * lines(k) * C
    N = lines(k)
    return -(2 + 2) * C + 2 * N * (N - 1) + N + N


def quintic_seven(r, values, C, T):
    """Count the first charge-seven correction by isolated residual type."""
    N = lines(5)
    V = support(5, r, 7)
    e = MODELS[5][2]
    if r < 3 or P(5, 7) != 6 or max(P(5, x) + P(5, 7 - x) for x in range(1, 7)) >= 5:
        raise ArithmeticError("Quintic short pencil bound")
    # Conic marks and rational relation. The closure has the one extra
    # dimension needed in the one-reverse-arrow calculation.
    n0 = 1 + 3 + V - 1
    if n0 != (2 * 5 - 4 - 1) + (V - 2):
        raise ArithmeticError("Conic mark smoothing dimension")
    conic = -3 * (-e - 2) + 2 * 2 + 2
    different = -((3**2 - 1) + 4)
    repeated = -3
    result = conic * C + different * comb(N, 2) + repeated * N - 3 * T
    if values[1] != result:
        raise ArithmeticError("Degree seven residual comparison")
    if len(values) > 2:
        # Plane choices through L times the mark on L, twice, then
        # one plane through L and each point off L.
        if (e - 2) + 3 * 2 * 2 != e + 10 or V + 2 != 5 + V - 3:
            raise ArithmeticError("Repeated line mark dimension")
        if second_quintic(e, N, C, comb(N, 2)) != (
            (4 * e + 15) * C + (-4 * e - 36) * comb(N, 2) - (e + 18) * N
        ):
            raise ArithmeticError("Second degree-seven residual comparison")


def seven_boundary(r, C):
    """Check the three residual types at the second loss in degree seven."""
    if r < 3 or r > 10:
        raise ValueError(r)
    e = MODELS[5][2]
    N = lines(5)
    V = support(5, r, 7)
    if [x for x in range(1, 7) if P(5, x) + P(5, 7 - x) >= 4] != [1, 2, 5, 6]:
        raise ArithmeticError("Degree-seven split")
    if [x for x in range(1, 8) if P(5, x) >= x] != [5]:
        raise ArithmeticError("Dualizing section")
    if 2 * 7 - 4 != m(5, 1) + 5 or any(2 * P(5, x) >= r * x for x in range(1, 8)):
        raise ArithmeticError("Degree-seven quadratic cut or high section")
    # Ground conic chart, linear pencil, quadratic pencil.
    base = 1 + 3 + V - 1
    if base != 5 + V - 2 or base != 6 + V - 3 or base != 1 + 2 + (3 - 2) + (V - 3) + 2:
        raise ArithmeticError("Conic smoothing dimension")
    # Blowup and disjoint mixed family, repeated line with one mark and ribbon.
    if 4 + V - 2 != 5 + V - 3 or 2 + V - 2 + 2 != 5 + V - 3:
        raise ArithmeticError("Line smoothing dimension")
    # Count the ground deficiency and both moving conic families.
    root = 6
    incidence = e + (2 - root) + root
    one = 2 * (incidence - 4) + 4 - root
    two = 2 * 3 * 2
    pencil = 2 * (e - 2 + root) + 2
    along = 2 + (2 - root)
    simple = one + two + pencil + along + (3 - 2)
    # Integrate the two-point plane choices by position relative to the span.
    S = pair_surface(5)
    pencil = 4 * (e - S) + 6 * (S - 4) + 8 * 4
    pair = -(pencil + 2 * 2 * (4 + 2) + 2 * 2) + 2 * S
    # Plane choices on and off the repeated graph, then the smooth ribbon family.
    repeat = -(e - 2 + 2 * 3 * 2)
    ribbon = -(2 * 2 * 2 - 3 * 2 + 3 * 4) + 3 * 2
    total = simple * C + pair * comb(N, 2) + (repeat + ribbon) * N
    if total != second_quintic(e, N, C, comb(N, 2)):
        raise ArithmeticError("Independent degree-seven integral")
    return total


def complementary_pencil(k, C, T=0):
    """Two generated sections in rank three. Separate full, proper and high
    directions and check their sum against the complementary curve factor.
    """
    if k not in (5, 3):
        raise ValueError(k)
    a = 3 if k == 5 else 2
    s = m(k, 1)
    r = 3
    d = 2 * k - a
    D = k + a
    V, W = support(k, r, d), support(k, r, D) - 2
    L = s + P(k, d) - d
    delta = Fraction(D, r) - Fraction(k, 2)
    if 2 * delta != Fraction(1, 3) or W - m(k, 2) - primitive_bound(k, D - 2 * k) != -2:
        raise ArithmeticError("Proper zero saturation")
    if any(2 * P(k, t) >= r * t for t in range(1, d + 1)):
        raise ArithmeticError("Ordinary embedding")
    if -Fraction(k, 2) - a >= -Fraction(k * r, 2) + Fraction(d, r):
        raise ArithmeticError("Primitive kernel slope")
    # Two-section kernel M. After a linear relation its quotient
    # K has W independent quadratic sections.
    if W != 2 * m(k, 2) - (2 * a + 2) - s or W != L + m(k, 2) - 2:
        raise ArithmeticError("Quadratic section count")
    n = 2 * s - (a + 2)
    for length in (1, 2):
        cost = 2 - length
        ground = (length - 1) + (L - cost - 1)
        singular = ground + length + (V - cost - (length - 1) - 2 * length - 1)
        dim = n - cost + W - 1
        if singular + 1 != dim or L - cost + m(k, 2) - length != W:
            raise ArithmeticError("Generated pencil smoothing")
    N = lines(k)
    rational = T if k == 5 else C
    # A rational residual, one deficient point. Its spanning hyperplane
    # is unique. The two proper directions are projective sections.
    regular = (n - 2) * W
    proper = 2 * (m(k, 2) - 1)
    high = 2 * (L - 1)
    total = sign(n - 1 + W - 1) * (regular + proper + high) * rational
    if k == 5:
        # Distinct line and conic. The elliptic Picard family has Euler zero.
        total += sign(2 + 1 + W - 1) * (s - 2) * (s - 3) * N * C * W
    else:
        # Ordinary and extra relations at the special elliptic bundle.
        # The proper strata cancel after the local sign calculation.
        open_picard = -2 * 2 * (m(k, 2) - 2)
        special_proper = 2 * 2 * (m(k, 2) - 2)
        elliptic = open_picard + special_proper + W
        split = 4 * comb(N, 2) * W
        repeated = N * W
        total += sign(W - 1) * (elliptic * N + split + repeated)
    if total != sign(W - 1) * W * pencil_checks(k, r, D, C, T):
        raise ArithmeticError("Two-orientation pencil count")
    return total
