"""The two low marks in degree k+1, independently of the opposite row.

All counts are on the given fixed-charge loci. 'graph' here refers to a
degree-one curve over a line of the ordinary projection.
"""

from bounds import gap
from geometry import MODELS, P, lines, m, support


def contact_check():
    """Check the change of variables leaving just one missed value."""
    from itertools import product

    # The leading equations for a quotient with one first-order value.
    # This tests the completed product identity on an interpolation grid.
    for a, b, c, d in product(range(-1, 2), repeat=4):
        # a is the constant coefficient of a generator normalized to a+t,
        # b,c are the other two coefficients and d is t^2. Eliminate U_0.
        for f, g, h in ((1, 0, 0), (0, 1, 0), (0, 0, 1)):
            u = -a * h - b * g - c * f
            if a * u + b * f + d * (h + c * g) != (b - a * c) * (f - a * g) + (d - a * a) * (
                h + c * g
            ):
                raise ArithmeticError("Curvilinear chart")


def tangent_cones(bound=5):
    """Independent finite checks on the two ideals used to reduce the potential.

    Form the relation matrices of all homogeneous multiples of the displayed
    quadrics. Compare the exact dimensions with the two parametrizations.
    The argument for arbitrary order is separate, in CALCULATION.md.
    """
    from fractions import Fraction
    from itertools import combinations, combinations_with_replacement
    from math import comb

    def codim(n, eq, d):
        pivots = {}
        for monomial in combinations_with_replacement(range(n), d - 2):
            for eqn in eq:
                row = {tuple(sorted((a, b) + monomial)): Fraction(t) for t, a, b in eqn if t}
                while row:
                    i = max(row)
                    c = row[i]
                    if i not in pivots:
                        pivots[i] = {j: x / c for j, x in row.items()}
                        break
                    for j, x in pivots[i].items():
                        val = row.get(j, 0) - c * x
                        if val:
                            row[j] = val
                        else:
                            row.pop(j, None)
        return comb(d + n - 1, d) - len(pivots)

    def minors(n):
        return [((1, i, n + j), (-1, j, n + i)) for i, j in combinations(range(n), 2)]

    tests = 0
    for d in range(2, bound + 1):
        for a in (0, 1):
            eq = minors(4) + [
                ((1, i, j), (-a, 4 + i, 4 + j))
                for i, j in combinations_with_replacement(range(4), 2)
            ]
            eq += [((1, 4, 5), (1, 6, 7)), ((1, 0, 5), (1, 1, 4), (1, 2, 7), (1, 3, 6))]
            if codim(8, eq, d) != 2 * (d + 1) ** 2:
                raise ArithmeticError("Repeated-point ideal", a, d)
            tests += 1
        # The repeated line in quintic degree seven has the full 2 by 3
        # minor ideal after restricting to the smoothed component.
        if codim(6, minors(3), d) != (d + 1) * comb(d + 2, 2):
            raise ArithmeticError("Repeated line ideal", d)
        tests += 1
        eq = minors(3) + [tuple((1, j + i, 6 + i) for i in range(3)) for j in (0, 3)]
        expect = sum(
            (p + 1) * (comb(p + 2, 2) * comb(d - p + 2, 2) - comb(p + 1, 2) * comb(d - p + 1, 2))
            for p in range(d + 1)
        )
        if codim(9, eq, d) != expect:
            raise ArithmeticError("Split ideal", d)
        tests += 1
        # The double-cover equation is p^T M x with M a 2 by 3 matrix.
        # Its singular scheme is the union of a complete intersection
        # and a two-by-four rank-one locus over a two-by-three one.
        eq = [tuple((1, 3 * i + j, 6 + j) for j in range(3)) for i in range(2)]
        eq += [((1, j, 9), (1, 3 + j, 10)) for j in range(3)]
        eq += [((1, i, j),) for i in (9, 10) for j in range(6, 9)]
        ci = comb(d + 8, 8) - 2 * comb(d + 6, 8) + comb(d + 4, 8)
        expect = ci + (d + 1) * (comb(d + 3, 3) - comb(d + 2, 2))
        if codim(11, eq, d) != expect:
            raise ArithmeticError("Vertical incidence ideal", d)
        tests += 1
    return tests


def joined(k, r):
    """Signed excess in B_2, including the locus of one extra mark."""
    d = k + 1
    if r < {5: 3, 3: 3, 2: 6}[k] or r > 10:
        raise ValueError((k, r))
    s, e, w = m(k, 1), MODELS[k][2], MODELS[k][3]
    z = s - 2
    V = support(k, r, d)
    target = P(k, d) - 2
    cut = {5: 5, 3: 4, 2: 3}[k]
    if s + cut <= 2 * d - target or [x for x in range(1, d + 1) if P(k, x) >= x] != [k]:
        raise ArithmeticError("Forced pencil")
    if gap(k, k) <= 2 or any(
        min(x, d - x) != 1 and P(k, x) + P(k, d - x) >= target for x in range(1, d)
    ):
        raise ArithmeticError("Split without a maximal pencil")
    if r - 1 < w or any(2 * P(k, x) >= r * x for x in range(1, d + 1)):
        raise ArithmeticError("Support or evaluation")
    # Smooth CM loci at losses zero, one, two, including their supports.
    base = z - 1 + (s - 2) + V - 1
    moved = 2 * z + V - 2
    doubled = 2 * (z - 2) + 5 + V - 3
    if base != moved or base != doubled:
        raise ArithmeticError("Smoothing dimension")
    for n in (1, 2):
        singular = n + (z - 1) + (s - 2 - n) + (V - 1 - n)
        if singular + n != base:
            raise ArithmeticError("Graph divisor dimension")
    contact_check()
    # Integrated Euler of hyperplanes through the fixed graph and a point.
    # Inverse image of the projected line in the linear system.
    contacts = 0 if k == 5 else 4
    fixed = 2 + {5: 0, 3: 0, 2: 2}[k] - contacts
    singular = 2 if k == 5 else contacts
    unit = (z - 1) * e + fixed + singular - 2 * z
    # One value of the unit, two canonical values, two vertical values.
    one = 2 * unit + 2 * z - singular
    zero = 2 * 3 * z
    if k == 5:
        vertical = 0
    elif k == 3:
        vertical = (e - fixed) + (2 - contacts) * z + contacts
    else:
        vertical = 4 - 2
    # A disjoint pencil through the extra point or a point on the graph.
    off = (e - fixed) + 2
    return -lines(k) * (one + zero + vertical + off)


def quadric_joined(k, r):
    """Charge 2k+1 on X5 and X6. Here the low equation is quadratic."""
    from fractions import Fraction
    from math import ceil

    from bounds import section_gap, tail
    from geometry import sign, start
    from projection import profiles

    if k not in (5, 3) or r < 5 or r > 10:
        raise ValueError((k, r))
    d = 2 * k + 1
    s, e = m(k, 1), MODELS[k][2]
    b, z = m(k, 2) - s, s - 2
    V = support(k, r, d)
    target = P(k, d) - 2
    splits = [x for x in range(1, d) if P(k, x) + P(k, d - x) >= target]
    if (
        splits != [1, d - 1]
        or P(k, 2 * k) + P(k, 1) != target
        or 2 * d - m(k, 2) + tail(k, d, 3, d) >= target
        or section_gap(k, 2 * k) <= 1
    ):
        raise ArithmeticError("Quadric and pencil test")
    if profiles(k, 2, 1, start(k, 2, 1) + 1) or gap(k, 1) <= 1:
        raise ArithmeticError("Rank-two CM residual")
    if [
        (x, P(k, x) + x + P(k, d - x) - target)
        for x in range(1, ceil(Fraction(d - k, 2)))
        if P(k, x) + x + P(k, d - x) >= target
    ] != [(1, 1)]:
        raise ArithmeticError("Quadric residual split")
    if r - 1 < MODELS[k][3] or any(2 * P(k, x) >= r * x for x in range(1, d + 1)):
        raise ArithmeticError("Support or evaluation")
    base = z - 1 + (b - 1) + V - 1
    if base != s + b - 3 + V - 2 or base != s + b - 2 + V - 3:
        raise ArithmeticError("Dimension of moving quadrics")
    if any(n + (z - 1) + (b - 1 - n) + (V - 1 - n) + n != base for n in (1, 2)):
        raise ArithmeticError("Quadratic graph contacts")
    # Integrate the incidence on a quadric through a graph, before removing
    # multiples of the linear generator. The removed base-point choices
    # cancel the corresponding ground point evaluations.
    total = (b - 2) * (s - 1) * e + 2 * (s - 1)
    total += 2 * (b - 1) + 2 * (s - 1) * (b - 3)
    total += 2 * z + 2  # surviving canonical values and the disjoint locus
    return sign(base - (V - 1)) * lines(k) * total
