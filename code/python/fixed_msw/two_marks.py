"""Two marks on an isolated primitive line bundle at a fixed polynomial.

Check the local arithmetic without assigning any particular values to the
primitive one- and two-point weights. See TWO.md for the analytic argument.
"""

from collections import Counter
from itertools import permutations, product
from math import comb

from bounds import lift_bound, minimal_gap, one_mark_test
from geometry import P, m, support


def trace_polynomial():
    """Compare tr X[Y,Z] with det(P-Q,b,c) in twelve variables."""
    trace = Counter()
    det = Counter()

    def entry(axis, i, j):
        return 4 * axis + 2 * i + j

    for i, j, h in product(range(2), repeat=3):
        for a, b, sign in ((1, 2, 1), (2, 1, -1)):
            key = tuple(sorted((entry(0, i, j), entry(a, j, h), entry(b, h, i))))
            trace[key] += sign
    for i, j, h in permutations(range(3)):
        for t in (0, 1):
            key = tuple(sorted((entry(i, t, t), entry(j, 0, 1), entry(h, 1, 0))))
            det[key] += (-1) ** (t + (j - i) % 3 - 1)
    if trace != det:
        raise ArithmeticError("Two-by-two trace identity")
    return sum(bool(v) for v in trace.values())


def incidence(low, U):
    """Check all ordinary multiplicities and the singular corrections."""
    n = 0

    def equal(a, b):
        nonlocal n
        if a != b:
            raise ArithmeticError("Two-point incidence", low, U, a, b)
        n += 1

    # Distinct points. For each of the s positions on S choose whether
    # the generator from the unit vanishes. The other 2-s marks are free.
    for s in range(3):
        total = 0
        for v in range(s + 1):
            z = s - v
            total += comb(s, v) * ((low - v) * (U - 2 + s - z) - z * (low - v - 1))
        equal(total, (U - 2) * (low + s * (low - 1) + comb(s, 2) * (low - 2)))
    # Prescribe one active primitive point. The second point is on S.
    other = (low - 2) * (U - 1) + (U - 2) + (low - 2) * (U - 3)
    equal(other, (U - 2) * (2 * low - 3))
    # Curvilinear marks, summed over unit, nilpotent and zero unit images.
    unit = low * (U - 4) + 3
    equal(unit + 1 + (low - 2) * U, (U - 2) * (2 * low - 2))
    equal((U - 2) + (low - 1) * (U - 3) + low - 1, low * (U - 2))
    # The expressions are affine in the intrinsic weights of both lengths
    # and in the deleted auxiliary value. Test them independently.
    for first, second, aux in product(range(2), repeat=3):
        pure = (low - 2) * ((U - 2) * second + 1 + aux)
        mixed = (low - 1) * first - (low - 2) * aux
        equal(unit + mixed + pure, (U - 2) * (low + (low - 2) * second) + (low - 1) * (first - 1))
        # On the projective common exceptional fibre the three negative
        # directions have weight one. Integrate first over nonzero c.
        together = 3 + 3 * first
        projective = together - 3 * first
        split = (low - 1) * ((U - 5) * first + projective)
        equal(3 * (low - 1) * (first - 1) + split, (low - 1) * (U - 2) * first)
    return n


def quartic_cost_two():
    """Dimensions for acyclic degree-two modules on a quintic section."""
    counts = []
    for b in (0, 1):
        maps = 2 * b * 4 + 2 * 3 * 10 + (1 + b) * 3 * 4
        source = b * b + 9 + 12 * b
        target = 4 + (1 + b) ** 2 + 8 * (1 + b)
        homotopy = b * (1 + b)
        counts.append(maps - source - target + 1 + homotopy)
    if counts != [51, 49] or counts[0] + 4 != comb(8, 3) - 1:
        raise ArithmeticError("Quintic determinantal dimensions")
    return counts


def conic_four(r, d):
    """Check evaluation, resolution dimensions and both marked calculations."""
    if (r, d) != (10, 23):
        raise ValueError((r, d))
    k = 5
    D = k * r - d
    # Evaluating the high bundle one twist earlier supplies its first jet
    # by multiplication with ordinary linear forms at a singular point.
    if min(minimal_gap(k, x) for x in (d, D)) <= 4 or not lift_bound(k, D - 2 * k, 3):
        raise ArithmeticError("Genus or first-jet condition")
    if not one_mark_test(k, r, d, 4) or not quartic_cost_two():
        raise ArithmeticError("Cost-three primitive comparison")
    low = m(k, 1) + P(k, d) - d - 2
    U = support(k, r, d) - 2
    high = m(k, 1) + P(k, D) - D - 2
    if U != high + m(k, r - 1) or high < 4 or trace_polynomial() != 12:
        raise ArithmeticError("Two-mark trace parameters")
    return incidence(low, U)
