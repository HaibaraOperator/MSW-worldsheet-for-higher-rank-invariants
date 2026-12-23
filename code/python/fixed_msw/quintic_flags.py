"""Boundary curves on X5 with a line and a maximal degree-(d-1) member.

Use only fixed-polynomial tests. See QUINTIC_FLAGS.md for the geometry.
"""

from fractions import Fraction as Q
from math import ceil

from bounds import check_maps, lift_bound, one_mark_test, section_gap, tail
from geometry import P, conics, curve_family, lines, m, sign, start, support
from projection import profiles
from two_marks import incidence, quartic_cost_two, trace_polynomial


def tests(d, i):
    """Possible hyperplane cohomology failures and minimal equations."""
    k = 5

    def eta(x):
        return start(k, 1, x % k)

    t = d - k
    E = eta(t) + i
    u = min(d % (2 * k), -d % (2 * k))
    if E + Q(k, 4) - Q(t * t, 4 * k) >= start(k, 2, u):
        raise ArithmeticError("Semistable lift")
    split = [
        (x, eta(x) + eta(t - x) + Q(x * (t - x), k) - eta(t)) for x in range(1, ceil(Q(t, 2)))
    ]
    if [(x, c) for x, c in split if c <= i] != [(1, i)]:
        raise ArithmeticError("Primitive split")
    target = P(k, d) - i
    if target != P(k, d - 1):
        raise ArithmeticError("Not the first residual line")
    rest = []
    for a in range(2, 6):
        hilbert = (a - 1) * d - m(k, a - 1) + tail(k, d, a, d)
        if hilbert < target:
            continue
        u = min(d % (k * a), -d % (k * a))
        ceiling = Q(a * d, 2) + Q(d * d, 2 * k * a) - target
        if ceiling >= 0:
            if (d, a, u, ceiling) != (18, 3, 3, Q(14, 5)):
                raise ArithmeticError("Unresolved minimal equation")
            # An equal-slope split is too costly. No section in the
            # negative orientation. In the positive one it must be full.
            if Q(k * a * (a - 1), 8) <= ceiling or profiles(k, a, u, ceiling):
                raise ArithmeticError("Cubic projection")
            if Q(u, a) >= Q(k, 2) or start(k, a, u) <= ceiling:
                raise ArithmeticError("Cubic section")
        for b in range(1, a):
            v = a - b
            for x in range(1, ceil(Q(b * d, a) - Q(k * b * v, 2))):
                top = P(k, x) + v * x + P(k, d - x)
                if b > 1:
                    top -= section_gap(k, x)
                if v > 1:
                    top -= section_gap(k, d - x)
                if top >= target:
                    rest.append((a, b, x, top))
    if rest != [(2, 1, 1, target)] or 5 * d - m(k, 5) + tail(k, d, 6, d) >= target:
        raise ArithmeticError("Minimal split")


def conic_and_line(r):
    """One ordered residual line per maximal conic flag through its cut."""
    k, d, i = 5, 18, 4
    tests(d, i)
    D = k * r - d
    if r not in (9, 10) or check_maps(k, r, d, i) or section_gap(k, D) <= i:
        raise ArithmeticError("Degree eighteen map")
    if not one_mark_test(k, r, d, i, low_evaluation=True) or not lift_bound(k, D - 2 * k, 3):
        raise ArithmeticError("High first jet or cost-three comparison")
    low = m(k, 1) + P(k, d) - d - 2
    U = support(k, r, d) - 2
    if not quartic_cost_two() or trace_polynomial() != 12 or incidence(low, U) != 22:
        raise ArithmeticError("Cost-two incidence")
    if min(D, d) <= 2 * k or any(2 * P(k, x) >= r * x for x in range(1, d + 1)):
        raise ArithmeticError("Section uniqueness")
    base, dim = curve_family(k, d - 1)
    rank = m(k, 1) + P(k, d - 1) - (d - 1)
    # The conic spans a plane. Require the divisor on the chosen
    # hyperplane through it to contain the unique cut with the line.
    hyperplanes = m(k, 1) - 3
    if (base, dim) != (conics() * hyperplanes * rank, hyperplanes + rank - 2):
        raise ArithmeticError("Maximal conic flag")
    return sign(dim - 1) * lines(k) * conics() * hyperplanes * (rank - 1)


def net_rank():
    """Common factor test on the three quadrics, reduced modulo H.

    The rows are coefficient equations for x_i v_j - x_j v_i.
    A surviving triple of quadrics must be a linear multiple of x.
    """
    from itertools import combinations, combinations_with_replacement

    src = list(combinations_with_replacement(range(4), 2))
    mat = {}
    for a, b in combinations(range(3), 2):
        for j, t in enumerate(src):
            for x, y, c in [(a, b, 1), (b, a, -1)]:
                key = a, b, tuple(sorted((x,) + t))
                mat.setdefault(key, [0] * (3 * len(src)))[y * len(src) + j] += c
    pivots = {}
    for row in mat.values():
        while any(row):
            j = next(a for a, t in enumerate(row) if t)
            if j not in pivots:
                pivots[j] = [Q(a, row[j]) for a in row]
                break
            row = [x - row[j] * y for x, y in zip(row, pivots[j])]
    return len(pivots), 3 * len(src) - len(pivots)
