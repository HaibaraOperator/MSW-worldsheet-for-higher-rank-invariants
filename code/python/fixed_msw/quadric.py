"""Loss two on a residual quadric, flags R and J.

Separate the exceptional marked evaluations from contributions off the
hyperplane. Assumptions about their common strata are in CALCULATION.md.
"""

from fractions import Fraction as Q
from math import ceil, comb

from bounds import tail
from geometry import MODELS, P, lines, m, sign, start, support
from projection import profiles


def graph(k):
    """Degree 2k+1, per graph. The Euler counts are signed only at the end."""
    s = m(k, 1)
    b = m(k, 2) - s
    h, z = b - 1, s - 2
    e = MODELS[k][2]
    Y = {5: 2, 3: -2, 2: 0}[k]
    J = {5: 2, 3: 4, 2: 4}[k]
    planes = (z - 1) * e + Y
    M = planes + J
    low = 2 * M + (2 * z - J) + 2 * z
    if k == 2:
        low += z  # vertical cyclic quotients off the projected graph

    # Integrate points on the (1,2) intersection and then the extra
    # canonical generators along its residual graph.
    base = 0 if k == 2 else 2
    ci = (b - 2) * (s - 1) * e + (s - 1) * base - 2 * planes
    extra = 2 * h + 2 * (s - 1) * (h - 2) - 2 * z - J
    if k == 2:
        extra += 4 * (s - 1)  # drop in normal rank at the four branch points

    disjoint = 2
    skew = 2 if k == 2 else 0
    total = low + ci + extra + disjoint + skew
    reduced = (s - 1) * (b - 2) * e + 2 * s * (b - 1) + (10 if k == 2 else 0)
    if total != reduced:
        raise ArithmeticError("Residual graph sum")
    return sign(s + b) * total


def conic(C):
    """Quintic, degree twelve. The coincident and distinct lines are separate."""
    N, s = lines(5), m(5, 1)
    b = m(5, 2) - s
    conic_flags = s * (b - 2) - (s - 3) * 3
    conic_marks = (s - 3) * 3
    different = 2 * ((s - 2) * (b - 1) - 2) + 4
    coincident = (s - 2) * (b - 1) - 3 + 3
    total = -(conic_flags + conic_marks) * C + different * comb(N, 2) + coincident * N
    if total != 27 * N * N - 40 * C:
        raise ArithmeticError("Residual conic sum")
    return total


def quintic_twelve(r, C):
    """Independent checks on the quadric, the two smoothing dimensions and the ribbon."""
    k, d = 5, 12
    if r < 5 or 2 * d > r * k:
        raise ValueError(r)
    s, b = m(k, 1), m(k, 2) - m(k, 1)
    target = P(k, d) - 2
    if (
        max((a - 1) * d - m(k, a - 1) + tail(k, d, a, d) for a in range(3, 7)) >= target
        or max(P(k, x) + P(k, d - x) for x in range(1, d)) >= target
    ):
        raise ArithmeticError("Degree twelve quadric not forced")
    if d + Q(d * d, 4 * k) - start(k, 2, 2) != target or profiles(k, 2, 2, start(k, 2, 2)):
        raise ArithmeticError("Ground conic on a quadric")
    splits = [
        (x, P(k, x) + x + P(k, d - x))
        for x in range(1, ceil(Q(d - k, 2)))
        if P(k, x) + x + P(k, d - x) >= target
    ]
    if splits != [(1, target), (2, target)]:
        raise ArithmeticError("Degree twelve residual split")

    # Planar marked hulls and generated off-plane limits.
    V = support(k, r, d)
    low = s + P(k, d) - d
    conic_chart = (s - 3 - 1) + (low - 1) + V - 1
    pair_chart = low - 2 + V - 2
    opened_conic = (s - 1) + (b - 2 - 1) + V - 3
    opened_line = (s - 2 - 1) + (b - 1 - 1) + V - 3
    if conic_chart - 2 != opened_conic or pair_chart != opened_line:
        raise ArithmeticError("Degree twelve marked smoothing dimensions")

    # The coincident target has two extension parameters. Three ordinary
    # restrictions fix the quadric, including when the hyperplane contains
    # the ribbon. The latter three boundary points restore one each.
    N = lines(k)
    width = b + 2 - 3
    if width != low - 2 or (s - 2 - 1) + (width - 1) != b:
        raise ArithmeticError("Repeated line incidence")
    return (
        sign(opened_line - (V - 1)) * (s - 2) * width * N * N
        + sign(opened_conic - (V - 1)) * s * (b - 2) * C
    )
