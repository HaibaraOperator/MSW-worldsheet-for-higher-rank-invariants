"""Loss two on a residual quadric, flag R.

Separate the exceptional marked evaluations from contributions off the
hyperplane. Assumptions about their common strata are in CALCULATION.md.
"""

from math import comb

from geometry import MODELS, lines, m, sign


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
