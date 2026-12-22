"""Checks for a single lost evaluation along a rigid line.

This test is for the low graph only. It is called after the section
test and the separate complementary evaluation have both passed.
"""

from fractions import Fraction as Q
from math import ceil

from bounds import lift_bound, tail
from geometry import P, lines, m, sign, start, support
from projection import profiles


def first_graph(k, r, d):
    a, rem = divmod(d, k)
    if rem != 1 or a not in (1, 2) or d > k * r // 2:
        raise ValueError((k, r, d))
    s = m(k, 1)
    z = s - 2
    low = s + P(k, d) - d
    U = support(k, r, d)
    target = P(k, d) - 1
    if not lift_bound(k, d - k, 1) or 2 * P(k, d) >= r * d:
        raise ArithmeticError("Low section")
    if a == 1:
        if s + s - 1 <= 2 * d - target or [x for x in range(1, d + 1) if P(k, x) >= x] != [k]:
            raise ArithmeticError("Pencil existence")
        for x in range(1, d):
            if P(k, x) + P(k, d - x) >= target and min(x, d - x) != 1:
                raise ArithmeticError("Additional split")
        # Independent restrictions to the line. Containment gives a
        # projective linear group with Euler number zero.
        dim = 2 * z
        open_euler = 1
    else:
        if 2 * d - m(k, 2) + tail(k, d, 3, d) >= target:
            raise ArithmeticError("Cubic competitor")
        if Q(d) + Q(d * d, 4 * k) - start(k, 2, 1) != target or profiles(k, 2, 1, start(k, 2, 1)):
            raise ArithmeticError("Ground ideal on a quadric")
        splits = [x for x in range(1, ceil(Q(d - k, 2))) if P(k, x) + x + P(k, d - x) >= target]
        if splits != [1]:
            raise ArithmeticError("Quadric split")
        # Quadrics through the line, modulo its ideal times H.
        width = m(k, 2) - 3 - z
        dim = s + width - 2
        open_euler = s * width - 2 * z
    # Family of singular incidences and the smoothing branch.
    hull = (z - 1) + (low - 1) + (U - 1)
    base = 1 + (z - 1) + (low - 2) + (U - 2)
    if base != hull - 1 or dim + U - 2 != base + 1:
        raise ArithmeticError("Dimension comparison")
    marked = sign(hull - (U - 1)) * 2 * z
    extra = sign(dim + U - 2 - (U - 1)) * open_euler
    return lines(k) * (marked + extra)
