"""Test for a unique quadric with residual at most one. See QUADRIC_LINE.md."""

from functools import cache
from math import floor

from common import F, name
from incidence import P
from lift import m, primitive_bound, tail
from minimal_surface import avoid, sections
from near_quadric import exclude
from quadric_frames import top
from surface_flags import reverse


def slice_quintic(d):
    """Upper bound on h0 on a smooth plane quintic in the degrees used."""
    if d < 0:
        return 0
    if d <= 3:
        return 1
    assert d >= 7
    return d - 5 + slice_quintic(10 - d)


def quartic(k, n, v, b, log):
    """Remove positive gains before bounding the total number of sections."""
    if (k, n) not in {(3, 22), (5, 36), (5, 37), (5, 38), (5, 40), (5, 41)}:
        return b, False
    g = n - 4 * k
    # Full image of a section of D(-1).
    residual = max(
        [avoid(k, g, j, 0) for j in [3, 4]] + [4 * g - m(k, 4) + tail(k, g, 5, g)]
    )
    if v - 10 * k - g <= residual:
        return b, False
    # At twist -2 a full image would leave degree zero or one, and
    # a proper image is forbidden by the slope bound.
    assert n - 8 * k <= 1 and n - 8 * k < 2 * k
    minimum = m(k, 4) + v - 5 * n + 10 * k
    survives = False
    for s in (1, 2, 3):
        high = floor(s * (F(g, 4) - F(k * (4 - s), 2)))
        if high < 0:
            continue
        if s < 3:
            assert s == 2 and high <= 1
            survives = True
            log.append(
                (name(k), n, P(k, n) - v, s, high, "", "", "", "", "section_limit")
            )
            continue
        for x in range(high + 1):
            d = g - 3 * k - x
            A = m(k, s) + P(k, x) - s * x
            required = minimum - A
            bound = primitive_bound(k, d)
            cost = m(k, 1) - 2 * x if x <= 1 else 0
            chi = required + 2 * d + k
            cap = sections(k, 1, d + k)
            if k == 5 and d in (2, 3):
                cap = min(cap, sum(slice_quintic(d + t * k) for t in range(3)))
            if required > bound:
                why = "energy"
            elif chi + cost > cap:
                why = "sections"
            elif x <= 1:
                survives = True
                why = "section_limit"
            else:
                return min(b, 2), False
            log.append(
                (name(k), n, P(k, n) - v, s, x, required, bound, chi + cost, cap, why)
            )
    return (2, True) if survives else (1, False)


@cache
def test(k, n, i):
    v = P(k, n) - i
    e = (n - k - 1) // 2
    f = P(k, n) - top(k, n)
    limit = (n - 2 * k - 1) // 2
    assert n >= 6 * k and n - 2 > 4 * k and k + 2 <= e and 2 * e < n - k
    # The separate rank-two presentation must also allow no x >= 2.
    cost = lambda x: P(k, n) - top(k, n - x) - P(k, x) - 2 * x
    if i < cost(1) or any(cost(x) <= i for x in range(2, limit + 1)):
        return False, "residual", (), (), ()
    if 10 * n - m(k, 10) + tail(k, n, 11, n) >= v:
        return False, "Hilbert", (), (), ()
    if not all(reverse(k, n, l, e, ideal=True) for l in range(f)):
        return False, "reverse", (), (), ()
    details, profiles, log = [], [], []

    def improved(k, n, v, b):
        return quartic(k, n, v, b, log)

    for a in range(3, 11):
        if not exclude(
            n, v, a, details, profiles, k=k, e=e, through=1, quartic=improved
        ):
            return False, "equation_" + str(a), details, profiles, log
    return True, "pass", details, profiles, log
