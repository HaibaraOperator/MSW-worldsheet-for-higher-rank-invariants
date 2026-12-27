"""Section and non-splitting checks on rank-two auxiliary equalities. See TWIST_SECTIONS.md."""

from functools import cache
from math import ceil, floor

# isort: off
from common import F
from incidence import P
from geometry import m
from lift import first, tail
from bounds import refined_ch2
from minimal_surface import avoid


@cache
def extensions(k, rank, degree, slope):
    """Maximum H ch_2 for positive integral HN degrees with bounded slopes."""
    if not degree:
        return 0 if not rank else None
    caps = []
    for j in range(1, degree + 1):
        for b in range(
            max(ceil(F(j, 1) / slope), 2 if slope == 1 and j == 1 else 1), rank + 1
        ):
            e = extensions(k, rank - b, degree - j, slope)
            if e is not None:
                caps.append(k * refined_ch2(k, b, j) + e)
    return max(caps, default=None)


def unstable(k, l, D, n, u, q):
    """Keep every honest unstable line filtration, even at a tied ceiling."""
    for b in range(l // 2 + 1, ceil(u)):
        if (u - b) ** 2 <= q:
            continue
        a = l - b
        pair = F(k, 2) * (a * a + b * b) - D
        assert pair.denominator == 1
        for y in range(int(pair) + 1):
            if F(k * b * b, 2) - y <= k * u * b - n:
                continue
            x = int(pair) - y
            yield P(k, x) + P(k, y) + a * x + b * y - m(k, a) - m(k, b)


def extra(k, n, M, u, q, row):
    l, m0, j, w, D, H, y, method, z, A, T, B, total = row
    if (j, w, H, y, T) != (0, 0, 0, 0, 0) or l != m0 or l not in (4, 5) or total != M:
        return None
    if (l, method) not in ((4, "even"), (5, "odd")):
        return None
    assert B == m(k, l)
    c = l % 2
    assert D == F(k, 2) * ((l // 2) ** 2 + ((l + 1) // 2) ** 2) - z
    other = max(unstable(k, l, D, n, u, q), default="")
    if other != "" and other >= A:
        return None
    # E=A(2) or A(3), c1(E)=c and H c2(E)=z.
    d = (l + 1) // 2
    chi = A + m(k, d) + m(k, l // 2) - d * z + c * m(k, 1)
    if c and chi <= m(k, 1) + P(k, z) - z:
        return None
    if not c:
        # Only equality with one trivial ordinary factor can reach the target.
        if chi != P(k, z) or any(P(k, x) + P(k, z - x) >= chi for x in range(1, z)):
            return None
        # The rank-one quotient I_Z(-2) cannot be tilt positive.
        if 2 * k - z - 2 * k * u + n > 0:
            return None
    # In the stable case E(1) needs a section.
    deg = 2 + c
    r = 2 + chi + 2 * m(k, 1) + k * c - z
    e = F(k * c, 2) - z + k * c + k
    if r < 3:
        return None
    mx = extensions(k, r, deg, F(deg, 2))
    if mx is None or mx >= e:
        return None
    a = z + (1 + c) * k
    if c and chi != floor(m(k, 1) - F(k, 6) + F(2, 3 * k) * (F(k, 2) - z) ** 2):
        return None
    target = r - 2 - m(k, deg) + deg * a
    bound = max(
        [min(first(k, a, t), avoid(k, a, t, 0)) for t in range(deg, 11)]
        + [10 * a - m(k, 10) + tail(k, a, 11, a)]
    )
    if bound >= target:
        return None
    return l, z, method, A, other, chi, r, e, mx, a, target, bound


def section_tests(k, n, M, u, q, rows):
    hits = []
    for row in rows:
        if row[-1] < M:
            continue
        rec = extra(k, n, M, u, q, row)
        if rec is None:
            return ()
        hits.append(rec)
    return tuple(hits)
