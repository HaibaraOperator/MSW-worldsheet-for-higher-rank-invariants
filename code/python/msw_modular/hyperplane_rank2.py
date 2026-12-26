"""Bounds for a double sheaf annihilated by a linear equation. See DUAL.md."""

from functools import cache
from itertools import accumulate
from math import ceil, floor

# isort: off
from common import F, integral, name, write
from incidence import P
from geometry import m
from lift import energy, tail
from minimal_surface import avoid, surplus
from projection import cuts_ok, profiles, reverse as rev
from surface_flags import cap2, threshold


@cache
def thin(k, d, g, u, q, p):
    w = 4 // (k - 1)
    out = []
    for r in (1, 2):
        n = k * r
        if not r <= g <= n:
            continue
        lengths = []
        a = n - g
        for _ in range(g):
            s = min(k - 1, a)
            lengths.append(s + 1)
            a -= s
        assert not a
        A = tuple(
            sum(1 for z in lengths if t % w == 0 and z > t // w) for t in range(5)
        )
        sc = sum(j * x for j, x in enumerate(A))
        if F(n * (d - 5 * k), 2 * k) + sc >= u + F((n - g) * p, q):
            out.append(tuple(accumulate(A)))
    return tuple(out)


class Opt(dict):
    def __init__(self, k, d):
        self.k = k
        self.d = d

    def __missing__(self, u):
        return thin(self.k, self.d, *u)


def thincheck(k, d, p):
    o = Opt(k, d)
    g = u = 0
    for j, (a, b) in enumerate(p):
        g += a
        u += b
        if not cuts_ok(o, (g, u, (a, b)), p[j + 1 :]):
            return False
    return True


def thinprof(k, n, v):
    e = F(n * n, 4 * k) - v
    d = min(n % (2 * k), -n % (2 * k))
    base = profiles(k, 2, d, e, False)
    return [
        (s, p) for s, p in base if thincheck(k, d, p) and thincheck(k, -d, rev(p, 5))
    ]


@cache
def deficit(k, d):
    assert 0 <= d <= k
    base = cap2(k, d)
    return next(j for j in range(k + 1) if thinprof(k, d, base - j))


def upper(k, n):
    return cap2(k, n) - deficit(k, min(n % (2 * k), -n % (2 * k)))


def restriction_check(k, out):
    rows = []
    for d in range(k + 1):
        cut = deficit(k, d)
        for i in range(cut + 1):
            v = cap2(k, d) - i
            original = profiles(k, 2, d, F(d * d, 4 * k) - v, False)
            retained = thinprof(k, d, v)
            assert bool(retained) == (i == cut)
            rows.append((name(k), d, i, len(original), len(retained)))
    assert not deficit(k, k)
    assert (0, tuple((2, -2 * j * (4 // (k - 1))) for j in range(k))) in thinprof(
        k, k, 0
    )
    if out is not None:
        write(
            out / "dual_restriction.csv", "X folded_degree loss original retained", rows
        )


@cache
def full_section(k, x, j):
    """Two-sided no-section obstruction for a semistable ideal on a quadric."""
    assert 0 <= x < k
    if any(2 * P(k, t) >= t for t in range(1, x + 1)):
        return False
    e = energy(k, 2, x) + j
    for slack, p in profiles(k, 2, x, e, True):
        other = rev(p, 5)
        if other[0] != (1, 0) and surplus(other, 0) <= slack:
            return False
    return True


def short_test(k, n, i):
    """Small degrees at which the first quadric has an ordinary linear section."""
    assert 2 * k <= n < 3 * k
    x = n - 2 * k
    v = P(k, n) - i
    a = ceil(F(n - k, 2)) - 1
    assert a >= x
    if (
        max(
            [avoid(k, n, r, a) for r in range(3, 11)]
            + [10 * n - m(k, 10) + tail(k, n, 11, n)]
        )
        >= v
    ):
        return None
    j = integral(n + cap2(k, n)) - v
    if j >= 0 and not full_section(k, x, j):
        return None
    if any(P(k, t) + t + P(k, n - t) >= v for t in range(a + 1, ceil(F(n - k, 2)))):
        return None
    for t in range(a + 1):
        if threshold(k, n, t) > i:
            continue
        if m(k, 1) + P(k, n - t) - n - i + threshold(k, n, t) <= 0:
            return None
        for b in range(t + 1):
            e = P(k, n) - n - i - P(k, b) - b
            if e <= upper(k, n - b):
                return None
            for y in range(max(a + 1 - b, t - b), ceil(F(n - k - b, 2))):
                if e <= P(k, y) + P(k, n - b - y) - n + b + y:
                    return None
    return a


@cache
def bound(k, beta, x, p, strict):
    D = k * (F(1, 2) - beta) + p
    assert D.denominator == 1
    D = int(D)
    best = -(10**9)
    for b in range(x + 1):
        u = D - b
        if u <= k:
            return 10**9
        delta = D + 2 * k * beta
        if b < delta or strict and b == delta:
            continue
        v = 2 * m(k, 1) + upper(k, u)
        lo = floor(p - b) + 1 if strict else ceil(p - b)
        for z in range(max(x - b, lo), ceil(F(u - k, 2))):
            # The ideal kernel of the minimum quotient has degree b+z.
            # A second bound on its characteristic can be strictly stronger.
            g = min(P(k, z), P(k, z + b) - P(k, b) - b)
            v = max(v, 2 * m(k, 1) + g + P(k, u - z) - (u - z))
        best = max(best, v - m(k, 1) + P(k, b) + b)
    return best
