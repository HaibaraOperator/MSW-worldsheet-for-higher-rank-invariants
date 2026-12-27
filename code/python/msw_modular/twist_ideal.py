"""Slope and fixed-parameter tests on a rank-one source. See TWIST.md."""

from functools import cache
from math import ceil, floor

# isort: off
from common import F
from incidence import P
from geometry import m
from lift import energy, tail
from minimal_surface import semistable
from surface_test import torsion
from hyperplane_rank2 import bound
from twist_second import high, two

NEG = -(10**7)


@cache
def sliced(k, a, n, be, strict, tw=0, used=0):
    if n <= 0:
        return NEG
    if tw + a + be < 0:
        cap = -k * (tw + a) * (be + F(tw + a, 2)) - used
        if n > cap or (strict and n == cap):
            return NEG
    if a == 1:
        return P(k, n)
    if n == 1:
        return NEG
    val = semistable(k, n, a)
    for b in range(1, a):
        c = a - b
        for x in range(1, ceil(F(b * n, a) - F(k * b * c, 2))):
            left = sliced(k, b, x, be, strict, tw + c, used + n - x)
            right = sliced(k, c, n - x, be, strict, tw, used)
            val = max(val, left + right + c * x)
    return min(P(k, n), val, (a - 1) * n - m(k, a - 1) + tail(k, n, a, n))


@cache
def curve_cap(k, n, be, strict):
    if n == 0:
        return 0
    if sliced.cache_info().currsize > 110000:
        sliced.cache_clear()
    return min(
        P(k, n),
        max(
            [sliced(k, a, n, be, strict) for a in range(1, 11)]
            + [10 * n - m(k, 10) + tail(k, n, 11, n)]
        ),
    )


@cache
def euler(k, j, z):
    h = z - F(k * j * j, 2)
    cap = m(k, j) - F(k * j**3, 8) + h * h / (2 * k * j) - energy(k, j, z)
    assert cap.denominator == 1
    return int(cap)


@cache
def interval(k, a, g, h, u):
    if a == 0:
        return 0 if g == 0 else NEG
    if g > -u * k * a or g < -h * k * a:
        return NEG
    best = NEG
    for b in range(1, a + 1):
        f = F(k * b * b, 2)
        for z in range(
            max(ceil(f - h * k * b), ceil(f + g * b / a)), floor(f - u * k * b) + 1
        ):
            H = z - f
            best = max(best, euler(k, b, z) + interval(k, a - b, g - H, h, u))
    return best


@cache
def normalized(k, j, z, g, b):
    """Upper bound on chi of the zero-determinant source, torsion slopes <= -g.
    Its tilted quotients on the positive side are tested at beta=-b."""
    if not j:
        return curve_cap(k, z, -b, True)
    top = NEG
    rem = z - k * j * (g - F(j, 2))
    for y in range(floor(rem) + 1):
        T = torsion(k, j, -g, rem - y)
        if T is None:
            continue
        value = T + P(k, y) + j * y - m(k, j)
        if j == 1 and b > 2:
            value = min(
                value, bound(k, 1 - b, y, z - k * (b - F(1, 2)), True) + z - m(k, 1)
            )
        top = max(top, value)
    return top


def rank_one(k, n, h, u, q, s):
    for a in range(1, ceil(u)):
        if (u - a) ** 2 <= q:
            continue
        lo = floor(k * a * (u - F(a, 2))) + 1
        hi = min(n, floor(k * a * (h - F(a, 2))))
        for b in range(hi, lo - 1, -1):
            z = n - b
            B = interval(k, a, -b - F(k * a * a, 2), h, u)
            if B < NEG // 2:
                continue
            for j in range(max(0, s - a), s + 1):
                if a + j >= u or (u - a - j) ** 2 <= q:
                    continue
                A = normalized(k, j, z, h - a, u - a)
                if A < NEG // 2:
                    continue
                yield a, b, z, j, A, B, A + B + a * z - m(k, a)


def certificate(k, n, h, M, s, gamma=0):
    """List all surviving Euler trials at the fixed tilt parameter."""
    u = min(h, F(M, 1) / (F(2 * n, 3) + gamma * k)) - F(1, 100000)
    q = u * u - F(2 * n, k)
    if u <= s or q <= (u % 1) * (-u % 1):
        return u, q, (), (), "parameter"
    assert u < h and u * (F(2 * n, 3) + gamma * k) < M
    first = list(rank_one(k, n, h, u, q, s))
    second = []
    if any(row[-1] >= M for row in first):
        return u, q, first, second, "rank_one"
    N = 2
    while (2 * N - 1) ** 2 * q < u * u:
        if N >= 6:
            return u, q, first, second, "rank_limit"
        for l in range(floor((N - 1) * u) + 1, ceil(N * u)):
            if (N * u - l) ** 2 <= N * N * q:
                continue
            for m0 in range(floor((N - 1) * u) + 1, l + 1):
                if (m0 - (N - 1) * u) ** 2 < (N - 1) ** 2 * q:
                    continue
                if N > 2 or not (4 <= l <= 6 and l - m0 <= 1 and 1 + s < h):
                    if high(k, n, u, q, N, l):
                        return u, q, first, second, f"higher_{N}"
                    continue
                second.extend(two(k, n, h, u, q, l, m0, s))
        N += 1
    if any(row[-1] >= M for row in second):
        return u, q, first, second, "rank_two"
    return u, q, first, second, "excluded"
