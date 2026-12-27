"""Ordinary factor bounds for the corrected negative twist. See TWIST.md."""

from functools import cache
from math import ceil, floor

# isort: off
from common import F
from incidence import P
from bounds import refined_ch2
from geometry import m
from ordinary_axes import ch, even
from surface_test import torsion


def split(k, l, u, q):
    # first slope -(l-b), last slope -b
    for b in range(l // 2 + 1, ceil(u)):
        if (u - b) ** 2 > q:
            yield l - b, b


def upper_ch(k, l, u, q):
    return max(
        [k * refined_ch2(k, 2, -l)]
        + [F(k, 2) * (a * a + b * b) for a, b in split(k, l, u, q)]
    )


@cache
def odd(k, z):
    assert z >= 0
    c = F(k, 2) - ch(k, 2)
    assert c.denominator == 1
    if z < c:
        return None
    c = int(c)
    excluded = ch(k, 3) < F(k, 2) - c and m(k, 1) - F(c, 2) > 0 and 2 * P(k, c) < c
    if excluded and z == c:
        return None
    top = floor(m(k, 1) - F(k, 6) + F(2, 3 * k) * (F(k, 2) - z) ** 2)
    if excluded and z == c + 1 and ch(k, 4) < F(k, 2) - z and m(k, 1) - F(z, 2) > 1:
        top = min(top, m(k, 1) + P(k, z) - z)
    return top


@cache
def choices(k, l, D, u, q):
    # A large sentinel deliberately retains an untested semistable case.
    rows = []
    if l % 2 == 0:
        b = l // 2
        z = k * b * b - D
        if z >= 0:
            assert z.denominator == 1
            z = int(z)
            if even(k, z) is None:
                rows.append((10**8, "unbounded", z))
            else:
                rows.append((P(k, z) + b * z - 2 * m(k, b), "even", z))
    else:
        b = (l + 1) // 2
        z = F(k, 2) + k * b * (b - 1) - D
        if z >= 0:
            assert z.denominator == 1
            z = int(z)
            t = odd(k, z)
            if t is not None:
                rows.append((t - m(k, 1) - m(k, b) - m(k, b - 1) + b * z, "odd", z))
    for a, b in split(k, l, u, q):
        pair = F(k, 2) * (a * a + b * b) - D
        if pair < 0:
            continue
        assert pair.denominator == 1 and a >= 0
        for x in range(int(pair) + 1):
            y = int(pair) - x
            if F(k * b * b, 2) - y <= k * u * b - (u * u - q) * k / 2:
                continue
            rows.append(
                (
                    P(k, x) + P(k, y) + a * x + b * y - m(k, a) - m(k, b),
                    f"split_{a}_{b}_{x}",
                    y,
                )
            )
    return max(rows) if rows else None


def two(k, n, h, u, q, l, m0, s):
    assert 4 <= l <= 6 and l - m0 in (0, 1) and l - m0 < h
    maximum = upper_ch(k, l, u, q)
    assert (maximum - F(k * l, 2)).denominator == 1
    for j in range(min(s, l - m0) + 1):
        w = l - m0 - j
        # The image may have larger torsion than the source.
        assert -w - s > -h
        for index in range(ceil(maximum - k * l * u + 2 * n)):
            D = maximum - index
            assert D > k * l * u - 2 * n
            data = choices(k, l, D, u, q)
            if data is None:
                continue
            A, why, z = data
            htmin = k * (l - j) * u - 2 * n - D
            lattice = F(k * j, 2)
            for a in range(floor(-k * h * j - lattice), floor(htmin - lattice), -1):
                H = lattice + a
                if not j and H:
                    continue
                assert H <= -k * h * j and D + H > k * (l - j) * u - 2 * n
                T = torsion(k, j, -h, -k * h * j - H)
                if T is None:
                    continue
                C = -n - D - H + F(k * m0 * m0, 2)
                ys = range(floor(C + k * h * w) + 1) if w else (int(C),)
                for y in ys:
                    if y < 0:
                        continue
                    if w:
                        d = C - y + F(k, 2)
                        assert d.denominator == 1 and C - y >= -k * h
                        d = int(d)
                        R = m(k, 1) + P(k, d) - d
                    else:
                        assert C == y
                        R = 0
                    B = P(k, y) - m0 * y + R + m(k, m0)
                    yield (l, m0, j, w, D, H, y, why, z, A, T, B, A + T + B)


def high(k, n, u, q, N, l):
    # No positive part when even all ordinary filtrations fall short.
    @cache
    def ceiling(N, l):
        if not N:
            return F(0) if not l else None
        best = None
        for j in range(1, N + 1):
            for b in range(l - ceil((N - j) * u), ceil(j * u)):
                if (j * u - b) ** 2 <= q * j * j:
                    continue
                z = ceiling(N - j, l - b)
                if z is not None:
                    d = k * refined_ch2(k, j, -b) + z
                    if best is None or d > best:
                        best = d
        return best

    d = ceiling(N, l)
    return d is not None and d > k * u * l - N * n
