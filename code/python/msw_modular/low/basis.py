"""Exact MSW homogeneous modular forms and interpolation on independent slots."""

from fractions import Fraction as Q
from functools import cache
from math import ceil, gcd, isqrt, lcm

import primitive as p
from geometry import delta, exact, limit


def setup(k, r):
    if r not in (1, 2, 3):
        raise ValueError("Expected rank 1, 2 or 3")
    m = k * r
    C = exact(24 * limit(k, r))
    if r == 2:
        return C + 24 * (k // 4), Q(1, 2)
    return C + 3 * m, Q(1 + 2 * (m % 2), 2)


@cache
def orders(k, r):
    N, w = setup(k, r)
    keys = []
    for ell in range(k * r // 2 + 1):
        weight = exact(Q(N - 3, 2) - w - 2 * ell)
        for b in range(weight // 6 + 1):
            if (weight - 6 * b) % 4 == 0:
                keys.append((ell, (weight - 6 * b) // 4, b))
    return keys


def theta(k, r, d, n):
    if r % 2:
        return p.theta(k * r, d, n)
    power = Q(d * d, 4 * k)
    offset = exact(power - delta(k, r, d)) - k // 4
    t = [0] * (n + 1)
    bound = isqrt(4 * k * n + d * d)
    for y in range(-bound, bound + 1):
        if (y - d) % (2 * k) == 0:
            t[(y * y - d * d) // (4 * k)] += 1
    return offset, power, t, 1


def columns(k, r, d, n):
    """Integer columns with exact denominators, up to j=n inclusive."""
    s = theta(k, r, d, 0)[0]
    assert s <= 0 and n >= 0
    _, u, t, z = theta(k, r, d, n - s)
    _N, w = setup(k, r)
    deriv = [(t, z)]
    for ell in range(k * r // 2):
        t, factor = p.serre(t, w + 2 * ell, u)
        z *= factor
        deriv.append((t, z))
    for ell, a, b in orders(k, r):
        h, z = deriv[ell]
        yield p.mul(h, p.form(a, b, n - s)), z


def matrix(k, r):
    """Principal part map. Negative grades impose auxiliary vanishing."""
    N, _ = setup(k, r)
    out = {}
    for d in range(k * r // 2 + 1):
        s = theta(k, r, d, 0)[0]
        last = ceil(limit(k, r) - delta(k, r, d)) - 1
        cols = [
            [Q(t, z) for t in p.mul(col, p.eta(-N, last - s))]
            for col, z in columns(k, r, d, last)
        ]
        for j, v in enumerate(zip(*cols, strict=True), start=s):
            out[d, j] = v
    return out


def reduce_row(row):
    g = gcd(*row)
    return [x // g for x in row] if g > 1 else row


def interpolate(M, known, last=None):
    """Return independent physical inputs and exact inverse.

    Process mandatory grades first. Each elimination step is an integer row
    operation on [M | I] with common factors removed. Dependent rows give
    consistency tests on the supplied principal part.
    """
    keys = sorted(
        M,
        key=lambda t: (
            0 if t[1] < 0 else 1 if t in known else 3 if t == last else 2,
            t[1],
            t[0],
        ),
    )
    n = len(M[keys[0]])
    pivots = {}
    kept = []
    checks = []
    for i, key in enumerate(keys):
        v = M[key]
        den = lcm(*(c.denominator for c in v))
        row = [exact(c * den) for c in v] + [
            den * int(i == j) for j in range(len(keys))
        ]
        for idx, base in pivots.items():
            if row[idx]:
                a, b = base[idx], row[idx]
                g = gcd(a, b)
                a, b = a // g, b // g
                row = reduce_row([a * x - b * y for x, y in zip(row, base)])
        pivot = next((j for j, x in enumerate(row[:n]) if x), None)
        if pivot is None:
            checks.append({t: q for t, q in zip(keys, row[n:]) if q})
        else:
            kept.append(key)
            pivots[pivot] = row
    if len(pivots) != n:
        raise ValueError("Full principal part has a kernel")
    for idx in reversed(pivots):
        base = pivots[idx]
        for j, row in pivots.items():
            if j != idx and row[idx]:
                a, b = base[idx], row[idx]
                g = gcd(a, b)
                a, b = a // g, b // g
                pivots[j] = reduce_row([a * x - b * y for x, y in zip(row, base)])
    inv = {
        key: [Q(pivots[j][n + i], pivots[j][j]) for j in range(n)]
        for i, key in enumerate(keys)
        if key in kept
    }
    for j, row in pivots.items():
        assert row[j] and sum(bool(x) for x in row[:n]) == 1
    return inv, checks


def linear_combination(inv, values):
    return [
        sum((x * values[key] for key, x in zip(inv, col) if x), Q(0))
        for col in zip(*inv.values(), strict=True)
    ]


def evaluate(k, r, d, n, solutions):
    """Return the homogeneous series for all solutions using one theta expansion."""
    N, _ = setup(k, r)
    s = theta(k, r, d, 0)[0]
    cols = list(columns(k, r, d, n))
    for sol in solutions:
        coeffs = [c / z for c, (_, z) in zip(sol, cols, strict=True)]
        den = lcm(*(v.denominator for v in coeffs))
        arr = [0] * (n - s + 1)
        for c, (col, _) in zip(coeffs, cols):
            if c:
                fac = exact(c * den)
                for j, x in enumerate(col):
                    arr[j] += x * fac
        if any(arr[:-s]):
            raise ArithmeticError("Uncancelled auxiliary pole")
        yield [Q(x, den) for x in p.mul(arr[-s:], p.eta(-N, n))]
