"""Numerical conventions and elementary counts for generic X5, X6 and X8.
The input consists of the ambient hypersurface weights and Chern numbers.
"""

from fractions import Fraction as Q
from functools import cache
from math import comb, floor

# keyed by triple intersection number, value = (name, c2.H, e(X), cover weight)
MODELS = {5: ("X5", 50, -200, 1), 3: ("X6", 42, -204, 2), 2: ("X8", 44, -296, 4)}
GAMMA = {5: Q(0), 3: Q(2, 9), 2: Q(1, 3)}
ETA = {
    2: (0, Q(7, 4)),
    3: (0, Q(5, 3), Q(5, 3)),
    5: (0, Q(8, 5), Q(12, 5), Q(12, 5), Q(8, 5)),
}


def exact(x):
    if x.denominator != 1:
        raise ArithmeticError(f"Expected an integer, got {x}")
    return int(x)


def sign(n):
    return 1 - 2 * (n % 2)


def m(k, a):
    """Dimension of degree a sections."""
    if a <= 0:
        return int(a == 0)
    return exact(Q(2 * k * a**3 + MODELS[k][1] * a, 12))


def P(k, d):
    """Upper bound for g-1, including P(0) = 0. See the finite certificate."""
    return exact(Q(d, 2) + Q(d * d, 2 * k) - ETA[k][d % k])


def start(k, r, d):
    return Q(r * d, 2) + Q(d * d, 2 * k * r) - P(k, d)


def delta(k, r, d):
    return (Q(d * d, 2 * k * r) - Q(r * d, 2)) % 1


def limit(k, r):
    return Q(k * r**3 + MODELS[k][1] * r, 24)


@cache
def points(e, n):
    """Euler number of the length n Hilbert scheme of a smooth threefold."""
    if n == 0:
        return 1

    def sigma2(d):
        return sum(i * i for i in range(1, d + 1) if d % i == 0)

    return exact(Q(e * sum(sigma2(d) * points(e, n - d) for d in range(1, n + 1)), n))


@cache
def lines(k):
    """Grassmannian integral over degree-one support data."""
    dim = 5 if k == 5 else 4
    top = 2 * (dim - 2)

    def mul(a, b):
        out = {}
        for (i, j), r in a.items():
            for (u, l), s in b.items():
                if i + j + u + l <= top:
                    key = (i + u, j + l)
                    out[key] = out.get(key, 0) + r * s
        return out

    def roots(p, n, c, inverse=False):
        for i in range(n + 1):
            lin = {(1, 0): Q(i, c), (0, 1): Q(n - i, c)}
            u = {(0, 0): Q(1)}
            if inverse:
                for j in range(top):
                    u = {(0, 0): Q(1), **{k: -v for k, v in mul(lin, u).items()}}
            else:
                u.update(lin)
            p = mul(p, u)
        return p

    if k == 5:
        p = roots({(0, 0): 1}, 5, 1)
    else:
        n, w = (3, 2) if k == 3 else (2, 4)
        p = roots({(0, 0): n ** (n * w + 1)}, n * w, n)
        p = roots(p, w, 1, True)
    result = p[dim - 2, dim - 2] - p[dim - 1, dim - 3]
    assert result.denominator == 1
    return int(result)


@cache
def conics(weights=(1, 11, 101, 1009, 10007)):
    """Quintic plane conics via the rank-eleven quotient on P(Sym^2 U*)."""
    from itertools import combinations as choose
    from itertools import combinations_with_replacement as multi
    from math import prod

    ans = Q(0)
    for I in choose(weights, 3):
        base = prod(a - b for a in I for b in weights if b not in I)

        def roots(m, coords=I):
            return [sum(x) for x in multi(coords, m)]

        quad = roots(2)
        assert len(set(quad)) == 6
        for q in quad:
            den = (
                base
                * prod(v - q for v in quad if q != v)
                * prod(q + v for v in roots(3))
            )
            ans += Q(prod(roots(5)), den)
    assert ans.denominator == 1
    return int(ans)


def curve_family(k, d):
    """Euler characteristic and dimension at the sharp genus bound."""
    s = m(k, 1)
    # At odd d on X8 use the negative residual unless d=1.
    a = 0 if d == 1 else (2 * d + k) // (2 * k)
    h = d - k * a
    b = m(k, a) - m(k, a - 1)
    if h == 0:
        if a == 1:
            return comb(s, 2), 2 * (s - 2)
        return s * b, s + b - 2
    ell = abs(h)
    count = lines(k) if ell == 1 else conics()
    if a == 0:
        return count, 0
    z = s - ell - 1
    if h < 0 and a == 1:
        return count * comb(z, 2), 2 * (z - 2)
    # b includes new weight-four sections on X8 as soon as a >= 4.
    L = b + max(0, (a - 1) * ell - 1) if h > 0 else b - a * ell - 1
    if L <= 0:
        raise ArithmeticError("Empty linear system")
    return count * z * L, z + L - 2


def support(k, r, d):
    return m(k, r) - r * d + P(k, d)


def direct_primitive(k, d, j):
    """All polar inputs from point, vacuum and degree-one incidences."""
    if j < floor(start(k, 1, d)):
        return 0
    if d == 0 and j <= (2 if k == 5 else 1):
        s = m(k, 1)
        return sign(s - 1) * (s - j) * points(MODELS[k][2], j)
    if d == j == 1:
        V = support(k, 1, 1)
        return sign(V - 1) * V * lines(k)
    raise ValueError((k, d, j))
