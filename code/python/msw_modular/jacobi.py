"""Universal two-charge particular solution with a shallow principal part.

The polar subtraction is made in the symmetric representatives 0<=x<=m.
No optimal Jacobi form or enumerative data are required. See RESPONSE.md.
"""

from functools import cache
from math import isqrt

from flint import fmpz_poly as Poly

from common import F


def inv(v, n):
    assert v[0] == 1
    a = [1]
    for j in range(1, n + 1):
        a.append(-sum(v[i] * a[j - i] for i in range(1, j + 1) if v[i]))
    return Poly(a)


@cache
def phi(n):
    """Coefficients of phi_{0,1} at y^0 and y^1 from theta quotients."""
    cap = 2 * n
    R = isqrt(cap) + 3
    d2 = [0] * (n + 1)
    d3 = [0] * (cap + 1)
    for a in range(-R, R + 1):
        x = a * (a + 1) // 2
        if x <= n and a >= 0:
            d2[x] += 1  # half of the shifted theta-2
        if a * a <= cap:
            d3[a * a] += 1
    i2 = inv(Poly(d2) ** 2, n)
    i3 = inv(Poly(d3) ** 2, cap)
    coeff = []
    for r in (0, 1):
        b2 = [0] * (n + 1)
        b3 = [0] * (cap + 1)
        for a in range(-R, R + 1):
            b = r - a - 1
            t = (a * (a + 1) + b * (b + 1)) // 2
            s = a * a + (r - a) ** 2
            if t <= n:
                b2[t] += 1
            if s <= cap:
                b3[s] += 1
        v = i2.mul_low(Poly(b2), n + 1)
        z = i3.mul_low(Poly(b3), cap + 1)
        coeff.append(tuple(int(v[j] + 8 * z[2 * j]) for j in range(n + 1)))
    assert (coeff[0][0], coeff[1][0]) == (10, 1)
    return tuple(coeff)


def phi_row(a, n, base):
    m = isqrt(4 * n + 1)
    row = [0] * (2 * m * a + 1)
    for s in range(-m, m + 1):
        j = n - s * s // 4
        if j >= 0:
            row[(s + m) * a] = base[s % 2][j]
    return m * a, Poly(row)


@cache
def parts(n, cap=None, l=4):
    if n == 0:
        return ()
    if l == 0:
        return None
    options = []
    for a in range(min(isqrt(n), cap or n), 0, -1):
        if l * a * a < n:
            break
        part = parts(n - a * a, a, l - 1)
        if part is not None:
            options.append((a, *part))
    return min(options, key=lambda t: (len(t), sum(t))) if options else None


def weak(squares, n):
    """Build the normalized weight-zero numerator before dividing by 12^ell."""
    base = phi(n)
    v = [(0, Poly([1]))]
    for a in squares:
        w = [phi_row(a, j, base) for j in range(n + 1)]
        if len(v) == 1:
            v = w
            continue
        u = []
        for j in range(n + 1):
            z = max(v[i][0] + w[j - i][0] for i in range(j + 1))
            h = Poly([])
            for i in range(j + 1):
                p, f = v[i]
                q, g = w[j - i]
                h += (f * g).left_shift(z - p - q)
            assert int(h(1)) == 0 if j else int(h(1)) == 12 * int(v[0][1](1))
            u.append((z, h))
        v = u
    return v


def numerator(m, n, squares=None):
    sq = parts(m) if squares is None else squares
    assert sum(i * i for i in sq) == m
    vals = weak(sq, n)
    den = -2 * 12 ** (len(sq) + 1)
    out = []
    # For x>=0 the y^x coefficient of (C-C(1))/p is
    # sum_{s>x}(s-x) C_s. Here p=y+1/y-2.
    for j, (r, c) in enumerate(vals):
        v = [0] * (m + 1)
        upper = 0
        slope = 0
        for x in range(max(r, m), -1, -1):
            t = int(c[x + r])
            if x <= m:
                v[x] = 12 * upper + t
            slope += t
            upper += slope
        out.append(v)
    # 12 d times the second difference, repeated at every multiple of d.
    for j, (r, c) in enumerate(vals):
        if j == n:
            break
        center = m + n - j
        row = [0] * (center * 2 + 1)
        t = min(r, center)
        row[center - t : center + t + 1] = [int(c[r + i]) for i in range(-t, t + 1)]
        for d in range(1, n - j + 1):
            f = 12 * d
            z = [
                f * (row[i - d] + row[i + d] - 2 * row[i])
                for i in range(center, center + m + 1)
            ]
            for s in range(j + d, n + 1, d):
                b = out[s]
                for i, t in enumerate(z):
                    b[i] += t
    return den, out


def kernels(m, N, squares=None):
    """Return (power, integral coefficients) through q^N, with shared denominator."""
    den, rows = numerator(m, N + m // 4 + 1, squares)
    result = []
    for x in range(m + 1):
        h = F(x * x, 4 * m)
        first = max(0, (x * x + 4 * m - 1) // (4 * m) - 1)
        if squares and len(squares) > 4:
            first = next((t for t in range(first) if rows[t][x]), first)
        assert all(rows[t][x] == 0 for t in range(first))
        result.append((F(first) - h, Poly([t[x] for t in rows[first:]])))
    return den, result


def check():
    import sys

    from common import ROOT

    sys.path.insert(0, str(ROOT / "low"))
    from hecke import _coeff, _ring

    for m in (1, 2, 3, 5, 6, 9):
        den, r = numerator(m, 8, (1,) * m)
        _, v = next(_ring(m, 8))
        assert den == -2 * 12 ** (m + 1)
        for j, t in enumerate(r):
            for x, y in enumerate(t):
                assert y == _coeff(v, x, j), (m, j, x, y, _coeff(v, x, j))
    print("Jacobi pole subtraction and theta products agree")
    for m in (6, 9, 12, 18, 30, 45, 90, 135, 225):
        den, H = kernels(m, 5)
        print(m, parts(m), den, min(p for p, h in H))


if __name__ == "__main__":
    check()
