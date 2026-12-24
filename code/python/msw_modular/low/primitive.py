"""Rank-one MSW series. The only fit inputs are direct_primitive and the gap.
The basis uses the characteristic and iterated Serre derivatives of
arXiv:2301.08066, section 3. No data file is read.
"""

from fractions import Fraction as Q
from functools import cache
from math import ceil, isqrt, lcm

from geometry import MODELS, delta, direct_primitive, exact, limit, sign


def solve(rows):
    """Exact solve of a possibly overdetermined system. RHS is last."""
    a = [list(map(Q, row)) for row in rows]
    m = len(a[0]) - 1
    for i in range(m):
        pivot = next((j for j in range(i, len(a)) if a[j][i]), None)
        if pivot is None:
            raise ValueError("Polar data do not give a unique modular part")
        a[i], a[pivot] = a[pivot], a[i]
        a[i] = [x / a[i][i] for x in a[i]]
        for j in range(len(a)):
            if i != j and a[j][i]:
                a[j] = [x - a[j][i] * y for x, y in zip(a[j], a[i])]
    if any(any(row) for row in a[m:]):
        raise ValueError("Inconsistent polar constraint")
    return [row[-1] for row in a[:m]]


def mul(a, b):
    """Truncated integral power series product."""
    out = [0] * min(len(a), len(b))
    n = len(out)
    for i, x in enumerate(a[:n]):
        if x:
            for j, y in enumerate(b[: n - i]):
                if y:
                    out[i + j] += x * y
    return out


@cache
def eisenstein(w, n):
    factor = {2: -24, 4: 240, 6: -504}[w]
    out = [1] + [0] * n
    for d in range(1, n + 1):
        val = factor * d ** (w - 1)
        for j in range(d, n + 1, d):
            out[j] += val
    return out


@cache
def eta(power, n):
    """eta^power after stripping the initial q^(power/24)."""
    e = eisenstein(2, n)
    out = [1]
    for j in range(1, n + 1):
        x = power * sum(e[t] * out[-t] for t in range(1, j + 1))
        out.append(exact(Q(x, 24 * j)))
    return out


@cache
def form(a, b, n):
    if a:
        return mul(form(a - 1, b, n), eisenstein(4, n))
    if b:
        return mul(form(0, b - 1, n), eisenstein(6, n))
    return [1] + [0] * n


def theta(k, d, n):
    v = (2 * d - k) ** 2
    a = Q(v, 8 * k)
    shift = exact(a - Q(k, 8) - delta(k, 1, d))
    out = [0] * (n + 1)
    bound = isqrt(8 * k * n + v)
    for t in range(-bound, bound + 1):
        if (t - k - 2 * d) % (2 * k) == 0:
            j = exact(Q(t * t - v, 8 * k))
            out[j] += t * sign((t - 1) // 2) if k % 2 else sign(t // 2)
    return shift, a, out, 2 if k % 2 else 1


def serre(t, weight, a):
    """Scaled derivative on the theta factor. Return numerator and scale."""
    z = lcm(a.denominator, (weight / 12).denominator)
    u, v = exact(z * a), exact(z * weight / 12)
    E = mul(t, eisenstein(2, len(t) - 1))
    return [(z * j + u) * x - v * E[j] for j, x in enumerate(t)], z


def orders(k):
    for ell in range(k // 2 + 1):
        w = 2 * k + MODELS[k][1] // 2 - 3 - 2 * ell + int(k % 2 == 0)
        for b in range(w // 6 + 1):
            if (w - 6 * b) % 4 == 0:
                yield ell, (w - 6 * b) // 4, b


def columns(k, d, n):
    s, a, t, z = theta(k, d, n)
    deriv = [(t, z)]
    for ell in range(k // 2):
        t, u = serre(t, Q(1 + 2 * (k % 2), 2) + 2 * ell, a)
        z *= u
        deriv.append((t, z))
    return s, [(mul(deriv[i][0], form(b, c, n)), deriv[i][1]) for i, b, c in orders(k)]


@cache
def fit(k):
    rows = []
    factor = eta(-4 * k - MODELS[k][1], 6)
    for d in range(k // 2 + 1):
        s, cols = columns(k, d, 6)
        values = [(mul(t, factor), z) for t, z in cols]
        for j in range(s, ceil(limit(k, 1) - delta(k, 1, d))):
            target = direct_primitive(k, d, j) if j >= 0 else 0
            rows.append([Q(t[j - s], z) for t, z in values] + [target])
    return solve(rows)


def expand(k, n):
    """All independent sectors 0 <= d <= floor(k/2), grades 0,...,n."""
    if n < 0:
        raise ValueError("Negative grade")
    sol = fit(k)
    out = []
    prec = n + 2
    for d in range(k // 2 + 1):
        s, cols = columns(k, d, prec)
        if not -2 <= s <= 0:
            raise ArithmeticError("Theta offset out of range")
        coefs = [c / z for c, (_, z) in zip(sol, cols)]
        den = lcm(*(v.denominator for v in coefs))
        num = [0] * (prec + 1)
        for (t, _), c in zip(cols, coefs):
            scale = exact(den * c)
            for j, x in enumerate(t):
                num[j] += scale * x
        if any(num[:-s]):
            raise ArithmeticError("Uncancelled principal part")
        v = mul(num[-s : n + 1 - s], eta(-4 * k - MODELS[k][1], n))
        out.append([exact(Q(x, den)) for x in v])
    return out
