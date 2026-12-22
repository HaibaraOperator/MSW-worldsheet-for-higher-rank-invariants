"""Incidence of lines with a general octic branch surface.

All Euler numbers are obtained from the tautological rank-two bundle
and the punctual ideals of y^2=x^j. No enumerative input files.
"""

from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, product
from math import prod

from geometry import MODELS, exact, lines, points


def partitions(n, cap):
    if n == 0:
        yield ()
    for j in range(min(n, cap), 0, -1):
        for rem in partitions(n - j, j):
            yield (j,) + rem


def incidence(pattern, weights):
    """Zero locus of the quotient by the prescribed binary product."""
    freq = sorted(Counter(pattern).items())
    dim = len(pattern) - 4
    if dim < 0:
        return 0
    total = Q(0)
    for a, b in combinations(weights, 2):
        tangent = [w - v for w in (a, b) for v in weights if v not in (a, b)]
        for indices in product(*(range(n + 1) for j, n in freq)):
            e = sum(j * u for (j, n), u in zip(freq, indices))
            T = tangent + [
                (v - u) * (b - a)
                for (_, n), u in zip(freq, indices)
                for v in range(n + 1)
                if v != u
            ]
            E = [(8 - l) * a + l * b for l in range(9) if l != e]
            c = [1] + [0] * dim
            for t in T:
                for j in range(dim, 0, -1):
                    c[j] += t * c[j - 1]
            for q in E:
                for j in range(1, dim + 1):
                    c[j] -= q * c[j - 1]
            total += Q(prod(E) * c[dim], prod(T))
    return exact(total)


@cache
def splits(pattern, actual):
    """Unordered factors with prescribed multiplicities at distinct roots."""
    if not actual:
        return int(not pattern)
    freq = Counter(pattern)
    n = 0
    for ab in partitions(actual[0], actual[0]):
        g = Counter(ab)
        if g <= freq:
            remainder = tuple(sorted((freq - g).elements(), reverse=True))
            n += splits(remainder, actual[1:])
    return n


@cache
def strata(weights=(2, 7, 13, 23)):
    values = {}
    for pat in sorted((p for p in partitions(8, 8) if len(p) >= 4), key=len):
        v = incidence(pat, weights)
        if splits(pat, pat) != 1:
            raise ArithmeticError("Contact diagonal")
        values[pat] = v - sum(splits(pat, q) * w for q, w in values.items())
    if (
        sum(values.values()) != 6
        or 2 * values[(2, 2, 2, 2)] != lines(2)
        or sum((4 - len(p)) * v for p, v in values.items()) != 3 * MODELS[2][2]
    ):
        raise ArithmeticError("Octic incidence check")
    return values


def punctual(j, n):
    """Colength-n ideals of the plane double curve at a root of order j."""
    return sum(1 if l <= j else 2 * int(j % 2 == 0) for l in range(n, -1, -2))


def curve_marks(pattern, limit):
    ordinary = 4 - 2 * len(pattern)
    u = [1]
    for l in range(limit):
        u.append(exact(Q(u[-1] * (ordinary + l), l + 1)))
    for j in pattern:
        u = [sum(u[i - n] * punctual(j, n) for n in range(i + 1)) for i in range(limit + 1)]
    return u


@cache
def incidence_series(limit):
    z = [0] * (limit + 1)
    for p, v in strata().items():
        for n, x in enumerate(curve_marks(p, limit)):
            z[n] += v * x
    e = MODELS[2][2]
    if limit >= 2 and z[:3] != [6, 3 * e, points(e, 2) + 8]:
        raise ArithmeticError("Octic complete intersection through two marks")
    return tuple(z)


def chern(positive, negative, degree):
    """Component of the given degree in a ratio of total Chern classes."""
    c = [1] + [0] * degree
    for u in positive:
        for j in range(degree, 0, -1):
            c[j] += c[j - 1] * u
    for u in negative:
        for j in range(1, degree + 1):
            c[j] -= c[j - 1] * u
    return c[degree]


def binary_residue(a, b, m):
    return [(m - u) * a + u * b for u in range(m + 1)]


@cache
def graph_conics(weights=(1, 11, 131, 1511)):
    """Square restrictions on plane conics, removing the nilpotent excess."""
    total, excess = Q(0), Q(0)
    for I in combinations(weights, 3):
        base = [a - v for a in I for v in weights if v not in I]

        def monomials(degree, excluded=None, coords=I):
            return [
                i * coords[0] + j * coords[1] + (degree - i - j) * coords[2]
                for i in range(degree + 1)
                for j in range(degree - i + 1)
                if excluded is None
                or not (i >= excluded[0] and j >= excluded[1] and degree - i - j >= excluded[2])
            ]

        quadrics = monomials(2)
        for a in range(3):
            for b in range(a, 3):
                q = I[a] + I[b]
                exclude = tuple(int(t == a) + int(t == b) for t in range(3))
                E4 = monomials(4, exclude)
                E8 = monomials(8, exclude)
                if len(set(E4)) != 9 or len(set(E8)) != 17:
                    raise ArithmeticError("Non-generic weights")
                for u in E4:
                    T = base + [v - q for v in quadrics if v != q] + [v - u for v in E4 if v != u]
                    E = [v - 2 * u for v in E8]
                    total += Q(chern(E, [-2 * u], 16), prod(T))
                    if a != b:
                        continue
                    x = I[a]
                    other = [w for w in I if w != x]
                    cubics = binary_residue(*other, 3)
                    if u - x not in cubics:
                        continue
                    Z = base + [w - x for w in other] + [w + x - u for w in cubics if w + x != u]
                    excess += Q(chern(E + Z, [-2 * u] + T, 8), prod(Z))
    return exact(total), exact(excess), 2 * exact(total - excess)


if __name__ == "__main__":
    if strata() != strata((1, 5, 17, 29)):
        raise ArithmeticError("Change of equivariant weights")
    for pat, value in strata().items():
        print(pat, value)
    print(incidence_series(10))
    print(graph_conics())
