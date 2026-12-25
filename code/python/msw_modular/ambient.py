"""Small-degree geometry on a general quintic from ambient Euler classes.

Enumerates all unlabelled tree shapes on two to six vertices.
No curve-count data file is consulted.
"""

from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import factorial, prod

WEIGHTS = ((1, 11, 101, 1009, 10007), (3, 19, 307, 4919, 91841))
TREES = {
    1: [((0,), 2)],
    2: [((0, 0), 2)],
    3: [((0, 1, 2), 2), ((0, 0, 0), 6)],
    4: [((0, 1, 2, 3), 2), ((0, 0, 0, 3), 2), ((0, 0, 0, 0), 24)],
    5: [
        ((0, 1, 2, 3, 4), 2),
        ((0, 0, 0, 0, 0), 120),
        ((0, 0, 0, 0, 4), 6),
        ((0, 0, 0, 3, 3), 8),
        ((0, 0, 0, 3, 4), 2),
        ((0, 0, 0, 2, 3), 2),
    ],
}


def whole(q):
    assert q.denominator == 1
    return int(q)


def tree_sum(n, w, k=None):
    """Ambient integral for P4 or graph lifts over P3, or excess on P1."""
    assert (
        len(w) == 4 and k in (2, 3) or len(w) in (2, 5) and k is None
    ) and 1 <= n <= 5
    if k:
        weight = 4 // (k - 1)
    total = Q(0)

    @cache
    def t(a):
        return prod(a - b for b in w if b != a)

    @cache
    def edge(m, x, y):
        def root(b):
            return Q(b * x + (m - b) * y, m)

        normal = prod(root(b) - z for z in w if z != x and z != y for b in range(m + 1))
        top = (
            prod(root(b) + 4 * y for b in range(5 * m + 1))
            if len(w) == 5
            else prod(root(b) ** 2 for b in range(1, m))
        )
        if k:
            # Push down the projectivized graph integral. All weights
            # of k times the graph bundle cancel in the total Chern class.
            top = prod(
                root(b) + (k * weight - 1) * y
                for b in range(1, k * weight * m)
                if b % k
            )
        return (
            top
            * Q((-1) ** m * m ** (2 * m), m * factorial(m) ** 2 * (x - y) ** (2 * m))
            / normal
        )

    @cache
    def vertex(x, flags):
        v = len(flags)
        a = t(x) ** (v - 1)
        eq = Q(1, (5 * x) ** (v - 1)) if len(w) == 5 else x ** (2 * (v - 1))
        if k:
            eq = 1
        return a * eq * prod(flags) * sum(flags) ** (v - 3)

    def colors(parents, c):
        if len(c) > len(parents):
            yield c
        else:
            for x in w:
                if not c or c[parents[len(c) - 1]] != x:
                    yield from colors(parents, c + (x,))

    for count in range(1, n + 1):
        for parents, sym in TREES[count]:
            for deg in product(range(1, n - count + 2), repeat=count):
                if sum(deg) != n:
                    continue
                for c in colors(parents, ()):
                    val = Q(1, sym)
                    flags = [[] for _ in c]
                    for j, (i, m) in enumerate(zip(parents, deg), 1):
                        val *= edge(m, c[i], c[j])
                        a = Q(m, c[i] - c[j])
                        flags[i].append(a)
                        flags[j].append(-a)
                    for x, b in zip(c, flags):
                        val *= vertex(x, tuple(sorted(b)))
                    total += val
    return total * (k ** (weight * n + 1) if k else 1)


def embedded(w):
    n = whole(tree_sum(1, w))
    c = whole(tree_sum(2, w) - n * tree_sum(2, w[:2]))
    r = whole(tree_sum(4, w) - n * tree_sum(4, w[:2]) - c * tree_sum(2, w[:2]))
    return n, c, r


def relative_points(n, w):
    """Length-n schemes on the plane quartic residual to a fixed line."""
    from pencil_marks import charts, chern, plane_weights

    s = Q(0)
    for j in w[2:]:
        base = w[:2] + (j,)
        for a in charts(n, 3):
            T = [j - v for v in w if v not in base]
            E = []
            for x, y in zip(base, a):
                l, d = plane_weights(*[b - x for b in base if b != x], y)
                T += d
                E += [j + 4 * x + u for u in l]
            s += Q(prod(E) * chern(T, E, len(T) - len(E)), prod(T))
    return whole(s)


if __name__ == "__main__":
    for w in WEIGHTS:
        print(embedded(w), [relative_points(n, w) for n in range(4)])


def divisor_flags(n, m, w):
    """Euler number for length n on a variable line.

    With m>0 distinguish a point occurring with multiplicity >=m. The ambient
    space parametrizes the point and a separate residual divisor of length n-m.
    """
    from itertools import combinations

    from pencil_marks import chern

    assert 0 <= m <= n <= 5
    s = Q(0)
    for line in combinations(w, 2):
        tangent = [x - y for x in line for y in w if y not in line]
        for i in range(n - m + 1):
            for pos in [0, 1] if m else [0]:
                n - m - i
                a, b = line
                T = tangent + [(h - i) * (b - a) for h in range(n - m + 1) if h != i]
                if m:
                    T.append(line[pos] - line[1 - pos])
                l = i + (m if pos == 0 else 0)
                E = [5 * a + h * (b - a) for h in range(l)]
                E += [5 * b + h * (a - b) for h in range(n - l)]
                s += Q(prod(E) * chern(T, E, len(T) - len(E)), prod(T))
    return whole(s)
