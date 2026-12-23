"""Euler integration over the small-curve ideal charts, at the given D4 charge.

Use monomial ideals on the two charts of O(-1) + O(-1) over a line.
The sign computation is intrinsic to the Hilbert scheme. This file does
not read curve invariants, modular coefficients or a reference table.
"""

from functools import cache
from itertools import combinations
from math import comb

from geometry import P, lines, points

# An edge is the transverse staircase. Both orderings occur in the
# fixed count, although interchanging x and y suffices for the sign test.
ONE = ((0, 0),)
TWO = ONE + ((1, 0),)
THREE = TWO + ((2, 0),)
FORK = TWO + ((0, 1),)
DEPTH = {ONE: 11, TWO: 18, THREE: 5, FORK: 6}


def neighbours(a, b, c):
    return ((a + 1, b, c), (a, b + 1, c), (a, b, c + 1))


def generators(edge, finite):
    """Minimal ideal generators, including the infinite column boundary."""
    possible = set()
    for b, c in edge:
        possible.update(((0, b + 1, c), (0, b, c + 1)))
    for p in finite:
        possible.update(neighbours(*p))

    def inside(a, b, c):
        return (b, c) in edge or (a, b, c) in finite

    return tuple(
        sorted(
            (a, b, c)
            for a, b, c in possible
            if not inside(a, b, c)
            and (a == 0 or inside(a - 1, b, c))
            and (b == 0 or inside(a, b - 1, c))
            and (c == 0 or inside(a, b, c - 1))
        )
    )


@cache
def layers(edge, size):
    """Ordinary partitions containing the edge, with 'size' further boxes."""
    from branch_lines import partitions

    n = size + len(edge)
    return tuple(
        shape
        for shape in partitions(n, n)
        if all(c < len(shape) and b < shape[c] for b, c in edge)
    )


@cache
def options(edge, n, cap):
    """One slice in the nested sequence of ordinary partitions."""
    if cap is None:
        high = n
    else:
        high = min(n, sum(cap) - len(edge))
    return tuple(
        (n - size, shape)
        for size in range(1, high + 1)
        for shape in layers(edge, size)
        if cap is None or (len(shape) <= len(cap) and all(x <= y for x, y in zip(shape, cap)))
    )


@cache
def chart_count(edge, n, cap=None):
    if n == 0:
        return 1
    return sum(chart_count(edge, left, shape) for left, shape in options(edge, n, cap))


def fixed(edge, n, cap=None, level=0, prefix=()):
    """Visit each chart once in slice order without storing earlier levels."""
    if n == 0:
        yield frozenset(prefix)
        return
    for left, shape in options(edge, n, cap):
        add = tuple(
            (level, b, c)
            for c, width in enumerate(shape)
            for b in range(width)
            if (b, c) not in edge
        )
        yield from fixed(edge, left, shape, level + 1, prefix + add)


@cache
def boundary(edge):
    return tuple(t[1:] for t in generators(edge, frozenset()))


def merge(parent, x, y):
    """Identify two scalar coefficients, with 0 denoting the zero value."""
    u, v = parent[x], parent[y]
    if u != v:
        if u > v:
            u, v = v, u
        for j, w in enumerate(parent):
            if w == v:
                parent[j] = u


def local_tangent(edge, finite):
    """Kernel and restriction of Hom(I,O/I) to the overlap, weight by weight."""
    G = generators(edge, finite)
    slots = tuple(next(j for j, g in enumerate(G, 1) if g[1:] == p) for p in boundary(edge))
    relations = [
        (j, l, max(a, d), max(b, e), max(c, f))
        for (j, (a, b, c)), (l, (d, e, f)) in combinations(enumerate(G, 1), 2)
    ]
    # A kernel vector needs some finite output. An overlap image needs a
    # boundary slot with axial shift x, and the opposite slot has shift
    # y+z-x bounded below by the negative remaining length.
    weights = {(a - i, b - j, c - l) for a, b, c in finite for i, j, l in G}
    remaining = DEPTH[edge] - len(finite)
    for s in slots:
        i, j, l = G[s - 1]
        for b, c in edge:
            y, z = b - j, c - l
            weights.update((x, y, z) for x in range(-i, remaining + y + z + 1))

    def standard(a, b, c):
        return a >= 0 and ((b, c) in edge or (a, b, c) in finite)

    ker = 0
    res = {}
    for x, y, z in weights:
        # Each generator has a single scalar at this weight, or none.
        parent = [0] + [
            j if standard(a + x, b + y, c + z) else 0 for j, (a, b, c) in enumerate(G, 1)
        ]
        for j, l, a, b, c in relations:
            if parent[j] != parent[l] and standard(a + x, b + y, c + z):
                merge(parent, j, l)
        ids = tuple(parent[j] if (G[j - 1][1] + y, G[j - 1][2] + z) in edge else 0 for j in slots)
        null = len(set(parent) - {0} - set(ids))
        if null and x == y == z:
            raise ArithmeticError("Invariant punctual tangent", edge, finite, (x, y, z))
        ker += null
        if any(ids):
            res[(x, y, z)] = ids
    return ker, res


@cache
def common(left, right):
    """Rank of the intersection of the two image spaces."""
    p = [0, *range(1, len(left) + 1)]
    for row in left, right:
        seen = {0: 0}
        for j, c in enumerate(row, 1):
            merge(p, j, seen.setdefault(c, j))
    return len(set(p)) - 1


def tangent(first, second):
    # Coordinates on the other chart are (1/t,tx,ty).
    a, ls = first
    b, rs = second
    dim = a + b
    for (x, y, z), positions in ls.items():
        other = rs.get((y + z - x, y, z))
        if other:
            gain = common(positions, other)
            if gain and x == y == z:
                raise ArithmeticError("Invariant global tangent")
            dim += gain
    return dim


def edge_check(edge):
    """Test isolation and parity for every permitted pair of fixed ideals."""
    top = DEPTH[edge]
    chi = sum(b + c + 1 for b, c in edge)
    # Keep only the smaller side. Every gluing has a side of size <= top/2.
    charts = []
    n = 0
    for i in range(top + 1):
        if i <= top // 2:
            charts.append([local_tangent(edge, f) for f in fixed(edge, i)])
            rows = charts[i]
        else:
            rows = (local_tangent(edge, f) for f in fixed(edge, i))
        count = 0
        for left in rows:
            count += 1
            for j in range(min(i, top - i) + 1):
                for right in charts[j]:
                    p = tangent(left, right)
                    if (p - chi - i - j - len(edge)) % 2:
                        raise ArithmeticError("Tangent sign", edge, i, j, p)
                n += len(charts[j]) * (1 if i == j else 2)
        if count != chart_count(edge, i):
            raise ArithmeticError("Layer count", edge, i, count)
    return n


@cache
def local_series(edge):
    """Compute the one-chart coefficients, removing the ordinary free points."""
    top = DEPTH[edge]
    h = tuple(points(1, i) for i in range(top + 1))
    v = []
    for n in range(top + 1):
        v.append(chart_count(edge, n) - sum(v[n - i] * h[i] for i in range(1, n + 1)))
    return tuple(sum(v[i] * v[n - i] for i in range(n + 1)) for n in range(top + 1))


@cache
def one_leg(n, cap=None):
    """Order ideals outside the infinite axis, sliced along that axis.

    Each layer contains the axis box. Only the other boxes use up n.
    A layer with no extra boxes terminates the nonempty layers.
    """
    from branch_lines import partitions

    if n == 0:
        return 1
    result = 0
    for size in range(1, min(n + 1, sum(cap)) if cap else n + 1):
        for shape in partitions(size + 1, size + 1):
            if cap is None or (len(shape) <= len(cap) and all(i <= j for i, j in zip(shape, cap))):
                result += one_leg(n - size, shape)
    return result


@cache
def line_integral(e, n):
    """Remove two ordinary charts and insert the two ends of the line."""
    return sum(
        one_leg(u) * one_leg(v) * points(e - 2, n - u - v)
        for u in range(n + 1)
        for v in range(n + 1 - u)
    )


def term(edge, n):
    if edge == ONE and DEPTH[ONE] < n <= 21:
        return line_integral(0, n)
    return 0 if n < 0 else local_series(edge)[n]


def product(a, b, n):
    return sum(term(a, i) * term(b, n - i) for i in range(n + 1))


def curve_factor(k, d, i, C, T=0):
    """Signed factor B_i after separating ordinary points on X."""
    N = lines(k)
    n = i - P(k, d)
    if d == 2 and k in (5, 3):
        # A single conic, two simple lines, or either double staircase.
        value = (
            -C * term(ONE, n - 1)
            + comb(N, 2) * product(ONE, ONE, n - 2)
            + 2 * N * term(TWO, n - 3)
        )
        if k == 3 and n == 0:
            value += N  # elliptic residual
        return (-1) ** (P(k, d) % 2) * value
    if (k, d) != (5, 3):
        raise ValueError((k, d))
    # Elliptic residual, twisted cubic, conic with line, then the
    # three multiplicity profiles supported on lines.
    v = C * int(n == 0) - T * term(ONE, n - 1) + N * C * product(ONE, ONE, n - 2)
    v -= comb(N, 3) * sum(term(ONE, j) * product(ONE, ONE, n - 3 - j) for j in range(n - 2))
    v -= 2 * N * (N - 1) * product(ONE, TWO, n - 4)
    v -= N * (2 * term(THREE, n - 6) + term(FORK, n - 5))
    return v


if __name__ == "__main__":
    for edge, depth in DEPTH.items():
        print(edge, "through", depth, local_series(edge), flush=True)
        print(
            edge_check(edge), "pairs have isolated fixed tangent and expected parity", flush=True
        )


def separates(k, r, d, i, point_degree):
    """Ambient restriction to any such ideal plus a finite quotient.

    The function point_degree is the ordinary weighted monomial bound.
    See the projection proof in CALCULATION.md.
    """
    if not ((k == 5 and d in (2, 3)) or (k == 3 and d == 2)) or 2 * d >= k * r:
        raise ValueError((k, r, d, i))
    for chi in range(-P(k, d), i - P(k, d) + 1):
        count = i - P(k, d) - chi
        if k == 5:
            gen = max(d, chi + d * (d - 2))
        elif chi == 0:
            # Modulo the two linear forms the ideal is supported on
            # the residual graph, on which linear forms separate.
            if r < 4 or (count and (r - 1 < point_degree(k, count) or r - 4 < count - 1)):
                return False
            continue
        elif chi == 1:
            gen = 2  # conic graph
        else:
            gen = max(4, chi + 2)
        if r < gen - 1 or (count and r < gen + point_degree(k, count)):
            return False
    return True
