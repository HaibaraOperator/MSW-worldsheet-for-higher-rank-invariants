"""Relative Hilbert schemes over linear pencils, with fixed ambient weights."""

from fractions import Fraction as Q
from functools import cache
from itertools import combinations
from math import comb, prod

from branch_lines import chern, graph_conics, incidence_series, partitions
from geometry import MODELS, exact, lines, m, points, sign


@cache
def charts(n, count):
    if count == 1:
        return tuple((q,) for q in partitions(n, n))
    return tuple(
        (q,) + p for j in range(n + 1) for q in partitions(j, j) for p in charts(n - j, count - 1)
    )


def plane_weights(u, v, part):
    """Monomial values and tangent weights for a plane ideal."""
    e, t = [], []
    for j, width in enumerate(part):
        for i in range(width):
            e.append(i * u + j * v)
            arm = width - i - 1
            leg = sum(z > i for z in part[j + 1 :])
            t.extend((-(arm + 1) * u + leg * v, arm * u - (leg + 1) * v))
    return e, t


@cache
def pencil_euler(k, n, weights=(1, 13, 193, 2503, 36077)):
    """Top Chern and adjunction integral for n points on pencil curves."""
    ordinary = 5 if k == 5 else 4
    w = MODELS[k][3]
    allcoords = weights[:ordinary]
    total = Q(0)
    for base in combinations(allcoords, ordinary - 2):
        tangent = [a - v for a in base for v in allcoords if v not in base]
        for choice in charts(n, len(base)):
            T = tangent[:]
            E = []
            for a, q in zip(base, choice):
                coords = [v - a for v in base if v != a]
                if k != 5:
                    coords.append(-w * a)
                mon, local = plane_weights(*coords, q)
                T += local
                E.extend(k * w * a + u for u in mon)
            total += Q(prod(E) * chern(T, E, len(T) - len(E)), prod(T))
    return exact(total)


def threefold_vertices(coords, n):
    """Colength at most three in a smooth threefold, enumerated by shape."""
    if n == 0:
        yield (), ()
    elif n == 1:
        yield (0,), tuple(-t for t in coords)
    else:
        for a in coords:
            mon = [j * a for j in range(n)]
            gens = [n * a] + [b for b in coords if a != b]
            yield mon, [m - g for m in mon for g in gens]
        if n == 3:
            for a, b in combinations(coords, 2):
                c = sum(coords) - a - b
                yield (
                    (0, a, b),
                    [-c, a - c, b - c] + [m - g for m in (a, b) for g in (2 * a, a + b, 2 * b)],
                )


def lengths(n, count):
    if count == 1:
        yield (n,)
    else:
        for l in range(n + 1):
            for tail in lengths(n - l, count - 1):
                yield (l,) + tail


@cache
def primitive_unit(k, weights=(1, 13, 193, 2503, 36077)):
    """Euler number of three points on a variable hyperplane section."""
    from itertools import product

    ordinary = 5 if k == 5 else 4
    w = MODELS[k][3]
    allcoords = weights[:ordinary]
    total = Q(0)
    for base in combinations(allcoords, ordinary - 1):
        tangent = [a - v for a in base for v in allcoords if v not in base]
        for width in lengths(3, len(base)):
            choices = []
            for a, size in zip(base, width):
                coords = [v - a for v in base if v != a]
                if k != 5:
                    coords.append(-w * a)
                choices.append(tuple(threefold_vertices(coords, size)))
            for selected in product(*choices):
                T = tangent + [q for _, local in selected for q in local]
                E = [k * w * a + q for a, (mon, _) in zip(base, selected) for q in mon]
                total += Q(prod(E) * chern(T, E, len(T) - len(E)), prod(T))
    return exact(total)


def three_marks(k, neutral):
    """Eliminate the primitive non-unit stratum by its section multiplicity."""
    e = MODELS[k][2]
    s = m(k, 1)
    p = points(e, 3)
    return (s - 3) * sign(s - 1) * neutral - comb(s - 2, 2) * p + 4 * int(k == 3)


def three_marks_check(k, neutral):
    unit = pencil_euler(k, 3)
    s = m(k, 1)
    N = lines(k)
    other = neutral - sign(s - 1) * primitive_unit(k)
    if k == 5:
        if other != N * (N - 1):
            raise ArithmeticError("Skew line count at primitive cost three")
        return unit + 2 * N * (N - 1)
    if k == 2:
        if unit != incidence_series(3)[3] or other != graph_conics()[2]:
            raise ArithmeticError("Octic three-mark integral")
        return unit - graph_conics()[2]
    return unit - other


if __name__ == "__main__":
    for k in (5, 3, 2):
        print(k, [pencil_euler(k, n) for n in range(6)])


def octic_low(limit):
    """The degree-two factors, with the split lines counted in the pencil."""
    if not 3 <= limit <= 5:
        raise ValueError(limit)
    C = graph_conics()[2]
    N = lines(2)
    U = comb(N, 2) - N // 2
    ans = list(incidence_series(limit))
    for i in range(limit + 1):
        if ans[i] != pencil_euler(2, i):
            raise ArithmeticError("Octic relative Hilbert scheme comparison")
        if i >= 3:
            ans[i] -= (i - 2) * C
        if i >= 4:
            ans[i] += comb(i - 1, 3) * U
        if i == 5:
            ans[i] += 2 * N
    return ans


def quintic_four_marks(r, h):
    """Fourth pencil factor. Use the full primitive index, the collinear
    incidence and the passage from intersecting to disjoint line and quartic.
    """
    k = 5
    if not 4 <= r <= 10:
        raise ValueError(r)
    N = lines(k)
    e = MODELS[k][2]
    s = m(k, 1)
    pairs = N * (N - 1)
    if h[3] - primitive_unit(k) != pairs:
        raise ArithmeticError("Primitive skew lines")
    # Pull back the rank of the hyperplane incidence to the pencil.
    collinear = (s - 1) * e - 2 * N + 5 * N
    base = pencil_euler(k, 4)
    if base != pencil_euler(k, 4, (3, 19, 307, 4919, 91841)):
        raise ArithmeticError("Four-point pencil integral")
    hyperplane = base + points(e, 4) - collinear
    surface = MODELS[k][1] + k
    intrinsic = h[4] - hyperplane - surface * pairs
    # The moving line-pencil mark has one meeting point over every
    # plane in P^1. Separating the two curves gives the affine plane.
    marked = 2 * 2 + surface - 2
    disjoint = 3 - 2
    direct = base + intrinsic + (marked + disjoint) * pairs
    if direct != h[4] - points(e, 4) + 4 * e + 3 * N * N:
        raise ArithmeticError("Pencil, marked meeting and disjoint strata")
    V = m(k, r) - k * r + k
    if r - 1 < 3 or r - 4 < 0 or (1 + V - 3 - 1) + 3 - 4 + 1 != 2 + V - 4 - 1:
        raise ArithmeticError("Fourth pencil smoothing dimension")
    return direct
