"""Neutral primitive incidence at six marks. See SIX.md for the geometry.

The direct numerical test builds rectangular blocks of the three multiplication
matrices. It compares the dimensions on both sides of the deleted zero-support
locus without any point weights as inputs.
"""

from functools import cache
from itertools import product
from math import comb

from bounds import minimal_gap, one_mark_test
from five_points import rank
from geometry import P, m, points, support
from line_ideals import generators, neighbours


@cache
def boxes(n):
    if n == 1:
        return (frozenset({(0, 0, 0)}),)
    return tuple(sorted({p | {x} for p in boxes(n - 1) for x in generators((), p)}, key=sorted))


@cache
def shifts(B):
    ids = {a: i for i, a in enumerate(sorted(B))}
    return tuple(tuple(ids.get(neighbours(*a)[j]) for a in sorted(B)) for j in range(3))


@cache
def blocks(source, target):
    """Hom, frame changes, commuting off-diagonals and extension parameters."""
    x, y = shifts(source), shifts(target)
    a, b = len(source), len(target)
    n = a * b
    maps = []
    for i, j in product(range(b), range(a)):
        col = [0] * (3 * n)
        for t in range(3):
            u = y[t][i]
            if u is not None:
                col[t * n + u * a + j] += 1
            if j in x[t]:
                col[t * n + i * a + x[t].index(j)] -= 1
        maps.append(col)
    basis = rank(maps)
    derivatives = []
    for k, col in product(range(3), maps):
        out = [0] * (3 * n)
        for t in range(3):
            if k != t:
                j = 3 - k - t
                sign = 1 if (t - k) % 3 == 1 else -1
                out[j * n : (j + 1) * n] = [sign * q for q in col[t * n : (t + 1) * n]]
        derivatives.append(out)
    commuting = 3 * n - rank(derivatives)
    if commuting < basis:
        raise ArithmeticError("Rectangular commutators")
    return n - basis, basis, commuting, commuting - basis


@cache
def compare():
    """All positive splits through total length six in three variables."""
    for n in range(1, 7):
        if len(boxes(n)) != points(1, n):
            raise ArithmeticError("Point count", n)
    checked = 0
    for n in range(2, 7):
        for v in range(1, n):
            z = n - v
            for W, Z in product(boxes(v), boxes(z)):
                h, b, c, j = blocks(W, Z)
                H, B, C, J = blocks(Z, W)
                if c != C or j - J != h - H:
                    raise ArithmeticError("Off-diagonal dimensions", W, Z)
                # Retain the same unknown integral on both matrix axes.
                # The remaining split factors are affine in U.
                for U in (430, 700):
                    positive = U - 2 * z + (z - h) - b
                    removed = (v - H) - B
                    if positive - removed != U - n:
                        raise ArithmeticError("High fibre cancellation")
                checked += 1
    return checked


def neutral_dimensions(k):
    if k == 5:
        # The three rows and columns in the quintic determinantal chart.
        source = (3, 3, 4)
        target = (1, 2, 2)

        def hom(a, b):
            return sum(comb(t - u + 3, 3) for t in a for u in b if t >= u)

        net = hom(source, target) - hom(source, source) - hom(target, target) + 1
        return net == 51 and net + 4 == comb(8, 3) - 1
    if k == 3:
        # Quadratic matrix over the plane in the sextic calculation.
        net = 9 * comb(4, 2) - 8
        forms = sum(comb(i + 2, 2) for i in (2, 4, 6))
        return net == 46 and net + 3 == forms
    return False


def six(k, r, d, degree):
    if k not in (5, 3) or r != 10 or d != 5 * k:
        return False
    if not neutral_dimensions(k) or minimal_gap(k, d) <= 6 or not one_mark_test(k, r, d, 6):
        return False
    if degree(k, 6) > 5 or not compare():
        return False
    L = m(k, 1) + P(k, d) - d
    U = support(k, r, d)
    return L > 6 and U == L + m(k, 9)
