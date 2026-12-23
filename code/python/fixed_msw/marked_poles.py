"""Pencil poles at fixed charge. See MARKED_POLES.md and OCTIC_POLES.md."""

from bounds import costs, section_gap
from geometry import MODELS, P, lines, m, points, sign
from line_ideals import DEPTH, ONE, curve_factor
from pair_projection import line_test, marked_ideal


def interval(k, r):
    if k == 2 and 8 <= r <= 10:
        return 2 * r - 3, 2 * r - 4 + {8: 1, 9: 3, 10: 5}[r]
    if k == 3 and 7 <= r <= 10:
        n = 2 * r + 3 - int(r == 7)
        return n, n
    return None


def point_support(k, r, n):
    # The minimum ordinary rank and the two possible higher sheets.
    if r + 2 <= k * MODELS[k][3] or r + 2 + 2 * (r - 3) <= n:
        raise ArithmeticError("Projection to an ordinary line")
    if k == 2:
        if n > 2 * r + 1 or n // 2 > 2 * (r - 4) + 1:
            raise ArithmeticError("Octic pencil projection")
        return
    if n > 2 * r + 3 or n // 2 > r + 1 or n // 3 > r - 2 or r - 3 <= 1:
        raise ArithmeticError("Transverse radical or last sheet")
    if n >= 2 * r + 2 and (
        r < 7 or 2 * r + 2 <= 12 or r + 1 <= 6 or 2 * r + 2 - (2 * (r - 2) + 1) != 5
    ):
        raise ArithmeticError("Conic lift at equality")
    if n == 2 * r + 3:
        if n <= 2 * 5 or r - 1 < 6 or n - (r + 1) > r + 2:
            raise ArithmeticError("Quadratic identity or doubled conic")
        line_test(k, r - 2, r + 2)
        line_test(k, r - 1, r + 2)


def octic_tensor(r, n, point_degree):
    """The pencil and graph tests through the first ribbon pole."""
    c = n - 2 * (r - 2)
    b = n - r - 2
    if not (9 <= r <= 10 and 3 <= c <= 5 and b <= r - 1 and b <= DEPTH[ONE]):
        raise ArithmeticError("Octic component test")
    if r - 2 < max(point_degree(2, b), point_degree(2, c)):
        raise ArithmeticError("Pencil products")
    if r - 5 < point_degree(2, c - 3) or (c == 5 and r - 8 < 1):
        raise ArithmeticError("Graph conic, skew pair or minimal ribbon")
    for v in range(r - 3, b + 1):
        if b - v > 2 or r - 5 < point_degree(2, b - v):
            raise ArithmeticError("Graph opposite a marked pencil")
        if 2 + v - r > 1 or (v == r - 1 and b != v):
            raise ArithmeticError("New ribbon quotient")
    # A section of End(F)(1) can leave the pencil only if the trace-free
    # sheet vanishes along a divisor of degree at least three. A split
    # cover has the largest possible such divisor, of degree four.
    for a in range(3, min(c, 4) + 1):
        unknowns = 2 * (a - 2)
        allowed = 4 - a
        if 7 < a - 1 or a - unknowns + 1 <= allowed:
            raise ArithmeticError("Normal derivatives may lose rank")
    if c - 1 > 4:
        raise ArithmeticError("Sheet translations on the marked divisor")


def projection_test(k, r, n, point_degree):
    marks = n - k * (r - 2)
    if k == 2 and marks >= 3:
        octic_tensor(r, n, point_degree)
        return
    # Without a linear equation use section_gap. With one the
    # primitive non-unit class is possible already at loss three.
    if marks > (2 if k == 2 else 1) or min(section_gap(k, k), 3) <= marks:
        raise ArithmeticError("New pencil type")
    # A graph against the entire pencil over the pole.
    b = n - r - 2
    if b > DEPTH[ONE] or r - 2 < point_degree(k, min(b, r - 1)):
        raise ArithmeticError("Linear multipliers on a graph")
    if k == 2:
        if b > r - 4 or b >= r - 2:
            raise ArithmeticError("Residual graph or unrelated pencil")
    else:
        if b > r + 1 or b >= 2 * (r - 3) or b >= 2 * (r - 2):
            raise ArithmeticError("Residual elliptic or unrelated pencil")
        if b >= r:
            line_test(k, r - 2, b)
        if b == r + 1 and (r < 8 or r - 1 < 6):
            raise ArithmeticError("Only a separate graph can cause the last miss")
        c = n - 2 * r
        # Elliptic ideal against pencil, also at the exceptional triple fibre.
        if c > 3 or r - 2 < point_degree(k, c) or r - 5 < c - 1:
            raise ArithmeticError("Elliptic generators against the pencil")
        if r < 6 + point_degree(k, c - 1) or r - 2 <= 2 + c - 1:
            raise ArithmeticError("Other graph-conic pole or contact")
        if c == 3 and (r - 5 < 3 or r - 6 < 1):
            raise ArithmeticError("Minimal ribbon")
    if marks >= 0 and r - 2 < point_degree(k, marks):
        raise ArithmeticError("Pencil ideal against pencil")


def projected(k, r, n, point_degree, conics, pencil):
    extent = interval(k, r)
    if extent is None or not extent[0] - 1 <= n <= extent[1]:
        raise ValueError((k, r, n))
    point_support(k, r, n)
    projection_test(k, r, n, point_degree)
    top = k - int(n < k * (r - 2))
    entries = tuple(("full", x, x, r * x - 2 * P(k, x), 0) for x in range(top + 1))
    if costs(k, r, 0, n) != entries:
        raise ArithmeticError("Competing maps")
    if any(2 * top >= k * a * (r - a) for a in range(1, r)) or any(
        2 * P(k, x) >= r * x for x in range(1, top + 1)
    ):
        raise ArithmeticError("Slope or section")
    e = MODELS[k][2]
    N = lines(k)
    V = m(k, r)
    total = sign(V - n - 1) * (V - n) * sign(n) * points(e, n)
    for _, x, _, first, _ in entries[1:]:
        b = n - first
        width = V - n - r * x
        if width != V - 2 * (r * x - P(k, x)) - b or width <= 0:
            raise ArithmeticError("Two marked curves")
        if x == 1:
            for j in range(b + 1):
                t = b - j
                total += (
                    sign(width - 1)
                    * width
                    * sign(j)
                    * N
                    * marked_ideal(e, j)
                    * sign(t)
                    * N
                    * (t + 1)
                )
        else:
            factor = pencil if x == k else [curve_factor(k, x, j, conics) for j in range(b + 1)]
            if b >= len(factor):
                raise ArithmeticError("Incomplete pole factors")
            for j in range(b + 1):
                t = b - j
                ideal = sign(j) * sum(points(e, j - u) * factor[u] for u in range(j + 1))
                pole = sign(t) * factor[t]
                total += sign(width - 1) * width * ideal * pole
    return total
