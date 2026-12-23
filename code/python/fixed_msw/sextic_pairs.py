"""Further sextic incidences at d=0 and 1. See SEXTIC_PAIRS.md and SEXTIC_RIBBON.md."""

from bounds import costs, section_gap
from geometry import MODELS, P, lines, points, sign, support
from line_ideals import curve_factor, line_integral
from pair_projection import line_test


def window(r, d):
    if not 7 <= r <= 10:
        return None
    if d == 1:
        return 2 * r - 4, 2 * r - 4 + (3 if r > 7 else 0)
    if d == 0:
        return (15, 15) if r == 7 else (2 * r + 2, 2 * r + 2)
    return None


def point_test(a, n):
    """Support of a perfect quotient on the sextic projection."""
    if (
        a < 6
        or n > 2 * a + 2
        or n > 3 * (a - 2)
        or a + 2 <= 6
        or a + 2 + 2 * (a - 3) <= n
        or n // 2 > a + 1
    ):
        raise ArithmeticError("Projected support in the sextic test")
    # First nonzero sheet 1. A possible transverse direction has
    # dimension at most one and needs at least a-3.
    if n // 2 - a >= a - 3:
        raise ArithmeticError("First sheet with a transverse direction")
    if n == 2 * a + 2 and (
        2 * a + 1 != n - 1 or n - (2 * (a - 2) + 1) != 5 or n <= 12 or a + 1 <= 6
    ):
        raise ArithmeticError("A lifted conic")
    if n == 3 * (a - 2) and a - 4 < 1:
        raise ArithmeticError("Full pencil over a line")


def neutral_test(r, n, point_degree):
    point_test(r, n)
    b = n - r - 2
    c = n - 2 * r
    if b > r or b >= 2 * (r - 3) or c > 2 or r - 2 < point_degree(3, min(b, r - 1)):
        raise ArithmeticError("Ordinary part of the graph tensor")
    if b == r:
        line_test(3, r - 2, b)
    if b > 2 * (r - 4) or c > r - 6 or r - 5 < point_degree(3, c):
        raise ArithmeticError("Graph or elliptic tensor remainder")
    # Exactly the two partial images on a split pencil.
    if (b == 2 * (r - 4)) != (c == r - 6) or (c == r - 6) != (n == 3 * (r - 2)):
        raise ArithmeticError("Both pencil contacts are required")
    if c == 2 and r < 8:
        raise ArithmeticError("Two degree-two markings")
    if n == 3 * (r - 2) and (b != n - r - 2 or c != n - 2 * r or b + c != 3 * r - 14):
        raise ArithmeticError("Lengths on the two components")


def line_pair_test(r, i, point_degree):
    point_test(r - 1, i)
    b = i - r
    c = i - 2 * (r - 2)
    if i >= 2 * (r + 1) or i - r - 1 >= 2 * (r - 4) or i >= 3 * (r - 3):
        raise ArithmeticError("Two lines, residual values or whole pencil")
    if c == 2 and (i != 2 * (r - 1) or r < 8):
        raise ArithmeticError("Elliptic functional on a linear generator")
    if (
        b > r - 2
        or r - 3 < point_degree(3, b)
        or r - 3 < point_degree(3, c)
        or r - 5 < point_degree(3, c)
    ):
        raise ArithmeticError("Marked pencils or linear entries of the residual")
    if b and r - 4 < point_degree(3, b - 1):
        raise ArithmeticError("Conic and skew graphs")
    for s in range(3, b + 1):
        length = b - s
        # The sole small-weight exception is length three on the
        # full triple fibre. See the relation among the products.
        if (
            (r - 5 < point_degree(3, length) and (r, length) != (8, 3))
            or length >= 2 * (r - 6)
            or r + 2 - s < length - 1
        ):
            raise ArithmeticError("Marked sextic ribbon")
    for v in range(r - 4, b + 1):
        # Residual divisor of length v on S. Its quotient line gives
        # Hom(I_U,O_S(2+v-r)), exceptional only for a distinct graph.
        if b - v > 2 or 2 + v - r > 0 or (2 + v - r == 0 and (v != b or c != 2)):
            raise ArithmeticError("Partial image on two disjoint lines")


def third_loss(r, i, point_degree):
    """Degree one at the first ribbon pole. See SEXTIC_RIBBON.md."""
    point_test(r - 1, i)
    b = i - r
    c = i - 2 * (r - 2)
    if not (8 <= r <= 10 and c == 3 and b == r - 1):
        raise ArithmeticError("Third loss on the sextic pair")
    # The full pencil length can occur only at rank eight. There
    # the evaluation on the entire length uses the residual twist 3.
    if (
        i > 3 * (r - 3)
        or (i == 3 * (r - 3) and 2 * (r - 3) <= 4)
        or i >= 2 * r
        or i - r - 1 >= 2 * (r - 4)
        or i - 2 * (r - 1) >= 2 * (r - 6)
    ):
        raise ArithmeticError("Linear generator on the marked graph")
    # Opposite the elliptic curve we can have a three-mark pencil.
    if (
        section_gap(3, 3) <= c
        or r - 2 < point_degree(3, c)
        or r - 5 < c - 1
        or r - 3 < point_degree(3, c)
        or r - 6 < 1
    ):
        raise ArithmeticError("Cubic against a degree-two pole")
    if r - 3 < point_degree(3, b - 1) or max(b - 1 + 2, b - 2 + 4) >= 2 * (r - 2):
        raise ArithmeticError("Conic or skew pair on the complementary elliptic")
    for s in range(3, b + 1):
        marks = b - s
        if r - 4 < point_degree(3, marks) or marks >= 2 * (r - 5) or r + 3 - s < marks - 1:
            raise ArithmeticError("Ribbon evaluation")
        # At the minimum ribbon the two quadratic entries cannot
        # vanish simultaneously at all four elliptic contacts.
        cap = 7 if s == 3 else 8
        if cap + marks >= 2 * (r - 2):
            raise ArithmeticError("Ribbon against its elliptic residual")
    line_test(3, r - 3, b)
    for v in range(r - 4, b + 1):
        if b - v > 3 or 2 + v - r > 1 or (2 + v - r == 1 and v != b):
            raise ArithmeticError("Skew or repeated graph on the split pencil")


def projected(r, d, i, point_degree, conics, pencil):
    """Compute each projective contribution for pole degrees zero through three."""
    limits = window(r, d)
    if limits is None or not (limits[0] <= i <= limits[1] or (not d and i == 2 * r)):
        raise ValueError((r, d, i))
    if d and i == 2 * r - 1:
        third_loss(r, i, point_degree)
        if len(pencil) != 4:
            raise ArithmeticError("Third mark missing")
    elif d:
        line_pair_test(r, i, point_degree)
    else:
        neutral_test(r, i, point_degree)
    top = 3 if not d and i == 3 * (r - 2) else 2
    entries = tuple(
        ("full", x, x + d, x * r + P(3, d) - P(3, x) - P(3, x + d), 0) for x in range(top + 1)
    )
    if costs(3, r, d, i) != entries:
        raise ArithmeticError("Other maps")
    if (
        any(
            2 * max((d + top) * r - a * d, top * r + a * d) >= 3 * a * r * (r - a)
            for a in range(1, r)
        )
        or any(2 * P(3, y) >= r * y for y in range(1, top + d + 1))
        or section_gap(3, 3) <= 2
    ):
        raise ArithmeticError("Additional support, section or CM cubic")
    e = MODELS[3][2]
    N = lines(3)

    def factor(y, v):
        if y == 0:
            return int(v == 0)
        if y == 1:
            return N * (v + 1)
        if y == 2:
            return curve_factor(3, 2, v, conics)
        return pencil[v]

    def mass(y, v):
        if y == 1:
            return N * line_integral(e, v)
        return sum(factor(y, u) * points(e, v - u) for u in range(v + 1))

    total = 0
    for _, x, y, first, _ in entries:
        b = i - first
        width = support(3, r, y) + P(3, x) - x * r - b
        if width != support(3, r, d) - i - x * r or width <= 0:
            raise ArithmeticError("Sextic pair width")
        for t in range(b + 1 if x else 1):
            left = sign(b - t) * mass(y, b - t)
            right = sign(t) * factor(x, t)
            total += sign(width - 1) * width * left * right
    return total
