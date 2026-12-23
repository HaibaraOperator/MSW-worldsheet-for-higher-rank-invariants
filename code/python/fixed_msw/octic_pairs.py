"""Further incidences on the double octic. See OCTIC_PAIRS.md."""

from bounds import costs
from geometry import MODELS, P, lines, points, sign, support
from line_ideals import line_integral
from punctual import double_series


def ribbon_test(i, bound):
    """Lift a projected ribbon in stages and identify the conjugate quotient."""
    r = 10
    for degree in range(1, i - 3):
        n = i - 4 - degree
        if n < 0 or r - 2 < bound(2, n):
            raise ArithmeticError("Ordinary squares")
        # The common divisor divides the quartic of the graph contacts.
        for common in range(min(4, degree + 1) + 1):
            b = degree - common
            if b == -1 and common < 3:
                # A plane singular at two contacts is excluded separately.
                continue
            if r < b + 1 or r - 4 < common - 1 or r - b - 2 < n - 1:
                raise ArithmeticError("Projected ribbon or linear relation")
            if n <= r - 4:
                # Products with the shifted fourth-degree equation first.
                if r - 5 < n - 1:
                    raise ArithmeticError("Products on the conjugate graph")
            else:
                # Seven points on a minimal ribbon. Supply the ordinary
                # relation first, then use both coprime coefficients.
                if (
                    b not in (0, 1)
                    or r - b - 2 < bound(2, n)
                    or r - 4 < b + 1
                    or r + b - 4 < n - 1
                ):
                    raise ArithmeticError("Seven values on the ribbon")
            for h in range(n + 1):
                # h survives on the final quotient, of twist -4-common.
                if r - 4 - common >= h - 1:
                    continue
                t = h + 4 + common - r - 2
                if b not in (-1, 0) or b + 1 + n - h + t != i - r - 1 or t < 0:
                    raise ArithmeticError("Conjugate line quotient")


def tests(d, i, bound):
    r = 10
    first = r + P(2, d) + 1 - P(2, d + 1)
    b = i - first
    if (d, i) not in ((1, 14), (2, 11), (2, 12)):
        raise ValueError((d, i))
    if costs(2, r, d, i) != (("full", 0, d, 0, 0), ("full", 1, d + 1, first, 0)):
        raise ArithmeticError("More than two nonzero signatures")
    if any(max((d + 1) * r - a * d, r + a * d) >= a * r * (r - a) for a in range(1, r)) or any(
        2 * P(2, x) >= r * x for x in range(1, d + 2)
    ):
        raise ArithmeticError("Proper support or section")
    # On an ordinary generator, a miss on a full pencil requires
    # 2*(r-3) values. Otherwise it requires r+1 values on a graph.
    if i > 2 * (r - 3) or r + 1 + 2 * (r - 4) <= i or i >= 2 * (r + 1) - 4:
        raise ArithmeticError("Projected support or unique graph")
    if d == 1:
        if (
            i != 2 * (r - 3)
            or r - 3 <= 4
            or i - r - 1 > r - 7
            or b != r - 4
            or r - 2 < bound(2, b)
        ):
            raise ArithmeticError("Pencil divisor or graph restriction")
        for loss in (3, 4):
            if r - 6 < bound(2, b - loss) or b - loss > r - 7:
                raise ArithmeticError("Conic and disjoint graphs")
        if b > 6 or r - 4 < 6:
            raise ArithmeticError("Marked ribbon")
    else:
        if b > 1 or r < 5 + 4 or r - 2 < bound(2, i - 3) or i - 3 > 2 * (r - 4) + 1:
            raise ArithmeticError("Cubic generators, conic or graph products")
        if i - 4 >= 2 * (r - 2) or -2 - i <= -2 * (r + 2):
            raise ArithmeticError("Two exceptional lines or summands")
        ribbon_test(i, bound)


def pair(d, i, bound, cubic):
    """Use the ordinary marked ideals and the graph-pole presentation."""
    tests(d, i, bound)
    r = 10
    V = support(2, r, d)
    e = MODELS[2][2]
    N = lines(2)
    double = double_series(12)
    if d == 1:
        first = N * line_integral(e, i)
        upper = double
    else:
        first = sum(double[a] * points(e, i - a) for a in range(i + 1))
        upper = cubic
    total = sign(V - 1) * (V - i) * first
    excess = i - r - P(2, d) - 1 + P(2, d + 1)
    for a in range(excess + 1):
        t = excess - a
        width = support(2, r, d + 1) - a - r - 1 - t
        if width != V - i - r:
            raise ArithmeticError("Projective dimension")
        marked = sign(a) * sum(upper[j] * points(e, a - j) for j in range(a + 1))
        total += sign(width - 1) * width * marked * N * sign(t) * (t + 1)
    return total
