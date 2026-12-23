"""Degree one by the two fixed presentations. See CHARGED_PAIRS.md."""

from functools import cache

from bounds import costs, middle
from branch_lines import partitions
from geometry import MODELS, P, lines, points, sign, support
from line_ideals import ONE, curve_factor, local_series, separates
from pair_projection import line_test


def last_line(k, r):
    if {5: 5, 3: 7, 2: 9}[k] <= r <= 10:
        return 2 * r - {5: 1, 3: 5, 2: 7}[k]
    return None


@cache
def one_leg(n, cap=None):
    """Order ideals outside the infinite axis, sliced along that axis.

    Each layer contains the axis box. Only the other boxes use up n.
    A layer with no extra boxes terminates the nonempty layers.
    """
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


def verify_leg(n):
    for u in range(n + 1):
        if one_leg(u) != sum(points(1, v) for v in range(u + 1)):
            raise ArithmeticError("One-leg partition layers", u)
    for u, value in enumerate(local_series(ONE)):
        if line_integral(0, u) != value:
            raise ArithmeticError("Graph ideals and transverse chart counts", u)
    return one_leg(n)


def line_residue(k, r, i, point_degree):
    """A missed direction on a quotient of I_R is supported on one graph."""
    if i > last_line(k, r):
        raise ValueError((k, r, i))
    w = MODELS[k][3]
    # Multiples of the linear generators, each in weight r-1.
    line_test(k, r - 1, i)
    if r < k * w - 1 or 2 * (r + 1) - (4 if k == 2 else 0) <= i:
        raise ArithmeticError("Tensor restriction or uniqueness")
    if k == 5:
        return
    # After the ordinary generators only the elliptic residual or
    # the conjugate line survives. Test multiplication by a graph equation.
    remaining = max(0, i - r - 1)
    if k == 3 and (i >= 2 * (r - w) or remaining and r - 2 * w < point_degree(k, remaining)):
        raise ArithmeticError("Sextic remainder")
    if k == 2 and (remaining > r - 2 * w + 1 or r - w + 2 <= 4):
        raise ArithmeticError("Octic remainder")


def tensor_test(k, r, b, point_degree):
    """Higher cohomology of a marked degree-two ideal tensored with I_U."""
    w = MODELS[k][3]
    if k in (3, 5):
        if r - k * w < int(k == 3) or any(
            not separates(k, twist, 2, loss, point_degree)
            for loss in range(b + 1)
            for twist in range(r - w, r + 1)
        ):
            raise ArithmeticError("Line relations on the curve and marks")
        return
    # Degree two on the octic. For a pencil first lift the linear
    # generators and evaluate I_U(r-1) on their individual cyclic modules.
    if b > 5 or r < 9 or r - 2 < point_degree(k, b) or b > r - 4:
        raise ArithmeticError("Pencil and residual line")
    for a in (3, 4):
        length = b - a
        if length > 0 and (r - w - 2 < point_degree(k, length) or r - 2 * w < length - 1):
            raise ArithmeticError("Conics or two disjoint graphs")
    if b == 5 and r - 2 * w < 0:
        raise ArithmeticError("Minimal ribbon")


def line(k, r, i, point_degree, conics):
    """The two fixed polynomial contributions, including all line quotients."""
    first = r - P(k, 2)
    b = i - first
    if b < 0 or last_line(k, r) is None or i > last_line(k, r):
        raise ValueError((k, r, i))
    if not middle(k, r, 1, i) or costs(k, r, 1, i) != (
        ("full", 0, 1, 0, 0),
        ("full", 1, 2, first, 0),
    ):
        raise ArithmeticError("More than the unit and the two-curve signature")
    if any(2 * max(2 * r - a, r + a) >= k * a * r * (r - a) for a in range(1, r)) or any(
        2 * P(k, d) >= r * d for d in (1, 2)
    ):
        raise ArithmeticError("Proper support or extra unit")
    line_residue(k, r, i, point_degree)
    tensor_test(k, r, b, point_degree)
    V = support(k, r, 1)
    e = MODELS[k][2]
    N = lines(k)
    first_term = sign(V - i - 1) * (V - i) * sign(i) * N * line_integral(e, i)
    if k == 2:
        from punctual import double_series

        factors = double_series(5)
    else:
        factors = [curve_factor(k, 2, u, conics) for u in range(b + 1)]
    second = 0
    for a in range(b + 1):
        t = b - a
        width = support(k, r, 2) - a - (r + 1 + t)
        if width != V - r - i or width <= 0:
            raise ArithmeticError("Two-curve incidence dimension")
        ideal = sign(a) * sum(factors[v] * points(e, a - v) for v in range(a + 1))
        second += sign(width - 1) * width * ideal * sign(t) * (t + 1) * N
    return first_term + second
