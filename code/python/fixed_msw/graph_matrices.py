"""First complementary matrix incidence with a graph in the upper row.

The filtration test for existence of a section on at least one side is
performed separately, before this case is selected in coefficients.py.
"""

from fractions import Fraction as Q
from math import comb, floor

from bounds import lift_bound, middle, primitive_bound, primitive_eval, section_gap
from geometry import P, curve_family, lines, m, sign, support
from graph_incidence import first_graph, graph_lift, larger_graph


def check_matrix(k, r, d, i, degree):
    a, j = divmod(k * r - d, k)
    b = r - a
    if j != 1 or a not in (2, 3) or i != a - 1 or b < 1 or 2 * d > k * r or not middle(k, r, d, i):
        raise ValueError((k, r, d, i))
    D = k * r - d
    # The low ideal must have a unique embedding in the support.
    if any(2 * P(k, t) >= r * t for t in range(1, d + 1)):
        raise ArithmeticError("Extra low embedding")
    if section_gap(k, D) != i:
        raise ArithmeticError("First complementary loss")
    # These are curve and primitive tests. Rank ten supplies enough
    # independent high sections to make the nonplanar test by itself.
    if a == 2:
        first_graph(k, 10, D)
        if not all(lift_bound(k, D - k, c) for c in range(i + 1)):
            raise ArithmeticError("Low cohomology on the complementary curve")
    else:
        larger_graph(k, 10, D)
        if not graph_lift(k, a):
            raise ArithmeticError("Charged canonical quotient")
    for c in range(i + 1):
        for n in range(i - c + 1):
            if (c, n) != (0, i) and not primitive_eval(k, D, c, n):
                raise ArithmeticError("Unexpected high obstruction")
    if degree(k, i) > r - 1 and (k, r, d) != (2, 4, 1):
        raise ArithmeticError("Ordinary high multiples")

    # Proper section of the complementary hull. A positive saturation
    # can occur only for b<a, and is then the line at equality.
    diff = Q(D, r) - Q(k, 2)
    if not 0 <= diff < Q(k, 2):
        raise ArithmeticError("Support degree for a proper section")
    losses = [
        support(k, r, D)
        - i
        - m(k, r - 1)
        + (r - 1) * x
        - P(k, x)
        - primitive_bound(k, D - k * (r - 1) - x)
        for x in range(floor((r - 1) * diff) + 1)
    ]
    if (
        not losses
        or losses[0] != -i
        or [x for x, v in enumerate(losses) if x and v <= 0] != ([1] if b < a else [])
    ):
        raise ArithmeticError("Positive saturation")
    if b < a and losses[1] != 0:
        raise ArithmeticError("Unequal saturation")
    if (r - 1) * diff >= k * (a - 1) or ((r - 1) * diff > 1) != (b < a) or (r - 1) * diff == 1:
        raise ArithmeticError("Support stability of the graph matrix")
    mu = -Q(k * r, 2) + Q(d, r)
    if -Q(k * a, 2) - Q(1, a) <= mu:
        raise ArithmeticError("Zero linear entry")
    if b < a and -Q(k * (2 * a - 1), 2) >= mu:
        raise ArithmeticError("Zero upper pivot")
    slope = -Q(k * (2 * a - 1), 2) - 1
    if slope > mu or (slope == mu and not 2 * d == k * r):
        raise ArithmeticError("Primitive graph kernel")
    if slope == mu:
        chi = m(k, a) - m(k, a - 1) - (2 - a)
        if r * chi >= support(k, r, d) - i:
            raise ArithmeticError("Middle primitive kernel")
    # Tangent dimension from the two fixed objects and their bases.
    s = m(k, 1)
    hom = m(k, a) - a - 1 + s + m(k, r - 1) - r + m(k, b)
    aut = 2 + m(k, a - 1) - a + (4 if b == 1 else 2 + m(k, b - 1))
    dim = hom - aut + 1
    ground, base_dim = curve_family(k, d)
    V = support(k, r, d)
    if dim != base_dim + V - 2 * i + 1:
        raise ArithmeticError("Matrix smoothing")
    # Deleted tensors with zero determinant versus the extra value
    # at a length-i divisor on the line. The line factor is included.
    pen = comb(s - 2, 2) if b == 1 else (s - 2) * (m(k, b) - m(k, b - 1) - b - 1)
    if lines(k) * pen != ground or sign(dim) != sign(base_dim + V - 1):
        raise ArithmeticError("Deleted matrix and divisor count")
    return dim
