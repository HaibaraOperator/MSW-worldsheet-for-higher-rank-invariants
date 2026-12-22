"""First complementary matrix incidence with a graph in the upper row.

The filtration test for existence of a section on at least one side is
performed separately, before this case is selected in coefficients.py.
"""

from fractions import Fraction as Q
from math import comb, floor

from bounds import lift_bound, middle, primitive_bound, primitive_eval, section_gap
from geometry import MODELS, P, curve_family, lines, m, sign, support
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


def elliptic_matrix(r):
    """Sextic, complementary degree eight at loss two.

    Use E residual to a graph. Compute the matrix quotient and add the
    missed pencil of divisors, before comparing to the high-degree count.
    """
    from graph_incidence import elliptic_pair
    from line_marks import joined, quadric_joined

    if r not in (3, 4, 5):
        raise ValueError(r)
    k, D, i = 3, 8, 2
    d, b = 3 * r - D, r - 2
    V = support(k, r, d)
    if not middle(k, r, d, i) or section_gap(k, D) != i:
        raise ArithmeticError("Complementary degree or section threshold")
    if any(2 * P(k, t) >= r * t for t in range(1, d + 1)):
        raise ArithmeticError("Additional low section")
    if (
        r - 1 < MODELS[k][3]
        or any(not primitive_eval(k, D, c, n) for c, n in ((0, 1), (1, 1)))
        or any(not lift_bound(k, D - k, c) for c in (0, 1))
    ):
        raise ArithmeticError("Complementary quotient")
    # At (cost,length)=(2,0),(1,1),(0,2) use the equality case
    # of the primitive argument on E. This test is independent of r.
    N = lines(k)
    boundary = elliptic_pair(10)
    if boundary != -20 * N:
        raise ArithmeticError("Degree-eight classification")
    if b == 2:
        joined(k, r)
    if b == 3:
        quadric_joined(k, r)

    delta = Q(D, r) - Q(k, 2)
    limit = (r - 1) * delta
    losses = [
        support(k, r, D)
        - i
        - m(k, r - 1)
        + (r - 1) * x
        - P(k, x)
        - primitive_bound(k, D - k * (r - 1) - x)
        for x in range(floor(limit) + 1)
    ]
    if (
        not 0 < delta < Q(k, 2)
        or not limit < k
        or losses != {1: [-2, 1, 0], 2: [-2, 1], 3: [-2]}[b]
    ):
        raise ArithmeticError("Proper saturation for the elliptic matrix")
    mu = -Q(k * r, 2) + Q(d, r)
    if not (
        -k - 1 > mu
        and -Q(3 * k, 2) - 2 < mu
        and ((limit > 2) == (b == 1))
        and ((-Q(3 * k, 2) < mu) == (b == 1))
    ):
        raise ArithmeticError("Stability of the elliptic pivots")
    s = m(k, 1)
    z = s - 2
    q = m(k, 2) - 4
    M = m(k, r - 1) - 2 * (r - 1)
    B = m(k, b) - m(k, b - 1)
    hom = q + s + M + m(k, b)
    aut = 2 + z + (4 if b == 1 else 2 + m(k, b - 1))
    dim = hom - aut + 1
    ground, base_dim = curve_family(k, d)
    if b == 1:
        pen = comb(z, 2)
        total = comb(s, 2) * (2 * q - z)
        base = 2 * (s - 2)
    else:
        pen = z * (B - 2 * b)
        total = s * (q - z) * (M + B)
        base = s + q - z - 2
    singular = base_dim + 1 + (V - 2 - 2 * i - 1)
    if (
        ground != pen * N
        or dim != singular + 1
        or dim != base_dim + V - 5
        or sign(dim) != sign(base_dim + V - 1)
    ):
        raise ArithmeticError("Elliptic pencil and incidence dimension")
    pivot = comb(s, 2) if b == 1 else s * (q - z)
    if total != pivot * (dim - base + 1):
        raise ArithmeticError("Dimension of the remaining entries")
    deleted = 2 * pen
    value = sign(dim) * N * (total - deleted) + sign(base_dim + V - 1) * 2 * ground
    if b > 1 and (
        M + B != support(k, r, D) - i or value != sign(support(k, r, D) - 1) * (M + B) * boundary
    ):
        raise ArithmeticError("Elliptic section count")
    return value
