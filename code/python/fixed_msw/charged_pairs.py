"""Degree one by the two fixed presentations. See CHARGED_PAIRS.md."""

from bounds import costs, middle
from geometry import MODELS, P, lines, points, sign, support
from line_ideals import (
    ONE,
    curve_factor,
    line_integral,
    local_series,
    one_leg,
    separates,
)
from pair_projection import line_test


def last_line(k, r):
    if {5: 5, 3: 7, 2: 9}[k] <= r <= 10:
        return 2 * r - {5: 1, 3: 5, 2: 7}[k]
    return None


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


def last_two(k, r):
    if k == 5 and 5 <= r <= 10:
        return 2 * r - 3
    if k == 3 and 7 <= r <= 10:
        return 7 if r == 7 else r + 1
    return None


def ribbon_bound(r, c, n):
    """Test the square-ideal filtration of an arbitrary quintic ribbon."""
    if c < 3 or c + n > 2 * r + 1 or (c + n == 2 * r + 1 and r < 7):
        raise ArithmeticError("Characteristic or point budget")
    for l in range(n + 1):
        q = n - l
        degree = 4 - c - l
        # A miss coming from the quotient line. The kernel V of
        # the map to this line is generated in degree r.
        if degree + r <= -2 and (q > r - 5 or q + 2 > r):
            raise ArithmeticError("Large ribbon with excess square marks")
        if q < r:
            if q and q - 1 > r - 2:
                raise ArithmeticError("Square generators")
            continue
        # A miss on the square forces one line. The remaining length
        # fits on the moving quotient in twist r-1.
        if q == 2 * r - 2:
            # The equality case can lie on a smooth conic. Products
            # of the line generators separate it (QUINTIC_PAIRS.md).
            if q <= 10 or c != 3 or l != 0:
                raise ArithmeticError("Conic on the square")
        elif r > 5:
            line_test(5, r - 2, q)
        elif q > 2 * r - 3:
            raise ArithmeticError("Quintic equation at five points")
        if c + l > r + 1 or r - 1 + 4 - c < l - 1 or r + 2 < c - 4 or c - n <= -2 * (r + 2):
            raise ArithmeticError("Ribbon conormal and unique low quotient")


def degree_two_test(k, r, i, b, point_degree):
    """Line-supported missed functionals for smooth curves, unions or ribbons."""
    from bounds import section_gap

    if k == 5:
        # C a conic. If all linear generators are killed the residual
        # elliptic cubic evaluates. Otherwise use a single missed line.
        if i >= 3 * (r - 2) or i - (r + 1) > r - 2:
            raise ArithmeticError("Conic residual")
        line_test(k, r - 1, i)
        if r == 5:
            if i - 1 > 6:
                raise ArithmeticError("Five-point exception")
        else:
            line_test(k, r - 2, i - 1)
        for c in range(3, i + 2):
            ribbon_bound(r, c, i + 1 - c)
        # Degree three on the other ideal. At characteristic c>=2
        # the ordinary bound is c+2. The cases c=0,1 use degrees 3,2.
        for c in range(b + 1):
            degree = (3, 2)[c] if c < 2 else c + 2
            if r - 1 < degree + max(b - c - 1, 0):
                raise ArithmeticError("Marked third degree")
        if r == 5 and b > 2:
            raise ArithmeticError("Rank-five tensor on the elliptic cubic")
        return
    if k != 3 or b > 3 or section_gap(k, 3) <= 3:
        raise ArithmeticError("Sextic degree three")
    if i > r + 1 or r - 3 < point_degree(k, b):
        raise ArithmeticError("Pencil marking")
    # Elliptic residual and graph conic.
    line_test(k, r - 1, i)
    if r == 7:
        if point_degree(k, i - 1) > r - 2:
            raise ArithmeticError("Conic at rank seven")
    else:
        line_test(k, r - 2, i - 1)
    if i - 2 >= 2 * (r - 2) or point_degree(k, i - 2) > r - 2:
        raise ArithmeticError("Skew projections")
    for c in range(3, i + 1):
        n = i - c
        if point_degree(k, n) > r - 3 or n >= 2 * (r - 4) or r + 4 - c < n - 1:
            raise ArithmeticError("Sextic ribbon")


def degree_two(k, r, i, point_degree, conics, cubics, pencil):
    """Use the marked degree-three and degree-two ideals at the given charge."""
    first = r + P(k, 2) + 1 - P(k, 3)
    b = i - first
    if last_two(k, r) is None or not first <= i <= last_two(k, r):
        raise ValueError((k, r, i))
    if not middle(k, r, 2, i) or costs(k, r, 2, i) != (
        ("full", 0, 2, 0, 0),
        ("full", 1, 3, first, 0),
    ):
        raise ArithmeticError("Degree-two signatures")
    if any(2 * max(3 * r - 2 * a, r + 2 * a) >= k * a * r * (r - a) for a in range(1, r)) or any(
        2 * P(k, d) >= r * d for d in (1, 2, 3)
    ):
        raise ArithmeticError("Degree-two slopes and unit")
    degree_two_test(k, r, i, b, point_degree)
    e = MODELS[k][2]
    V = support(k, r, 2)
    first_term = (
        sign(V - 1)
        * (V - i)
        * sum(curve_factor(k, 2, j, conics) * points(e, i - j) for j in range(i + 1))
    )
    factors = [curve_factor(k, 3, j, conics, cubics) for j in range(b + 1)] if k == 5 else pencil
    second = 0
    for a in range(b + 1):
        t = b - a
        width = support(k, r, 3) - a - (r + 1 + t)
        if width != V - r - i or width <= 0:
            raise ArithmeticError("Degree-three incidence dimension")
        ideal = sign(a) * sum(factors[v] * points(e, a - v) for v in range(a + 1))
        second += sign(width - 1) * width * ideal * sign(t) * (t + 1) * lines(k)
    return first_term + second
