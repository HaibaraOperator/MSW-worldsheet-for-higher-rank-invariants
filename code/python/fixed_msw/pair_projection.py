"""Longer neutral prefixes from presentations at one Hilbert polynomial.

See PAIR_PROJECTION.md and TWO_PAIRS.md. No external curve indices.
"""

from math import comb

from bounds import costs, middle
from geometry import MODELS, P, curve_family, lines, m, points, sign, support
from line_ideals import DEPTH, ONE, term


def last_neutral(k, r):
    """Final grade using only point ideals and pairs of lines."""
    if not {5: 4, 3: 6, 2: 9}[k] <= r <= 10:
        return None
    if (k, r) == (3, 6):
        return 10
    return 2 * r + {5: 1, 3: -1, 2: -5}[k]


def line_test(k, r, n):
    """A function on a finite quotient killing degree-r values lies on a graph."""
    if n > 2 * r + 1:
        raise ArithmeticError("The ordinary circuit need not be collinear")
    # For the ordinary coordinates alone, pass to the residual of a
    # hyperplane through a length-two scheme. A second cut containing
    # the resulting line would leave at most r points.
    for a in range(2, r + 1):
        if 2 * a + 1 - 2 > 2 * (a - 1) + 1 or 2 * a + 1 - (a + 1) >= a + 1:
            raise ArithmeticError("Ordinary residual induction")
    if k == 5:
        if r + 2 <= 5:
            raise ArithmeticError("Line not forced onto the quintic")
        return
    w = MODELS[k][3]
    if n >= k * (r - 2) or n >= 2 * r or r + 2 <= k * w:
        raise ArithmeticError("Pencil or residual component")
    for j in range(1, k):
        # The first nonzero sheet component pairs j+1 copies of
        # a quotient of dimension at least r-w*j+2.
        if r < w * j or (j + 1) * (r - w * j + 2) <= n:
            raise ArithmeticError("Sheet component may survive alone")
        # For an ordinary linear form l vanishing on the projected
        # line, l times the ordinary space lies in its pairing radical.
        if r - 1 < w * j or (r + 2) + 2 * (r - w * j + 1) <= n:
            raise ArithmeticError("Nonzero residual transverse to the projected line")


def marked_test(k, r, b, point_degree):
    """Tensor evaluation of a mark of length at most b, even on the diagonal."""
    w = MODELS[k][3]
    if r < k * w - 1 or r < 2 * w or b > DEPTH[ONE]:
        raise ArithmeticError("Restriction to the unmarked graph or chart size")
    for length in range(1, b + 1):
        if r - w - 1 < point_degree(k, length):
            raise ArithmeticError("Multiples of ordinary generators")
        if k == 3 and length >= 2 * (r - 2 * w):
            raise ArithmeticError("Elliptic residual")
        if k == 2 and length > r - 2 * w + 1:
            raise ArithmeticError("Conjugate graph")


def marked_ideal(e, length):
    """Integral divided by the sign, per graph. Use the finite local ideal lists."""
    return sum(term(ONE, i) * points(e, length - i) for i in range(length + 1))


def neutral(k, r, n, point_degree):
    """Combine the unit and two-graph projective choices after cancellation."""
    top = last_neutral(k, r)
    b = n - r - 2
    if top is None or n > top or b < 0:
        raise ValueError((k, r, n))
    if (
        not middle(k, r, 0, n)
        or costs(k, r, 0, n) != (("full", 0, 0, 0, 0), ("full", 1, 1, r + 2, 0))
        or any(2 * r >= k * a * r * (r - a) for a in range(1, r))
    ):
        raise ArithmeticError("More than two signatures or proper support")
    line_test(k, r, n)
    marked_test(k, r, b, point_degree)
    V = m(k, r)
    e = MODELS[k][2]
    unit = sign(V - n - 1) * (V - n) * sign(n) * points(e, n)
    pair = 0
    for length in range(b + 1):
        t = b - length
        width = V - (r + 1 + length) - (r + 1 + t)
        if width != V - n - r or width <= 0:
            raise ArithmeticError("Two-graph width")
        first = sign(length) * marked_ideal(e, length)
        second = sign(t) * (t + 1)
        pair += sign(width - 1) * width * first * second
    return unit + lines(k) ** 2 * pair


def double_limit(k, r):
    """Last neutral grade with a degree-two pair covered by TWO_PAIRS.md."""
    if not {5: 5, 3: 7, 2: 8}[k] <= r <= 10:
        return None
    return 2 * r - 2 * P(k, 2) + int(k == 5 or (k == 3 and r >= 8))


def double_test(k, r, n, point_degree):
    """Check support, ordinary functionals and both tensor restrictions."""
    n2 = 2 * r - 2 * P(k, 2)
    b = n - r - 2
    if (k, r, n) == (2, 7, 10):
        # Overlap with the rank-seven contact and map calculation.
        from octic_seven import missed, signatures

        signatures()
        missed()
    else:
        top = double_limit(k, r)
        if top is None or not n2 <= n <= top:
            raise ValueError((k, r, n))
        if costs(k, r, 0, n) != (
            ("full", 0, 0, 0, 0),
            ("full", 1, 1, r + 2, 0),
            ("full", 2, 2, n2, 0),
        ):
            raise ArithmeticError("Another signature at the degree-two pair")
    if (
        b > DEPTH[ONE]
        or any(4 >= k * a * (r - a) for a in range(1, r))
        or any(2 * P(k, x) >= r * x for x in (1, 2))
    ):
        raise ArithmeticError("Proper subsupport, competing section or line chart")
    if k == 5:
        # Residual of a length-three cut or a length-five conic cut.
        if (
            r < 5
            or n > 2 * r + 3
            or n - 3 > 2 * (r - 1) + 2
            or n - 5 > 2 * (r - 2) + 2
            or 2 * r + 2 <= 10
            or r + 1 <= 5
            or n >= 2 * (r + 2)
        ):
            raise ArithmeticError("Quintic circuit bound")
        # At the longest mark the exceptional quotient lies on a second line.
        if b > r + 1 or (b == r + 1 and r - 1 < 4):
            raise ArithmeticError("Quintic tensor restriction")
        return
    w = MODELS[k][3]
    if (
        n > 2 * r + 1
        or r + 2 <= k * w
        or n // 2 != r - w + 2
        or r - w < 1
        or any(r + 2 + 2 * (r - w * j + 1) <= n for j in range(1, k))
    ):
        raise ArithmeticError("Ordinary projection of a functional")
    if k == 3:
        if 3 * (r - 2) <= n or b >= 2 * (r - 4) or r < 7 or b > r - 1:
            raise ArithmeticError("Triple sheet or elliptic remainder")
        if point_degree(k, min(r - 2, b)) > r - 3:
            raise ArithmeticError("Short sextic quotient")
        if b == r - 1:
            line_test(k, r - 3, b)
    else:
        # Two linear generators first, then the conjugate graph.
        if b != r - 6 or r - 2 < point_degree(k, b) or r - 5 < b - 1 or n != 2 * (r - 2):
            raise ArithmeticError("Split pencil restriction")


def double_neutral(k, r, n, point_degree, conics=0):
    """Three presentations. Mark a degree-two pair at most once."""
    double_test(k, r, n, point_degree)
    V = m(k, r)
    N = lines(k)
    e = MODELS[k][2]
    b = n - r - 2
    c = n - 2 * r + 2 * P(k, 2)
    G, dim = curve_family(k, 2)
    if dim % 2 or c not in (0, 1) or (c and k == 2):
        raise ArithmeticError("Degree-two base and loss")
    unit = sign(V - n - 1) * (V - n) * sign(n) * points(e, n)
    width = V - n - r
    graphs = 0
    for a in range(b + 1):
        t = b - a
        graphs += (
            sign(width - 1) * width * N * N * sign(a) * marked_ideal(e, a) * sign(t) * (t + 1)
        )
    # Signed integrals of the two individual ideals. An extra CM curve
    # at loss one is a disjoint union on X5 and a graph conic on X6.
    left = [G]
    right = [G]
    if c:
        if k == 3 and conics <= 0:
            raise ArithmeticError("Missing rank-one sextic input")
        extra = comb(N, 2) if k == 5 else conics
        curve_euler = -2 * P(k, 2)
        left.append(extra - G * (e + curve_euler))
        right.append(extra - G * curve_euler)
    width2 = 2 * support(k, r, 2) - V - c
    if width2 != V - n - 2 * r or width2 <= 0:
        raise ArithmeticError("Degree-two width")
    curves = sign(width2 - 1) * width2 * sum(left[a] * right[c - a] for a in range(c + 1))
    return unit + graphs + curves
