"""Longer neutral prefixes from the two presentations at one Hilbert polynomial.

See PAIR_PROJECTION.md. We only use the two signatures with a unit or a
pair of rigid graph lines. No external curve counts or stability changes.
"""

from bounds import costs, middle
from geometry import MODELS, lines, m, points, sign
from line_ideals import DEPTH, ONE, term


def last_neutral(k, r):
    """Final grade with both the signature and independent line tests."""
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
