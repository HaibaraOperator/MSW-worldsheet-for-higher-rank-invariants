"""Quintic neutral and charged terms. See QUINTIC_PAIRS.md and SKEW_PAIRS.md."""

from bounds import costs
from charged_pairs import ribbon_bound
from geometry import MODELS, P, lines, points, sign, support
from line_ideals import curve_factor, line_integral


def window(r, d):
    """Inclusive losses covered in the two notes."""
    if not 5 <= r <= 10:
        return None
    if d == 0:
        return 2 * r + 4, 2 * r + 4
    if d == 1:
        return 2 * r, 2 * r + 2 - int(r == 5)
    if d == 2:
        return 2 * r - 2, 2 * r - 2 + min(2, r - 5)
    if d == 3 and r >= 6:
        return r + 1, r + 1
    return None


def circuit(a, n):
    """Ordinary generator with a missed functional on at most 2a+3 values."""
    if a < 4 or n > 2 * a + 3 or a + 2 <= 5 or 2 * a + 2 < 10:
        raise ArithmeticError("Conic bound or ambient containment")
    if n - 3 > 2 * (a - 1) + 2 or n - 5 > 2 * (a - 2) + 2 or n >= 2 * (a + 2):
        raise ArithmeticError("Hyperplane or conic residual")
    if 2 * a + 2 == 10 and (a + 1 <= 4 or n - 10 > 1 or 4 * 5 - 4 <= 10):
        raise ArithmeticError("Ambient quintic at ten values")


def cubic_test(r, i):
    """Surjectivity for all degree-three ideals of characteristic i."""
    if r < 6 or i > r + 1 or i > 2 * (r - 3) + 1:
        raise ArithmeticError("Cubic linear and quadratic generators")
    for c in range(2, i + 1):
        n = i - c
        if r < c - 1 or (n and r - c < n - 1):
            raise ArithmeticError("Surplus cubic marks")
        if c >= 4 and (r - 1 < 2 or r + 4 - (c - 1) < 0):
            raise ArithmeticError("Ribbon plus disjoint line")
        if c == 5 and min(c - 1, r) - 5 < -1:
            raise ArithmeticError("Squared ideal")
        # Curvilinear triple line. a is the degree of the first free
        # layer, t the torsion length. Test the two conormal lifts.
        for a in range(1, (c - 3) // 3 + 1):
            t = c - 3 - 3 * a
            j = c - 1
            if t < 0 or j < 5 or j + 2 - a - t < -1 or j + 3 - a < -1:
                raise ArithmeticError("Triple line regularity")


def skew_tests(r, d, i, b, c):
    """The boundary length 2a+4 in SKEW_PAIRS.md."""
    a = r - d
    if a < 5 or i != 2 * a + 4 or c != 2 or b != r + 2 - d:
        raise ArithmeticError("Not the last two-loss pair")
    # A cut through three values leaves a line or conic in degree a-1.
    # A conic through five has the same property in degree a-2 for a>=6.
    circuit(a - 1, i - 3)
    if a == 5:
        if i - 6 > 2 * (a - 2) + 2 or i - 9 > 2 * (a - 3) + 1 or i >= 3 * a:
            raise ArithmeticError("Plane cubic at fourteen values")
    elif i - 5 > 2 * (a - 2) + 3:
        raise ArithmeticError("Conic residual")
    if (
        i - (a + 1) > 2 * (a - 1) + 1
        or i // 2 > a + 2
        or a - 5 < -1
        or i - 2 * a >= a
        or i - (2 * a - 2) > 2 * (a - 2) + 1
    ):
        raise ArithmeticError("Long line or residual to the second conic")
    if d == 0:
        if b > 2 * (r - 2) + 1 or b >= 2 * r or r - 4 < c - 1:
            raise ArithmeticError("Marked line or degree-two tensor")
        return
    if 2 - i <= -2 * r - 4 or r - 5 < 1 or r - 5 < c - 1:
        raise ArithmeticError("Line quotient or cubic against conic")
    if b > 2 * (r - 2) + 1 or b >= 3 * (r - 3) or b - r > 3 * (r - 4) - 1:
        raise ArithmeticError("Conic against graph")
    if b - 1 > 2 * (r - 3) + 1 or b - 1 >= 2 * (r - 1):
        raise ArithmeticError("Skew lines against graph")
    for chi in range(3, b + 2):
        marks = b + 1 - chi
        if marks > r - 1 or (marks == r - 1 and chi != 3) or r + 3 - chi < marks - 1:
            raise ArithmeticError("Ribbon against graph")


def tests(r, d, i):
    """Bound the generators, proper supports and allowed pair signatures."""
    interval = window(r, d)
    if interval is None or i > interval[1] or i < (r - 1 if d == 3 else interval[0]):
        raise ValueError((r, d, i))
    top = 1 if d == 3 else 2
    entries = tuple(
        ("full", x, d + x, r * x + P(5, d) - P(5, x) - P(5, d + x), 0) for x in range(top + 1)
    )
    if costs(5, r, d, i) != entries:
        raise ArithmeticError("Competing map at the next quintic pair")
    if any(
        2 * max((d + top) * r - a * d, top * r + a * d) >= 5 * a * r * (r - a) for a in range(1, r)
    ) or any(2 * P(5, x) >= r * x for x in range(1, d + top + 1)):
        raise ArithmeticError("Slope or extra unit")
    b = i - entries[1][3]
    c = i - entries[-1][3]
    if d <= 1 and c == 2:
        skew_tests(r, d, i, b, c)
    elif d == 1:
        circuit(r - 1, i)
        if b > r or r - 1 < 4 or c > 1 or (c and r < 3 + 2):
            raise ArithmeticError("Line plus a cubic and conic")
    elif d == 2:
        if i >= 3 * (r - 2) or b > r or c > 2 or r < c + 5:
            raise ArithmeticError("Conic and quartic")
        if i <= 2 * r - 1:
            if i - (r + 1) >= 3 * (r - 3):
                raise ArithmeticError("Remainder on the elliptic cubic")
        else:
            circuit(r - 1, i)
        # The skew lines have one fewer mark. At most one graph fits.
        if i - 1 > 2 * (r - 2) + 1:
            circuit(r - 2, i - 1)
        if i - 1 >= 2 * r or r < 5:
            raise ArithmeticError("Skew-line uniqueness")
        for chi in range(3, i + 2):
            ribbon_bound(r, chi, i + 1 - chi)
        # Twisting the degree-three ideal by r-1 suffices at loss b<=r.
        if r == 5 and (b > 3 or b > 2 * (r - 1 - 3) + 1):
            raise ArithmeticError("Rank-five elliptic residual")
        if b == r:
            cubic_test(r - 1, b)
    else:
        if b > 2 or r - 1 < 4 + b - 1:
            raise ArithmeticError("Quartic tensor")
        cubic_test(r, i)
    return entries


def next_charged(r, d, i, conic, cubic, quartic, dual):
    """Add the signed integrals over the independently recovered presentations."""
    entries = tests(r, d, i)
    e = MODELS[5][2]
    V = support(5, r, d)
    N = lines(5)
    answer = 0
    for _, x, y, first, _ in entries:
        b = i - first
        if x == 0:
            poles = [1]
        elif x == 1:
            poles = [(-1) ** t * N * (t + 1) for t in range(b + 1)]
        else:
            poles = [(-1) ** t * dual[t] for t in range(b + 1)]
        width = V - i - r * x
        if width != support(5, r, y) + P(5, x) - r * x - b or width <= 0:
            raise ArithmeticError("Projective width")
        for t, second in enumerate(poles):
            a = b - t
            if y == 0:
                mass = points(e, a)
            elif y == 1:
                mass = N * line_integral(e, a)
            else:
                mass = sum(
                    points(e, a - u)
                    * (quartic[u] if y == 4 else curve_factor(5, y, u, conic, cubic))
                    for u in range(a + 1)
                )
            answer += sign(width - 1) * width * sign(a) * mass * second
    return answer
