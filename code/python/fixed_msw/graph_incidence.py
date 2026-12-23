"""Checks for a single lost evaluation along a rigid line.

This test is for the low graph only. It is called after the section
test and the separate complementary evaluation have both passed.
"""

from fractions import Fraction as Q
from math import ceil

from bounds import check_maps, gap, lift_bound, one_mark_test, tail
from geometry import P, lines, m, sign, start, support
from projection import profiles


def first_graph(k, r, d):
    a, rem = divmod(d, k)
    if rem != 1 or a not in (1, 2) or d > k * r // 2:
        raise ValueError((k, r, d))
    s = m(k, 1)
    z = s - 2
    low = s + P(k, d) - d
    U = support(k, r, d)
    target = P(k, d) - 1
    if not lift_bound(k, d - k, 1) or 2 * P(k, d) >= r * d:
        raise ArithmeticError("Low section")
    if a == 1:
        if s + s - 1 <= 2 * d - target or [x for x in range(1, d + 1) if P(k, x) >= x] != [k]:
            raise ArithmeticError("Pencil existence")
        for x in range(1, d):
            if P(k, x) + P(k, d - x) >= target and min(x, d - x) != 1:
                raise ArithmeticError("Additional split")
        # Independent restrictions to the line. Containment gives a
        # projective linear group with Euler number zero.
        dim = 2 * z
        open_euler = 1
    else:
        if 2 * d - m(k, 2) + tail(k, d, 3, d) >= target:
            raise ArithmeticError("Cubic competitor")
        if Q(d) + Q(d * d, 4 * k) - start(k, 2, 1) != target or profiles(k, 2, 1, start(k, 2, 1)):
            raise ArithmeticError("Ground ideal on a quadric")
        splits = [x for x in range(1, ceil(Q(d - k, 2))) if P(k, x) + x + P(k, d - x) >= target]
        if splits != [1]:
            raise ArithmeticError("Quadric split")
        # Quadrics through the line, modulo its ideal times H.
        width = m(k, 2) - 3 - z
        dim = s + width - 2
        open_euler = s * width - 2 * z
    # Family of singular incidences and the smoothing branch.
    hull = (z - 1) + (low - 1) + (U - 1)
    base = 1 + (z - 1) + (low - 2) + (U - 2)
    if base != hull - 1 or dim + U - 2 != base + 1:
        raise ArithmeticError("Dimension comparison")
    marked = sign(hull - (U - 1)) * 2 * z
    extra = sign(dim + U - 2 - (U - 1)) * open_euler
    return lines(k) * (marked + extra)


def graph_lift(k, a):
    """Only a length a-1 quotient on the residual line can fail."""
    A = (a - 1) * k + 1
    i = a - 1
    E = start(k, 1, 1) + i
    h = min((A + k) % (2 * k), (-A - k) % (2 * k))
    ceiling = E + Q(k, 4) - Q(A * A, 4 * k)
    if ceiling >= start(k, 2, h) or (A % 2 == 0 and ceiling >= Q(k, 4)):
        return False
    splits = [
        (x, E - start(k, 1, x % k) - start(k, 1, (A - x) % k) - Q(x * (A - x), k))
        for x in range(1, ceil(Q(A, 2)))
    ]
    return [(x, v) for x, v in splits if v >= 0] == [(1, 0)]


def larger_graph(k, r, d):
    """First nonplanar loss at degree 3k+1 or 4k+1."""
    a, rem = divmod(d, k)
    if a not in (3, 4) or rem != 1 or 2 * d > k * r:
        raise ValueError((k, r, d))
    i = a - 1
    if not graph_lift(k, a) or (i == 3 and not one_mark_test(k, r, d, i, low_evaluation=True)):
        raise ArithmeticError("Primitive lift")
    target = P(k, d) - i
    if target != P(k, d - 1) or a * d - m(k, a) + tail(k, d, a + 1, d) >= target:
        raise ArithmeticError("Higher competitor")
    for j in range(2, a + 1):
        u = min(d % (j * k), -d % (j * k))
        available = Q(j * d, 2) + Q(d * d, 2 * k * j) - target
        if j < a:
            if available >= start(k, j, u):
                raise ArithmeticError("Semistable competitor")
            # An equal slope proper factor of degree b needs b*d/j
            # shifted by half the intersection with its complement.
            for b in range(1, j):
                x = Q(b * d, j) - Q(k * b * (j - b), 2)
                if x.denominator == 1 and available >= Q(k * j * b * (j - b), 8):
                    raise ArithmeticError("Equal-slope competitor")
        elif available != start(k, j, 1) or (
            check_maps(k, j, 1, 0) if (k, j) == (5, 4) else profiles(k, j, 1, available)
        ):
            raise ArithmeticError("Ground rank-one residual")
        splits = []
        for b in range(1, j):
            for x in range(1, ceil(Q(b * d, j) - Q(k * b * (j - b), 2))):
                top = P(k, x) + (j - b) * x + P(k, d - x)
                if top < target:
                    continue
                if b > 1 and x == 1:
                    # A line could replace this factor by a hyperplane.
                    continue
                if j - b > 1:
                    top -= gap(k, d - x)
                if top >= target:
                    splits.append((b, x, top - target))
        if splits != ([(1, 1, 0)] if j == 2 else []):
            raise ArithmeticError(("Residual split", k, d, j, splits))
    s = m(k, 1)
    z = s - 2
    B = m(k, a) - m(k, a - 1)
    low = s + P(k, d) - d
    U = support(k, r, d)
    if low != B + i - 1:
        raise ArithmeticError("Low row")
    hull = z + low + U - 3
    base = i + (z - 1) + (B - i - 1) + (U - i - 1)
    family = s + B - 3
    if base != hull + 1 - 2 * i or family + U - i - 1 != base + 1:
        raise ArithmeticError("Length and dimension")
    missed = sign(hull - U + 1) * (i + 1) * z
    new = sign(family - i) * (s * (B - 1) - z * a)
    return lines(k) * (missed + new)


def elliptic_pair(r):
    """First degree-eight defect on the sextic, with regular opposite row."""
    k, d = 3, 8
    if r not in (7, 8, 9, 10):
        raise ValueError(r)
    target = P(k, d) - 2
    if (
        2 * d - m(k, 2) + tail(k, d, 3, d) >= target
        or d + Q(d * d, 4 * k) - start(k, 2, 2) != target
        or profiles(k, 2, 2, start(k, 2, 2))
    ):
        raise ArithmeticError("Quadric classification")
    if [(x, P(k, x) + x + P(k, d - x) - target) for x in range(1, 3)] != [(1, -1), (2, 0)]:
        raise ArithmeticError("Residual split")
    A = d - k
    E = start(k, 1, A % k) + 2
    if A % 2 == 0 or E + Q(k, 4) - Q(A * A, 4 * k) != start(k, 2, 2):
        raise ArithmeticError("Equal primitive extension")
    if [E - start(k, 1, x % k) - start(k, 1, (A - x) % k) - Q(x * (A - x), k) for x in (1, 2)] != [
        -1,
        0,
    ]:
        raise ArithmeticError("Primitive quotient")
    s = m(k, 1)
    z = s - 2
    B = m(k, 2) - s
    l = B + 2
    U = support(k, r, d)
    width = m(k, 2) - 4 - z
    hull = z + l + U - 3
    base = 1 + (z - 1) + (B - 3) + (U - 3)
    family = s + width - 2
    if base != hull + 5 - 10 or family + U - 3 != base + 1:
        raise ArithmeticError("Elliptic contact dimension")
    missed = sign(hull - U + 1) * 2 * z
    extra = sign(family - 2) * (s * width - 2 * z)
    return lines(k) * (missed + extra)


def double_fibre(r, d):
    """A plane conic or cubic under the octic cover, with regular high row."""
    a = d // 2
    if d not in (4, 6) or r < a + 4:
        raise ValueError((r, d))
    target = P(2, d) - 2

    def plane(n):
        return n * (n - 3) // 2

    for q in range(a):
        if plane(d - q) + plane(q) + 4 * q >= target:
            raise ArithmeticError("Incomplete double cover")
    if target != 2 * (a - 4) + 4 * a:
        raise ArithmeticError("Projected genus")
    B = m(2, a) - m(2, a - 1)
    U = support(2, r, d)
    hull = 3 + (B - 1) + (U - 1)
    base = 3 + 2 + (B - 4) + (U - 3)
    if base != hull + 5 - 8 or 4 * a + U - 3 != base + 1:
        raise ArithmeticError("Fibre degeneration")
    # Missing one evaluation for the low row above each vertical pair
    # contained in H. Three choices of H in Euler number.
    return m(2, 1) * (m(2, 1) - 1) * sign(m(2, 1) + B - 2)


def neutral_three(k, r, d, nets):
    """Third loss for X5 degree 10, and X6 degrees 6,9."""
    if (k, d) not in ((5, 10), (3, 6), (3, 9)) or d > k * r // 2:
        raise ValueError((k, r, d))
    target = P(k, d) - 3
    if max((j - 1) * d - m(k, j - 1) + tail(k, d, j, d) for j in range(3, 7)) >= target:
        raise ArithmeticError("No-quadric test")
    if max(P(k, x) + x + P(k, d - x) for x in range(1, ceil(Q(d - k, 2)))) >= target:
        raise ArithmeticError("Quadric split")
    a = d // k
    width = m(k, a) - m(k, a - 1)
    if k == 5:
        if profiles(k, 2, 0, 3) or width != 10 or r < 5:
            raise ArithmeticError("Neutral quadric CM competitor")
        return 0
    if a == 3:
        if profiles(k, 2, k, start(k, 2, k)) or d + Q(d * d, 4 * k) - start(k, 2, k) != target:
            raise ArithmeticError("Minimum quadric square")
        other = nets
    else:
        # Only equal degrees can reach the target in the three layers.
        for p in range(3, 7):
            for q in range((6 - p + 1) // 2, min(p, 6 - p) + 1):
                t = 6 - p - q
                g = sum(h * (h - 3) // 2 for h in (p, q, t)) + 2 * q + 4 * t - (p - 2)
                if g >= target:
                    raise ArithmeticError("Nonplanar residual profile")
        other = 3
    U = support(k, r, d)
    hull = 3 + (width - 1) + U - 1
    rank = 12 if a == 2 else 14
    base = 3 + 2 + (3 if a == 2 else 7) - 1 + (U - 4)
    if r < a + 4 or base != hull + 7 - rank or base + 1 != 4 * a + U - 4:
        raise ArithmeticError("Sextic vertical triple dimension")
    # A missed condition retains the sign of the marked ground
    # family, including its three-dimensional hyperplane parameter.
    return sign(m(k, 1) + width - 2) * 4 * 3 + sign(4 * a - 3) * other


def next_graph_test(k, a):
    """Curve and primitive bounds one loss after the first missed divisor."""
    from bounds import section_gap
    from geometry import GAMMA

    if not (k in (3, 5) and a in (3, 4) or (k, a) == (2, 4)):
        raise ValueError((k, a))
    d = a * k + 1
    target = P(k, d) - a
    if (
        target != P(k, d - 1) - 1
        or section_gap(k, d - 1) <= 1
        or [x for x in range(1, d) if P(k, x) + P(k, d - x) >= target] != [1, d - 1]
    ):
        raise ArithmeticError("Disjoint graph test")
    # First equation of degree two or three. Include ties explicitly.
    if 3 * d - m(k, 3) + tail(k, d, 4, d) >= target:
        raise ArithmeticError("No cubic equation")
    splits = []
    for j in (2, 3):
        if (j - 1) * d - m(k, j - 1) + tail(k, d, j, d) < target:
            continue
        u = min(d % (j * k), -d % (j * k))
        bound = Q(j * d, 2) + Q(d * d, 2 * k * j) - target
        minimum = start(k, j, u) if j == 2 else -k * j * GAMMA[k]
        if bound >= minimum and (j != 3 or profiles(k, j, u, bound, no_section=False)):
            raise ArithmeticError("Semistable least equation")
        for b in range(1, j):
            v = j - b
            for x in range(1, int(Q(b * d, j) - Q(k * b * v, 2)) + 1):
                p = P(k, x) + v * x + P(k, d - x)
                if b > 1:
                    p -= section_gap(k, x)
                if v > 1:
                    p -= section_gap(k, d - x)
                if p >= target:
                    splits.append((j, b, x, p - target))
    if splits != [(2, 1, 1, 1)]:
        raise ArithmeticError("Nonplanar splits")
    t = d - k

    def eta(x):
        return start(k, 1, x % k)

    u = min(d % (2 * k), -d % (2 * k))
    if eta(t) + a + Q(k, 4) - Q(t * t, 4 * k) >= start(k, 2, u):
        raise ArithmeticError("Primitive semistable alternative")
    costs = [
        (x, eta(x) + eta(t - x) + Q(x * (t - x), k) - eta(t)) for x in range(1, ceil(Q(t, 2)))
    ]
    if [(x, c) for x, c in costs if c <= a] != [(1, a - 1)]:
        raise ArithmeticError("Primitive residual split")


def next_graph(k, a):
    """One point on I_R plus O(1-a), and the coprime relation.

    This returns the low factor after subtracting the free point already
    present in the convolution. At a=2 use the earlier classification.
    """
    from geometry import MODELS

    if not (k in (3, 5) and a in (2, 3, 4) or k == 2 and a in (3, 4)):
        raise ValueError((k, a))
    extra = octic_third_loss() if (k, a) == (2, 3) else 0
    if a != 2 and not extra:
        next_graph_test(k, a)
    s, e = m(k, 1), MODELS[k][2]
    b = m(k, a) - m(k, a - 1)
    # First column, including the limit on the hyperplane.
    columns = s * (b - 1)
    dim = s + b - 3
    # One point, with its extra generator on the line. At a point
    # off/on the line the second column loses one/two further values.
    marked = columns * (e + 2) + (e - 2) * (s - 1) * (b - 2) + 2 * (s - 1) * (b - 3)
    # Coprime generators of degrees one and a give a kernel A in
    # O + O(1-a). Sections of A(a) lose a+2 values to O_R(a+1).
    pairs = 2 + (a + 1)
    sections = m(k, a) + s - (a + 2)
    frames = 2 + m(k, a - 1)
    dim_pair = pairs - 1 + sections - frames
    singular = 1 + (s - 2) + (b - 2)
    if dim_pair != singular + 1 or singular != dim:
        raise ArithmeticError("Single-point smoothing")
    coprime = 2 + 2 * (s - 2)
    at_grade = sign(dim + 3) * marked + sign(dim_pair) * coprime
    remove = sign(dim - 1) * columns * e
    return sign(a) * lines(k) * (at_grade + extra - remove)


def octic_third_loss():
    """Special terms at (k,d,i)=(2,7,3). See OCTIC_CUBICS.md."""
    from math import comb

    k, a, d = 2, 3, 7
    s = m(k, 1)

    # First ordinary piece of the projected curve. At degrees 7, 6, 5
    # its nonplanar bound falls strictly short of the required genus.
    def plane(n):
        return n * (n - 3) // 2

    for q in range(3):
        n = d - q
        top = max(comb(n - 2, 2) - 1, max(plane(x) + plane(n - x) for x in range(1, n)))
        if top + 4 * q + (plane(q) if q else 0) >= P(k, d) - a:
            raise ArithmeticError("Ordinary projection of degree seven")
    # A plane cubic and a space cubic need twists 0 and -2 at this loss.
    if [2 * (g - 1) + 12 - (P(k, d) - a) - 1 for g in (1, 0)] != [0, -2]:
        raise ArithmeticError("Residual twist")
    eta = start(k, 1, 1)
    t = d - k
    ceiling = eta + a + Q(k, 4) - Q(t * t, 4 * k)
    if ceiling != start(k, 2, 1) or profiles(k, 2, 1, ceiling):
        raise ArithmeticError("Cubic residual on a double hyperplane")
    split = [
        start(k, 1, x % k) + start(k, 1, (t - x) % k) + Q(x * (t - x), k) - eta for x in (1, 2)
    ]
    if split != [2, 3]:
        raise ArithmeticError("Line or double pencil")
    # Dimension of the sheaf with a quadratic presentation. The two
    # ordinary columns and the row containing a graph have 20 entries.
    dim = 2 * (2 * s + s - 2) - (4 + 2 + 1) - 4 + 1
    smooth = s + m(k, 3) - m(k, 2) - 3
    singular = 1 + (s - 2) + (m(k, 3) - m(k, 2) - 4)
    if dim != singular + 1 or smooth + 3 != singular + 6 - 1:
        raise ArithmeticError("Rank-six point smoothing")
    # Rank two in the last row. Remove pairs with a common factor.
    square = comb(m(k, 2) - 3, 2) - (s - 2) * comb(s, 2) - 2
    # Rank one in the last row. The forbidden plane of linear forms
    # is fixed by the graph and then two parameters are excluded.
    pencil = (s - 2) * (comb(s, 2) * (2 * (s - 1) - 1) - (s - 2))
    vertical = (s - 2) * (s - 2) * 2
    if (square, pencil, vertical) != (7, 56, 8):
        raise ArithmeticError("Ordinary and vertical cubics")
    # Off R the point count changes on R' minus its four contacts.
    # On R two conormal conditions become one at the contacts.
    change = (2 - 4) * (s - 1) + 4 * (s - 1)
    return change + sign(dim) * (square + pencil)
