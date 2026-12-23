"""First occurrence of two nonzero curve degrees at a fixed Hilbert polynomial.

The chart with a section and the chart with a pair of curve ideals are disjoint.
Only the stated degree and rank ranges have an evaluation and sign calculation.
"""

from bounds import costs, middle
from geometry import MODELS, P, curve_family, lines, m, sign

MIN_RANK = {
    (5, 0): 4,
    (3, 0): 5,
    (2, 0): 7,
    (5, 1): 4,
    (3, 1): 5,
    (5, 2): 4,
    (5, 3): 4,
    (2, 1): 6,
    (3, 2): 5,
}


def loss(k, r, d):
    if r < MIN_RANK.get((k, d), 11) or r > 10:
        return None
    return r - P(k, 1) + P(k, d) - P(k, d + 1)


def pair_test(k, r, d, i):
    """Test the two possible full images, including the low-rank reductions."""
    from bounds import Q, ceil, floor, gap, proper_lift, section_gap, tail
    from geometry import GAMMA, start

    j = loss(k, r, d)
    expected = (("full", 0, d, 0, 0), ("full", 1, d + 1, j, 0))
    signatures = costs(k, r, d, i)
    if signatures == expected:
        return True
    if (k, r, d, i) not in (
        (5, 4, 3, 3),
        (3, 6, 2, 4),
        (3, 6, 2, 5),
        (2, 7, 1, 5),
        (2, 7, 1, 6),
        (3, 6, 1, 7),
        (5, 4, 2, 5),
        (3, 5, 0, 7),
        (3, 5, 0, 8),
        (3, 5, 1, 5),
        (3, 5, 2, 3),
        (3, 5, 2, 4),
        (2, 6, 1, 4),
        (2, 6, 1, 5),
    ):
        return False

    D = k * r - d
    t = D - k
    allowed = {
        *expected,
        ("twist", D, 0, 0, 0),
        ("kernel", 0, 0, 0, -t),
        ("kernel", 1, 0, j, 1 - t),
        ("proper", 0, 0, 0, -t),
        ("proper", 1, 0, j, 1 - t),
        ("proper", 1, 1, j + 1, -t),
    }
    if not set(expected) <= set(signatures) or i - j not in (0, 1):
        return False
    for sig in signatures:
        if sig in allowed:
            continue
        kind, x, y, low, h = sig
        if kind == "proper" and x == y and h == -t and 2 * d < k * r:
            continue
        if (
            kind == "kernel"
            and not x
            and 0 < y <= 2
            and h == -t - y
            and proper_lift(k, h, i - low)
        ):
            continue
        if kind == "twist" and 0 < y <= 2 and x == D + y and section_gap(k, x) > i - low:
            continue
        return False
    # A nonzero image of the unit or a graph ideal has full support.
    if any(-Q(a, 2) - Q(1, k * a) <= -Q(r, 2) + Q(d, k * r) for a in range(1, r)):
        return False
    # The complementary curve either has a linear equation or has a
    # residual line on a minimal quadric. Check every other possibility.
    last = 2 if (k, D) == (5, 17) else 3
    tests = [last * D - m(k, last) + tail(k, D, last + 1, D)]
    for a in range(2, last + 1):
        if (k, D) in ((3, 13), (3, 14), (3, 15), (5, 18)):
            E0 = start(k, a, min(D % (k * a), -D % (k * a)))
        else:
            E0 = -k * a * GAMMA[k]
        tests.append(floor(Q(a * D, 2) + Q(D * D, 2 * k * a) - E0))
        for b in range(1, a):
            v = a - b
            for x in range(1, ceil(Q(b * D, a) - Q(k * b * v, 2))):
                if (a, x) == (2, 1):
                    continue
                h = P(k, x) + v * x + P(k, D - x)
                if b > 1:
                    h -= gap(k, x)
                if v > 1:
                    h -= gap(k, D - x)
                tests.append(h)
    if max(tests) >= P(k, D) - i or P(k, 1) + 1 + P(k, D - 1) != P(k, D) - j:
        return False
    # Lifting the unit through a primitive kernel on the hyperplane.
    u = (t + k) % (2 * k)

    def eta(x):
        return start(k, 1, x % k)

    E = eta(t) + i + Q(k, 4) - Q(t * t, 4 * k)
    if E >= start(k, 2, min(u, 2 * k - u)):
        return False
    candidates = [
        (x, eta(x) + eta(t - x) + Q(x * (t - x), k) - eta(t)) for x in range(1, ceil(Q(t, 2)))
    ]
    if [(x, p) for x, p in candidates if p <= i] != [(1, j)]:
        return False
    # The remaining low twists and CM costs are listed in the note.
    a, b = divmod(t - 1, k)
    if b == 0:
        return a + 1 >= MODELS[k][3]
    return (k, a, b, i - j) in {
        (5, 2, 1, 0),
        (3, 4, 1, 1),
        (5, 2, 2, 1),
        (3, 3, 1, 0),
        (3, 3, 2, 0),
        (3, 3, 2, 1),
    }


def ordinary_evaluation(k, r, d, i, degree):
    """Numerical hypotheses for the ideal containing the prescribed points."""
    if d == 0:
        w = MODELS[k][3]
        # Only the last pure ordinary power can fail. The graph is then on X.
        return i == r + 2 and i > k * w and all(j * w + i // (j + 1) - 1 <= r for j in range(1, k))
    if d == k - 1 and k in (3, 2):
        if i != r - 2 or degree(k, i) > r - 1:
            return False
        if k == 3:
            for c in range(1, i + 1):
                n = i - c
                b = 2 if c == 1 else c + 2
                # Three values on a triple fibre are treated in the text.
                if n == 3 and c >= 2 and r == b + 3:
                    continue
                if r < b + degree(k, n):
                    return False
        return True
    if d == 1:
        if k == 5:
            # Relation of degree five in the collinear quotient.
            return i == r + 1 and i >= 5
        return degree(k, i) <= r - 1 and i < 2 * (r - 2)
    if k != 5 or d not in (2, 3):
        return False
    for c in range(-P(k, d), i - P(k, d) + 1):
        n = i - P(k, d) - c
        if c == -P(k, d):
            # After the two linear entries use the residual plane curve.
            if r - 1 < degree(k, n):
                return False
            if d == 2 and n >= 3 * (r - 2):
                return False
            if d == 3 and n > 2 * (r - 3) + 1:
                return False
        else:
            b = c if d == 2 else c + 2
            if r < b - 1 or (n and r < b + degree(k, n)):
                return False
    return True


def correction(k, r, d, i, degree):
    """Signed addition to the ordinary independent-evaluation answer."""
    if i != loss(k, r, d) or not middle(k, r, d, i):
        raise ValueError((k, r, d, i))
    if not pair_test(k, r, d, i):
        raise ArithmeticError("Unresolved pair competitor")
    if not ordinary_evaluation(k, r, d, i, degree):
        raise ArithmeticError("Point evaluation for the first pair")
    if any(2 * (r * (d + 1) - a * d) >= k * a * r * (r - a) for a in range(1, r)):
        raise ArithmeticError("Proper subsupport for the pair")
    if any(2 * P(k, x) >= r * x for x in range(1, d + 2)):
        raise ArithmeticError("Extra section on the maximal curve")
    count, dim = curve_family(k, d + 1)
    N = lines(k)
    M = m(k, r) - (d + 2) * r + P(k, 1) + P(k, d + 1)
    # For a pencil the only relation is the degree-two Koszul one.
    relation = 2 if d == k - 1 and k in (2, 3) else k * MODELS[k][3]
    if M <= 0 or r < relation - 1:
        raise ArithmeticError("Pair restriction bound")
    value = sign(dim + M - 1) * N * count * M
    if d == 0 or (d == k - 1 and k in (3, 2)):
        # The locus of tensors with zero determinant is omitted.
        deleted = r + 3 if d == 0 else r - 1
        value -= sign(dim + M - 1) * N * deleted
        # At a divisor of length i on a fixed graph the support fibre jumps.
        V = m(k, r) - r * d + P(k, d)
        value += sign(V - 1) * N * (i + 1)
    return value


def marked_loss(k, r, d):
    """One further coefficient with positive degrees on both curves."""
    if d == 0 and {5: 4, 3: 5, 2: 7}[k] <= r <= 10:
        return r + 3
    if k == 5 and d in (1, 2) and 4 <= r <= 10:
        return loss(k, r, d) + 1
    if k == 5 and d == 3 and 5 <= r <= 10:
        return r
    if k in (3, 2) and d == k - 1 and MIN_RANK[k, d] <= r <= 10:
        return r - 1
    if k == 3 and d == 1 and 6 <= r <= 10:
        return r + 1
    return None


def marked_correction(k, r, d, i, C, T):
    """One finite modification or one unit of intrinsic loss for a pair."""
    from math import comb

    if i != marked_loss(k, r, d) or not middle(k, r, d, i):
        raise ValueError((k, r, d, i))
    if (k, r, d) != (2, 7, 0) and not pair_test(k, r, d, i):
        raise ArithmeticError("New competing map for marked pair")
    if any(2 * (r * (d + 1) - a * d) >= k * a * r * (r - a) for a in range(1, r)):
        raise ArithmeticError("Proper subsupport for marked pair")
    if any(2 * P(k, x) >= r * x for x in range(1, d + 2)):
        raise ArithmeticError("Extra section on the second curve")
    N = lines(k)
    e = MODELS[k][2]
    V = m(k, r) - r * d + P(k, d)
    M = m(k, r) - (d + 2) * r + P(k, 1) + P(k, d + 1)
    if M - 1 != V - i - r or M <= 1 or r < 4:
        raise ArithmeticError("Tensor restriction rank")
    if (k, r, d) == (2, 7, 0):
        from octic_seven import correction as seven

        return seven(i, M, N, e)
    if d == 0:
        return neutral_marked(k, r, i, M, N, e)
    if k in (3, 2) and d == k - 1:
        return residual_marked(k, r, i, M, V, N, e)
    if k == 5 and d == 3:
        if i != r or r > 2 * (r - 3) + 1 or curve_family(k, 4) != (3 * N, 2):
            raise ArithmeticError("Plane quartic or cubic points")
        for chi in range(1, r + 1):
            # Restriction at c and regularity in degree c+1.
            n = r - chi
            if (n and r - (chi + 1) < n - 1) or r < chi:
                raise ArithmeticError("Degree-three restriction")
        # Universal quartic is the blowup of X along its residual line.
        # The two kinds of contact have different incidence codimension.
        universal = e + 2
        planes = 3
        base = planes * e
        line = 2 * planes
        hit = M + 2 * (M - 2)
        total = 0
        for number, contacts in ((N * (N - 1), 2), (N, 4)):
            off = base - line - universal + contacts
            single = line + universal - 2 * contacts
            marked = off * (M - 1) + single * (2 * M - 2) + contacts * hit
            total += number * (marked + contacts)
        if total != N * N * (M - 1) * (planes * (e + 2) + universal):
            raise ArithmeticError("Quartic contacts")
        return sign(M - 1) * total
    # One mark off both curves, or on one curve with one more
    # generator exactly over the two normal conditions.
    curve = 2 - 2 * (P(k, d + 1) + 1)
    on = 2 + curve
    marked = (e - on) * (M - 1) + on * (M + M - 2)
    if marked != (e + on) * (M - 1):
        raise ArithmeticError("Marked tensor dimension")
    if k == 3:
        if (
            d != 1
            or i != r + 1
            or i <= 6
            or i >= 2 * (r - 2)
            or any(2 * j + i // (j + 1) - 1 > i - 2 for j in (1, 2))
        ):
            raise ArithmeticError("Sextic graph restriction")
        if curve_family(k, 2) != (N, 0) or on != 2 or M < 4:
            raise ArithmeticError("Elliptic residual and transverse contacts")
        # At a contact the two noncanonical values have projective
        # direction in P1. Independently there is the canonical quotient.
        hits = 4
        contact = M + 2 * (M - 2)
        same = (e - on + hits) * (M - 1) + (on - 2 * hits) * (2 * M - 2) + hits * contact
        # The extra CM chart has a hyperplane of the marked sign.
        # Its complement has Euler number zero.
        restored = same + hits
        if restored != marked:
            raise ArithmeticError("Contact correction")
        total = N * (N - 1) * marked + N * restored
        return sign(M - 1) * (total - N * C * (M - 1))
    if curve_family(k, d + 1) != (C, 0):
        raise ArithmeticError("First target")
    second = comb(N, 2) if d == 1 else T
    new_rank = M - 1
    deleted = jump = 0
    if d == 1:
        if i != r + 2 or i <= 5 or r - 5 < -1:
            raise ArithmeticError("Line separation")
        # A determinant vanishes when U contains the first line.
        # The complementary marked divisor contributes an extra value.
        deleted = N * (N - 1) * (r + 3)
        jump = N * (N - 1) * (i + 1)
        if V - 1 - 2 * i + 2 != new_rank - 1:
            raise ArithmeticError("Divisor smoothing dimension")
    else:
        n = i - P(k, d) - 1
        if n != r + 1 or n < 5 or n >= 3 * (r - 2):
            raise ArithmeticError("Conic or residual cubic")
        # For a ribbon use I_L^2, then the line quotient O(4-chi).
        for chi in range(3, i - P(k, d) + 1):
            n = i - P(k, d) - chi
            if r - 2 < n - 1 or r + 4 - chi < n - 1:
                raise ArithmeticError("Ribbon evaluation")
    answer = (
        sign(M - 1) * N * C * marked
        + sign(new_rank - 1) * (N * second * new_rank - deleted)
        + sign(V - 1) * jump
    )
    if answer != sign(M - 1) * N * new_rank * ((e + on) * C - second):
        raise ArithmeticError("Marked graph correction")
    return answer


def neutral_marked(k, r, n, M, N, e):
    """Sum the two sizes of evaluation jump and all types of ordered pairs."""
    w = MODELS[k][3]
    if n != r + 3 or n - 1 <= k * w or r < 2 * w or M - n <= 3:
        raise ArithmeticError("Neutral length or normal coefficients")
    if k != 5 and any(w * j + n // (j + 1) - 1 > n - 3 for j in range(1, k)):
        raise ArithmeticError("Neutral sheet monomial")
    # Per rigid line, an (n-1)-divisor and one point off the line,
    # or a point of the divisor with a nontrivial normal direction.
    one = n * (e - 2) + 2 * (n - 1) * (3 - 1)
    two = n + 1
    ordinary = one + 2 * two
    # Tensor support space loses its n-dimensional determinant kernel.
    h = M - n
    away = h - 1
    on = (M + 2 * (M - 2)) - (n + 2 * (n - 1))
    diagonal = (e - 2) * away + 2 * on
    # The repeated-line CM chart integrates to zero.
    disjoint = (e - 4) * (M - 1) + 4 * (2 * M - 2)
    if diagonal + ordinary != disjoint:
        raise ArithmeticError("Diagonal restoration for the repeated graph")
    # Conjugate graph lines on X8 meet at four points.
    contact = (e - 4 + 4) * (M - 1) + (4 - 8) * (2 * M - 2) + 4 * (M + 2 * (M - 2)) + 4
    conjugate = N if k == 2 else 0
    if conjugate and contact != disjoint:
        raise ArithmeticError("Conjugate contact correction")
    result = N * (diagonal + ordinary) + (N * (N - 1) - conjugate) * disjoint + conjugate * contact
    return sign(M - 1) * result


def residual_marked(k, r, n, M, V, N, e):
    """One more coefficient when the second curve is a moving pencil."""
    from bounds import gap

    w = MODELS[k][3]

    def point(a):
        return max((w * j + a // (j + 1) - 1 for j in range(min(a, k))), default=-1)

    if (
        r < w + 1
        or n != r - 1
        or r - 1 < point(n)
        or M != V - 2 * n
        or curve_family(k, k) != (6, 4)
        or gap(k, k) <= 1
    ):
        raise ArithmeticError("Moving pencil or linear restriction")
    if k == 3:
        # A graph conic, a skew pair, or a ribbon.
        # At length three the conic's monic relation rules out
        # the only possible missed value on a triple fibre.
        if r - 2 < point(n - 2) or (r - 2 < point(n - 1) and n - 1 != 3):
            raise ArithmeticError("Quadrics on the sextic")
        for chi in range(3, n + 1):
            t = n - chi
            if r - 3 < point(t) or t >= 2 * (r - 4) or r + 4 - chi < t - 1:
                raise ArithmeticError("Graph square or line quotient")
    # Smooth dimension after splitting 2(n-1) pairs.
    if V - 1 + 2 * n + 4 - 4 * (n - 1) != M + 7:
        raise ArithmeticError("Two missed values")
    if V - 1 + 2 * n + 2 - 4 * (n - 1) != M + 5:
        raise ArithmeticError("One missed value")
    # The residual curve E has Euler number u and four contacts with L.
    u = 0 if k == 3 else 2
    jump1 = n * (e - 2 + u - 4) + 4 + 4 * (n - 1)
    jump2 = n + 1
    # Six pencils in Euler number, universal curve of Euler number 3e,
    # incidence on L of Euler number six, one extra CM chart per contact.
    off = 6 * e - 12 - 3 * e + 6
    single = 12 + 3 * e - 2 * 6
    total = off * (M - 1) + single * (2 * M - 2) + 6 * (M + 2 * (M - 2) + 1)
    # Delete the determinant kernel on the one pencil containing L.
    deleted = (e - u + 2) * n + (u - 4) * 2 * n + (2 - 4) * (3 * n - 2) + 4 * (3 * n - 1) + 2
    if deleted != jump1 + 2 * jump2:
        raise ArithmeticError("Pencil diagonal restoration")
    return sign(M - 1) * N * (total - deleted) + sign(V - 1) * N * (jump1 + 2 * jump2)
