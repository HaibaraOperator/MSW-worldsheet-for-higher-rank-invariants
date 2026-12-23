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
    if (
        j != 1
        or a not in (2, 3, 4, 5)
        or i != a - 1
        or b < 1
        or 2 * d > k * r
        or not middle(k, r, d, i)
    ):
        raise ValueError((k, r, d, i))
    D = k * r - d
    # The low ideal must have a unique embedding in the support.
    if any(2 * P(k, t) >= r * t for t in range(1, d + 1)):
        raise ArithmeticError("Extra low embedding")
    if section_gap(k, D) != i:
        raise ArithmeticError("First complementary loss")
    # These are curve and primitive tests, independent of the support rank.
    # The quintic equation in the last case is already excluded by the cut.
    if a == 2:
        first_graph(k, 10, D)
        if not all(lift_bound(k, D - k, c) for c in range(i + 1)):
            raise ArithmeticError("Low cohomology on the complementary curve")
    else:
        if a == 5:
            first_fifth(k)
        else:
            larger_graph(k, 10, D)
        if not graph_lift(k, a):
            raise ArithmeticError("Charged canonical quotient")
    for c in range(i + 1):
        for n in range(i - c + 1):
            # At the final loss the primitive extension test above classifies
            # the only failure, even if the numerical test alone is inconclusive.
            if (c + n < i or a < 4) and (c, n) != (0, i) and not primitive_eval(k, D, c, n):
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


def degree_twelve(r, C):
    """Quintic, complementary curve degree twelve, at ranks three and four."""
    from quadric import conic, quintic_twelve

    k, D = 5, 12
    d = 5 * r - D
    V = support(k, r, d)
    W = support(k, r, D) - 2
    b = r - 2
    if r not in (3, 4) or quintic_twelve(10, C) != conic(C):
        raise ArithmeticError("Quadric and ribbon classification")
    if any(2 * P(k, t) >= r * t for t in range(1, d + 1)):
        raise ArithmeticError("Additional low section")
    delta = Q(D, r) - Q(k, 2)
    lim = (r - 1) * delta
    costs = [
        W - m(k, r - 1) + (r - 1) * x - P(k, x) - primitive_bound(k, D - k * (r - 1) - x)
        for x in range(floor(lim) + 1)
    ]
    if costs != {3: [-2, 0, 0, 2], 4: [-2, 0]}[r] or not lim < k:
        raise ArithmeticError("Possible proper section")
    mu = -Q(k * r, 2) + Q(d, r)
    if not (
        lim > 1
        and (lim > 2) == (r == 3)
        and -Q(3 * k, 2) - 1 < mu
        and (-Q(3 * k, 2) < mu) == (r == 3)
        and -k - 1 > mu
    ):
        raise ArithmeticError("Degree-twelve pivots")
    s = m(k, 1)
    z = s - 2
    q = m(k, 2) - 3
    M = m(k, r - 1) - r
    N = lines(k)
    # Conic: the deleted determinants meet the missed divisors.
    ground, l = curve_family(k, d)
    dim_R = l + V - 3
    if b == 1:
        conic_base = comb(s, 2)
        conic_rank = 2 * (m(k, 2) - 5) - (s - 3)
        base_R = 2 * (s - 2)
        missing = comb(s - 3, 2) * 3
    else:
        conic_base = s * (m(k, 2) - 5 - (s - 3))
        conic_rank = m(k, 3) - 7 + m(k, 2) - s
        base_R = s - 1 + (m(k, 2) - 5 - (s - 3) - 1)
        missing = (s - 3) * (m(k, 2) - 5 - s) * 3
    if dim_R != base_R + conic_rank - 1 or missing * C != 3 * ground:
        raise ArithmeticError("Deleted conic determinants")
    conic_sum = sign(dim_R) * C * conic_base * conic_rank
    # Ordered pair. Each projection of the two lower entries has the
    # indicated rank after column changes. At equal targets include
    # the two extension variables and two further shears.
    rank = q + M - z
    if rank != q + M + 2 - s:
        raise ArithmeticError("Normal extension")
    if b == 1:
        base = comb(z, 2)
        base_dim = 2 * (z - 2)
    else:
        B = q - s
        base = z * B
        base_dim = z - 1 + B - 1
        if B != W - M:
            raise ArithmeticError("Rank-four saturation")
        # A determinant vanishes for two distinct lines in their span,
        # or on one of the three repeated directions.
        L = s + P(k, d) - d
        if 2 * (m(k, 2) - 6 - s) != 2 * (L - 1) or 3 * (m(k, 2) - 7 - s) != 3 * (L - 2):
            raise ArithmeticError("High value restoration")
        # Euler counts of the surviving zero-gain extensions.
        if m(k, 3) - 1 - M + L - 1 != B or m(k, 3) - M + L - 2 != B:
            raise ArithmeticError("Zero-gain subtraction")
        # At the special ribbon target O + I_Y(-1), the moving
        # direction of Y removes one obstruction to lifting the column.
        hom = m(k, 2) + 1 + m(k, 3) + m(k, 2) - 7
        aut = (2 + s) * 2
        if (
            hom + 2 - 1 - aut + 1 != base_dim + rank - 1
            or L - 2 - 1 + V - 2 != base_dim + rank - 2
        ):
            raise ArithmeticError("Repeated target dimension")
    return conic_sum + sign(base_dim + rank - 1) * N * N * base * rank


def marked_matrix(k, r):
    """Two high canonical marks. Compute the gross marked incidence,
    the difference of the two removed loci, and the next CM matrices.
    """
    from line_marks import quadric_joined

    if k not in (5, 3) or r not in (3, 4):
        raise ValueError((k, r))
    b = r - 2
    d = k * b - 1
    D = 2 * k + 1
    s, e, w = m(k, 1), MODELS[k][2], MODELS[k][3]
    z = s - 2
    q = m(k, 2) - 3
    B = m(k, 2) - s
    h = q - z
    M = m(k, r - 1) - r
    dim = curve_family(k, d)[1] + support(k, r, d) - 1
    if (
        w > 2
        or section_gap(k, D) != 1
        or not quadric_joined(k, 10)
        or any(2 * P(k, t) >= r * t for t in range(1, d + 1))
    ):
        raise ArithmeticError("Marked matrix evaluations")
    lim = (r - 1) * (Q(D, r) - Q(k, 2))
    costs = [
        support(k, r, D)
        - 2
        - m(k, r - 1)
        + (r - 1) * x
        - P(k, x)
        - primitive_bound(k, D - k * (r - 1) - x)
        for x in range(floor(lim) + 1)
    ]
    if (
        not lim < k
        or costs != {(5, 3): [-2, -1, 2], (3, 3): [-2, -1], (5, 4): [-2], (3, 4): [-2]}[k, r]
    ):
        raise ArithmeticError("One marked saturation")
    if k == 3 and not primitive_eval(k, D, 1, 1):
        raise ArithmeticError("Marked conic")
    # H,F through a point on the line for the new target. The two
    # maps into O_L(1) tie the row scales when they have no common zero.
    if b == 1:
        rank = 2 * q - z
        pencils = comb(s, 2)
        through = comb(s - 1, 2)
        ground = comb(z, 2)
        old_dim = 2 * (s - 2) + rank - 1
        new_dim = 1 + 2 * (s - 3) + rank
        marked = through * rank * e + (pencils * (rank - 1) - through) * (e + 2)
        new = 2 * (through - ground)
    else:
        rank = M + B
        ground = z * (B - 3)
        old_dim = s - 1 + (h - 1) + rank - 1
        new_dim = 1 + (s - 2) + h + (rank - 1) - 1
        marked = (rank - 1) * ((s - 1) * h * e + (s * h - (s - 1)) * (e + 2))
        new = 2 * ((s - 1) * (rank - 1) - ground)
    if old_dim != dim or new_dim != dim or lines(k) * ground != curve_family(k, d)[0]:
        raise ArithmeticError("Marked graph smoothing dimensions")
    # Local rank of the two conormal entries on the graph. The cyclic
    # and split punctual flags add four, for all ranks including zero.
    for normal in range(3):
        generators = 3 - normal
        cyclic = 3 - (2 - normal) + 1
        split = generators - 1
        if 2 * generators - generators + cyclic + split - (6 - normal) != 1:
            raise ArithmeticError("Punctual rank")
    # Off L the same mark factors occur twice on either side. On L
    # include the contribution of the unrestricted second point.
    restored = 2 * ground
    return sign(dim) * lines(k) * (marked + new + restored)


def first_fifth(k):
    """Degree 5k+1. A maximal curve outside the plane must lie on a quadric."""
    from math import ceil

    from bounds import tail
    from geometry import GAMMA

    d = 5 * k + 1
    target = P(k, d) - 4
    if target != P(k, d - 1):
        raise ArithmeticError("Residual graph target")
    residual = []
    for a in range(2, 5):
        if (a - 1) * d - m(k, a - 1) + tail(k, d, a, d) < target:
            continue
        if Q(a * d, 2) + Q(d * d, 2 * k * a) + k * a * GAMMA[k] >= target:
            raise ArithmeticError("Minimal equation with semistable ideal")
        for b in range(1, a):
            v = a - b
            for x in range(1, ceil(Q(b * d, a) - Q(k * b * v, 2))):
                top = P(k, x) + v * x + P(k, d - x)
                if b > 1:
                    top -= section_gap(k, x)
                if v > 1:
                    top -= section_gap(k, d - x)
                if top >= target:
                    residual.append((a, b, x, top))
    if residual != [(2, 1, 1, target)] or 4 * d - m(k, 4) + tail(k, d, 5, d) >= target:
        raise ArithmeticError("Minimal equation with residual split")


def sextic_cost_two():
    """Count weight-two endomorphisms of O(-1) + 2 O(-2) on the plane."""

    def f(t):
        return comb(t + 2, 2) if t >= 0 else 0

    t = (-1, -2, -2)
    hom = sum(f(y - x + 2) for x in t for y in t)
    frame = sum(f(y - x) for x in t for y in t)
    coefficient = sum(f(x) for x in (2, 4, 6))
    if (hom, frame, coefficient) != (56, 11, 49) or hom - frame + 1 + 3 != coefficient:
        raise ArithmeticError("Sextic spectral incidence")
    for j in range(10):
        if sum(f(j + x) for x in t) != Q(3 * j * j - j, 2) or sum(f(j - 3 - x) for x in t) != Q(
            3 * j * j + j, 2
        ):
            raise ArithmeticError("Sextic primitive projection")
    return hom - frame + 1


# Three cross-checks at ranks five and six use existing pair coefficients.
FURTHER_GRAPHS = {
    (5, 7, 14): 3,
    (5, 8, 19): 3,
    (5, 9, 19): 4,
    (5, 10, 24): 4,
    (3, 8, 11): 3,
    (3, 10, 14): 4,
    (2, 5, 1): 3,
    (2, 9, 9): 3,
    (5, 8, 14): 4,
    (3, 9, 11): 4,
    (2, 10, 9): 4,
    (2, 8, 7): 3,
}
PAIR_CHECKS = {(3, 5, 2): 3, (3, 6, 2): 4, (2, 6, 1): 4}


def further_checks(k, r, d, i, degree, all_twists):
    from bounds import both_orientations, one_mark_test
    from projection import projection_test

    blockers = (
        projection_test(k, r, d, i, either=True)
        if (k, r, d) == (2, 5, 1)
        else both_orientations(k, r, d, i)
    )
    if (FURTHER_GRAPHS | PAIR_CHECKS).get((k, r, d)) != i or blockers:
        raise ArithmeticError("Section in one orientation")
    check_matrix(k, r, d, i, degree)
    if (k, r, d) in PAIR_CHECKS:
        return
    if (k, r, d) in ((5, 8, 14), (3, 9, 11)):
        # The low-row calculation at the next twist includes the two
        # residual curve families. They first occur without further marks.
        if not all_twists(k, d, i - 1) or not all_twists(k, k * (r + 1) - d, i):
            raise ArithmeticError("Residual flag tests")
        return
    if k == 2:
        if d == 7:
            if r != 8 or i != 3 or degree(k, 3) > r - 1 or not all_twists(k, 2 * (r + 1) - d, i):
                raise ArithmeticError("Space cubic and opposite orientation")
        elif d == 9 and i == 4:
            # At length four the only possible failure of the ambient
            # quartics has projection length two. The graph module has
            # projected generators in degrees 0 and 3 in its basic twist.
            if not graph_lift(k, 4) or degree(k, 4) > 5 or not all_twists(k, 2 * (r + 1) - d, i):
                raise ArithmeticError("Quartic graph and opposite orientation")
        elif d == 9:
            # The only non-Gorenstein local scheme of length three
            # has two-dimensional socle. Its dual cannot be cyclic.
            if not graph_lift(k, 4) or degree(k, i) > 4:
                raise ArithmeticError("Middle residual evaluation")
        elif d != 1 or r != 5 or degree(k, i) > 4:
            raise ArithmeticError("Octic graph ideal")
        return
    # Compare the ordinary signed flag count one twist higher, with both
    # evaluations generated. This uses no coefficient from that rank.
    D = k * (r + 1) - d
    if (
        section_gap(k, d) <= i
        or not all_twists(k, d, i)
        or not all_twists(k, D, i)
        or not one_mark_test(k, r + 1, d, i)
        or degree(k, i) > r
    ):
        raise ArithmeticError("Regular primitive incidence in the next twist")
    if i == 4 and k == 3 and (degree(k, 4) > 4 or sextic_cost_two() != 46):
        raise ArithmeticError("Sextic length-four test")


def sextic_eleven():
    """First residual graph and elliptic families at degree eleven on X6."""
    from bounds import check_maps, one_mark_test, tail
    from geometry import start
    from projection import profiles

    k, d, i = 3, 11, 4
    target = P(k, d) - i
    if target != 20 or 3 * d - m(k, 3) + tail(k, d, 4, d) >= target:
        raise ArithmeticError("Sextic equations")
    for a in (2, 3):
        u = min(d % (k * a), -d % (k * a))
        E = Q(a * d, 2) + Q(d * d, 2 * k * a) - target
        if E > start(k, a, u) or profiles(k, a, u, E) or Q(u, a) >= Q(k, 2):
            raise ArithmeticError("Full section at the extremal energy")
        for b in range(1, a):
            v = a - b
            for x in range(1, 1 + floor(Q(b * d, a) - Q(k * b * v, 2))):
                top = P(k, x) + v * x + P(k, d - x)
                if b > 1:
                    top -= section_gap(k, x)
                if v > 1:
                    top -= section_gap(k, d - x)
                if top >= target and (a != 2 or x not in (1, 2) or top != target):
                    raise ArithmeticError("Residual bound")

    def eta(x):
        return start(k, 1, x % k)

    t = d - k
    if eta(t) + i + Q(k, 4) - Q(t * t, 4 * k) >= start(k, 2, 1):
        raise ArithmeticError("Semistable primitive extension")
    split = [(x, eta(x) + eta(t - x) + Q(x * (t - x), k) - eta(t)) for x in range(1, t // 2 + 1)]
    if [(x, c) for x, c in split if c <= i] != [(1, 4), (2, 4)]:
        raise ArithmeticError("Sextic first extension")
    if (
        section_gap(k, 19) <= i
        or check_maps(k, 10, d, i)
        or not one_mark_test(k, 10, d, i, low_evaluation=True)
        or not lift_bound(k, 13, 3)
        or sextic_cost_two() != 46
    ):
        raise ArithmeticError("Sextic primitive or high-side tests")
    # Lift the linear relation through the extension over the threefold.
    # The elliptic restriction has two sections per unit of positive twist.
    N = lines(k)
    L = m(k, 1) + P(k, d) - d - i
    u, v = m(k, 3), m(k, 2)
    usual = 1 + (u - 4) - (v - 3)
    same = 4 + (u - 4) - v
    elliptic = (u - 6) - (v - 4)
    if (usual, same, elliptic, L) != (13, 13, 11, 13):
        raise ArithmeticError("Sextic projective dimensions")
    graphs = 2 * usual * N * (N - 1) + (2 * same - 4) * N
    residual = (4 * elliptic - 2 * 4) * N
    restored = (4 + 2 * 4) * N
    return sign(L) * (graphs + residual + restored)
