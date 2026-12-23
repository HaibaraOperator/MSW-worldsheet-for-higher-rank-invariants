"""Boundary curves on X5 with a line and a maximal degree-(d-1) member.

Use only fixed-polynomial tests. See QUINTIC_FLAGS.md for the geometry.
"""

from fractions import Fraction as Q
from math import ceil, comb

from bounds import check_maps, lift_bound, one_mark_test, section_gap, tail
from geometry import P, conics, curve_family, lines, m, sign, start, support
from projection import profiles
from two_marks import incidence, quartic_cost_two, trace_polynomial


def tests(d, i):
    """Possible hyperplane cohomology failures and minimal equations."""
    k = 5

    def eta(x):
        return start(k, 1, x % k)

    t = d - k
    E = eta(t) + i
    u = min(d % (2 * k), -d % (2 * k))
    if E + Q(k, 4) - Q(t * t, 4 * k) >= start(k, 2, u):
        raise ArithmeticError("Semistable lift")
    split = [
        (x, eta(x) + eta(t - x) + Q(x * (t - x), k) - eta(t)) for x in range(1, ceil(Q(t, 2)))
    ]
    if [(x, c) for x, c in split if c <= i] != [(1, i)]:
        raise ArithmeticError("Primitive split")
    target = P(k, d) - i
    if target != P(k, d - 1):
        raise ArithmeticError("Not the first residual line")
    rest = []
    for a in range(2, 6):
        hilbert = (a - 1) * d - m(k, a - 1) + tail(k, d, a, d)
        if hilbert < target:
            continue
        u = min(d % (k * a), -d % (k * a))
        ceiling = Q(a * d, 2) + Q(d * d, 2 * k * a) - target
        if ceiling >= 0:
            if (d, a, u, ceiling) != (18, 3, 3, Q(14, 5)):
                raise ArithmeticError("Unresolved minimal equation")
            # An equal-slope split is too costly. No section in the
            # negative orientation. In the positive one it must be full.
            if Q(k * a * (a - 1), 8) <= ceiling or profiles(k, a, u, ceiling):
                raise ArithmeticError("Cubic projection")
            if Q(u, a) >= Q(k, 2) or start(k, a, u) <= ceiling:
                raise ArithmeticError("Cubic section")
        for b in range(1, a):
            v = a - b
            for x in range(1, ceil(Q(b * d, a) - Q(k * b * v, 2))):
                top = P(k, x) + v * x + P(k, d - x)
                if b > 1:
                    top -= section_gap(k, x)
                if v > 1:
                    top -= section_gap(k, d - x)
                if top >= target:
                    rest.append((a, b, x, top))
    if rest != [(2, 1, 1, target)] or 5 * d - m(k, 5) + tail(k, d, 6, d) >= target:
        raise ArithmeticError("Minimal split")


def conic_and_line(r):
    """One ordered residual line per maximal conic flag through its cut."""
    k, d, i = 5, 18, 4
    tests(d, i)
    D = k * r - d
    if r not in (9, 10) or check_maps(k, r, d, i) or section_gap(k, D) <= i:
        raise ArithmeticError("Degree eighteen map")
    if not one_mark_test(k, r, d, i, low_evaluation=True) or not lift_bound(k, D - 2 * k, 3):
        raise ArithmeticError("High first jet or cost-three comparison")
    low = m(k, 1) + P(k, d) - d - 2
    U = support(k, r, d) - 2
    if not quartic_cost_two() or trace_polynomial() != 12 or incidence(low, U) != 22:
        raise ArithmeticError("Cost-two incidence")
    if min(D, d) <= 2 * k or any(2 * P(k, x) >= r * x for x in range(1, d + 1)):
        raise ArithmeticError("Section uniqueness")
    base, dim = curve_family(k, d - 1)
    rank = m(k, 1) + P(k, d - 1) - (d - 1)
    # The conic spans a plane. Require the divisor on the chosen
    # hyperplane through it to contain the unique cut with the line.
    hyperplanes = m(k, 1) - 3
    if (base, dim) != (conics() * hyperplanes * rank, hyperplanes + rank - 2):
        raise ArithmeticError("Maximal conic flag")
    return sign(dim - 1) * lines(k) * conics() * hyperplanes * (rank - 1)


def net_rank():
    """Common factor test on the three quadrics, reduced modulo H.

    The rows are coefficient equations for x_i v_j - x_j v_i.
    A surviving triple of quadrics must be a linear multiple of x.
    """
    from itertools import combinations, combinations_with_replacement

    src = list(combinations_with_replacement(range(4), 2))
    mat = {}
    for a, b in combinations(range(3), 2):
        for j, t in enumerate(src):
            for x, y, c in [(a, b, 1), (b, a, -1)]:
                key = a, b, tuple(sorted((x,) + t))
                mat.setdefault(key, [0] * (3 * len(src)))[y * len(src) + j] += c
    pivots = {}
    for row in mat.values():
        while any(row):
            j = next(a for a, t in enumerate(row) if t)
            if j not in pivots:
                pivots[j] = [Q(a, row[j]) for a in row]
                break
            row = [x - row[j] * y for x, y in zip(row, pivots[j])]
    return len(pivots), 3 * len(src) - len(pivots)


def pair_dimensions(a, equal):
    """Dimension of the space of extensions before projectivizing."""
    k = 5
    # Lift the extension over X, then lift the hyperplane relation and
    # divide by a triangular change of basis between the two line ideals.
    extension = 2 * (a - 1) if equal else a - 2
    lifts = m(k, a) - (a + 1)
    basis = m(k, a - 1) - (0 if equal else a)
    return extension + lifts - basis


def deleted(a, equal):
    """Euler number of the zero-section part of the projective bundle."""
    if not equal:
        return a  # unique common hyperplane and a polynomial of degree a-1
    # On the plane parametrizing the hyperplanes through the line, the
    # two conormal quadratics have zero, one or two common roots.
    # The incidence has Euler number two with three double fibres.
    double = 3
    single = 2 - 2 * double
    general = 3 - single - double
    return sum(number * max(0, a - 3 + c) for c, number in enumerate((general, single, double)))


def restored(a, equal):
    """Integrate by length of the image quotient instead of using the hull."""
    if not equal:
        return a
    # The divisor of zeros on the graph has length n=a-4+c.
    # Off the three vertical pencils the normalization is the graph line
    # minus the six preimages over the three double points.
    # The complement of that plane quartic has Euler number four.
    return 4 * (a - 3) + (2 - 6) * (a - 2) + 3 * (a - 1)


def collision(low, high, weight, aux):
    """Change of the two nonzero-unit strata at a missed double point.

    low and high are the original, unmarked dimensions. weight is the
    primitive single-point Euler factor. aux is the deleted high fibre.
    """
    # Unit image. Conditions from the low section on a length-two scheme.
    unit_normal = (high - 2) + (high - 3) + (low - 2) * (high - 4)
    unit_missed = (high - 2) + (low - 1) * (high - 4)
    # Nilpotent image.
    nil_normal = (low - 1) * weight - (low - 2) * aux
    nil_missed = (low - 1) * (weight - aux)
    return unit_missed + nil_missed - unit_normal - nil_normal


def two_lines(r, a):
    """Return the additional signed curve factor at degree 5a+2."""
    k, d, i = 5, 5 * a + 2, a
    tests(d, i)
    D = k * r - d
    if a not in (3, 4) or not 2 * d < k * r or check_maps(k, r, d, i):
        raise ArithmeticError("Residual line map")
    if section_gap(k, D) <= i or any(2 * P(k, x) >= r * x for x in range(1, d + 1)):
        raise ArithmeticError("Complement or section uniqueness")
    if not one_mark_test(k, r, d, i, low_evaluation=True):
        raise ArithmeticError("Cost before the first miss")
    low = m(k, 1) + P(k, d) - d - i
    U = support(k, r, d) - i
    if a == 4:
        if not lift_bound(k, D - 2 * k, 3) or not quartic_cost_two() or trace_polynomial() != 12:
            raise ArithmeticError("Double mark on the ribbon")
        if incidence(low + 2, U + 2) != 22:
            raise ArithmeticError("Two-mark incidence")
    if U != m(k, r - 1) + m(k, 1) + P(k, D) - D - i:
        raise ArithmeticError("High and low dimensions")
    N = lines(k)
    extra = 0
    for equal in (False, True):
        width = pair_dimensions(a, equal)
        if width != low or restored(a, equal) != deleted(a, equal):
            raise ArithmeticError("Line incidence")
        dim = 2 + width - 1
        if dim % 2 != (low - 1) % 2:
            raise ArithmeticError("Residual sign")
        number = N if equal else N * (N - 1)
        extra += number * sign(dim) * (3 * width - deleted(a, equal))
        extra += number * sign(low - 1) * restored(a, equal)
    return extra


def residue_pairing(roots):
    """Anti-triangular multiplication pairing in a divisor algebra on a line."""
    from itertools import permutations

    f = [1]
    for r in roots:
        c = [0] * (len(f) + 1)
        for i, x in enumerate(f):
            c[i] -= x * r
            c[i + 1] += x
        f = c
    n = len(roots)
    v = [0] * (n - 1) + [1]
    for i in range(n, 2 * n - 1):
        v.append(-sum(a * b for a, b in zip(f[:-1], v[i - n : i])))
    det = 0
    for perm in permutations(range(n)):
        z = 1
        for i, j in enumerate(perm):
            z *= v[i + j] * sign(sum(t > j for t in perm[:i]))
        det += z
    return det


def miss_checks():
    """Verify the restored multiplicity with undetermined local weights."""
    from itertools import product

    count = 0
    for n in range(1, 4):
        for roots in product((-2, 0, 3), repeat=n):
            if residue_pairing(roots) != sign(n * (n - 1) // 2):
                raise ArithmeticError("Deficient divisor pairing")
            count += 1
    for a in (3, 4):
        for r in range(2 * a + 1, 11):
            d = 5 * a + 2
            low = m(5, 1) + P(5, d) - d - a
            U = support(5, r, d) - a
            # z is the primitive tangent parity. Each polynomial identity
            # is affine in the intrinsic weights, tested on both basis values.
            for z, primitive, w1, w2 in product(range(2), repeat=4):
                e = sign(z)
                w_lambda = sign(z + low + 1) * sign(low + 1)
                ordinary = U * low * primitive
                for n in range(a):
                    # Sum over the projective directions of the unit.
                    # Smooth divisors of length up to three, one point
                    # on any module, and two marks on a line bundle.
                    terms = [(n, -n)]
                    if n == 1:
                        terms.append((w1, -w1))
                    if n == 2:
                        terms.append((w1 + w2, -w1 - w2))
                        if a == 4:
                            terms.append((1 + w2, collision(low + 2, U + 2, w1, w2)))
                    for reverse, subtraction in terms:
                        pure = e * U * (low * e * primitive + w_lambda) + (low + 1) * reverse
                        if pure + subtraction - low * reverse != ordinary + U:
                            raise ArithmeticError("Restored multiplicity")
                        count += 1
    return count


def plane_splits(i):
    """Exhaust the primitive and support tests on a quadric, including ties."""
    k = 5
    if i not in (3, 4):
        raise ValueError(i)
    d = 10 + i
    t = d - k
    target = P(k, d) - i
    if 2 * d - m(k, 2) + tail(k, d, 3, d) >= target:
        raise ArithmeticError("No quadric")
    E = start(k, 2, i)
    if E != d + Q(d * d, 20) - target or E != start(k, 1, i) + i + Q(5, 4) - Q(t * t, 20):
        raise ArithmeticError("Quadric equality")
    if profiles(k, 2, i, E) or Q(i, 2) >= Q(k, 2):
        raise ArithmeticError("Full section on the quadric")
    residual = []
    primitive = []
    for x in range(1, 1 + t // 2):
        u = P(k, x) + x + P(k, d - x)
        if u >= target:
            residual.append((x, u))
        c = start(k, 1, x % k) + start(k, 1, (t - x) % k) + Q(x * (t - x), k) - start(k, 1, i)
        if c <= i:
            primitive.append((x, c))
    if residual != [(1, target), (i, target)] or primitive != [(1, i), (i, i)]:
        raise ArithmeticError("Quadric and primitive splits")
    if 2 * i >= t or target != P(k, d - 1) or target != P(k, 10) + P(k, i) + i:
        raise ArithmeticError("Residual degrees")


def plane_boundary(r, i):
    """A line on a conic flag, or a residual plane cubic or quartic."""
    k = 5
    d = 10 + i
    plane_splits(i)
    # check_maps tests the complement only if a twisted signature occurs.
    if r not in range(2 * i + 1, 11) or check_maps(k, r, d, i):
        raise ArithmeticError("Complement at the quadric boundary")
    if not one_mark_test(k, r, d, i, low_evaluation=True):
        raise ArithmeticError("High evaluation at the preceding cost")
    N, C = lines(k), conics()
    low = m(k, 1) + P(k, d) - d - i
    if low not in (10, 12):
        raise ArithmeticError("Low primitive dimension")
    base, dim = curve_family(k, d - 1)
    if (base, dim) != (2 * C * (low + 1), low + 1):
        raise ArithmeticError("Maximal conic flag")
    residual_line = sign(dim - 1) * 2 * low * N * C
    curves, moving = curve_family(k, i)
    if (curves, moving) != ((C, 0) if i == 3 else (3 * N, 2)):
        raise ArithmeticError("Primitive plane curve")
    span = 3
    q = m(k, 2) - comb(span + 1, 2)
    width = q - (m(k, 1) - span)
    # The quartic has one additional deformation of the target bundle.
    ambient = (m(k, 1) - 1) + (width - 1) + moving + int(i == 4)
    deleted_value = 2 * span
    split = sign(ambient) * curves * (m(k, 1) * width - deleted_value)
    # Check the dimension sign of the smooth auxiliary presentation.
    restored_value = sign(low - 1) * sign(low + 1 - ambient) * curves * deleted_value
    if restored_value != sign(ambient) * curves * deleted_value:
        raise ArithmeticError("Divisor weight")
    extra = 0
    if i == 4:

        def section(t):
            return 3 * m(k, t) - (m(k, t + 1) - (t + 2))

        if (section(0), section(1), section(2)) != (0, 3, 14) or section(2) - 1 != ambient:
            raise ArithmeticError("Quartic kernel sections")
        extra = sign(ambient) * N * (section(2) - m(k, 1) * section(1))
    return residual_line + split + restored_value + extra


def plane_pairings():
    """Check the missing functional, parity and unit cancellation."""
    from itertools import product

    checks = 0
    for i in (3, 4):
        for roots in product((-1, 0, 1), repeat=i):
            if residue_pairing(roots) != sign(i * (i - 1) // 2):
                raise ArithmeticError("Plane divisor pairing")
            checks += 1
        for r in range(2 * i + 1, 11):
            V = support(5, r, 10 + i)
            low = 5 + P(5, 10 + i) - (10 + i) - i
            dim = 10 if i == 3 else 13
            for z, primitive, unit in product(range(2), repeat=3):
                auxiliary = sign(z + low + 1 - dim)
                ordinary = (V - i) * low * primitive + low * unit
                signed = (
                    sign(z) * ((V - i) * (low * sign(z) * primitive + auxiliary))
                    + (low + 1) * unit
                )
                if sign(V + low - i) * (signed - ordinary - unit) != sign(V - i - 1 + dim) * (
                    V - i
                ):
                    raise ArithmeticError("Plane presentation sign")
                checks += 1
    return checks


def ordered_complement(a):
    """Additional matrix term for D=5a+2 at r=2a, including coincidences.

    At a=2 this is only the ordered-line term. The complementary conic
    in degree twelve is accounted for separately in graph_matrices.py.
    """
    from bounds import both_orientations, primitive_bound

    if a not in (2, 3, 4):
        raise ValueError(a)
    k, r, d, D = 5, 2 * a, 5 * a - 2, 5 * a + 2
    if a > 2:
        tests(D, a)
    if (
        any(both_orientations(k, r, d, t) for t in range(a + 1))
        or any(check_maps(k, r, d, t) for t in range(a))
        or any(2 * P(k, t) >= r * t for t in range(1, D + 1))
    ):
        raise ArithmeticError("Section and uniqueness checks")
    if section_gap(k, D) != a or section_gap(k, d) != a:
        raise ArithmeticError("Nonplanar thresholds")
    delta = Q(D, r) - Q(k, 2)
    mu = -Q(k * r, 2) + Q(d, r)
    if not (
        1 < (r - 1) * delta < 2 < k * (a - 1)
        and 0 < delta < Q(k, 2)
        and k * (Q(1, 2) - a) - 1 < mu < -Q(k * (r + 1), 2) + k - Q(1, r - 1)
        and -Q(k * a, 2) - Q(1, a) > mu
    ):
        raise ArithmeticError("Pivots on complementary lines")
    high = support(k, r, D) - a
    gain = [
        high - m(k, r - 1) + (r - 1) * x - P(k, x) - primitive_bound(k, D - k * (r - 1) - x)
        for x in range(2)
    ]
    if gain != [-a, 0]:
        raise ArithmeticError("Saturation on complementary lines")
    s = m(k, 1)
    z = s - 2
    q = m(k, a) - (a + 1) - m(k, a - 1)
    M = m(k, r - 1) - r
    low = s + P(k, d) - d - a
    ell = s + P(k, D) - D - a
    if high != M + q or min(ell, q, low) < 1:
        raise ArithmeticError("Rank of the second column")
    N = lines(k)
    value = 0
    for repeated in (False, True):
        weight = N if repeated else N * (N - 1)
        if pair_dimensions(a, repeated) != ell:
            raise ArithmeticError("Pair width")
        # Parameter dimension from the four entries, extension and frames.
        hom = 2 * (m(k, a) - a - 1) + M + z
        ext = 2 * (a - 1) if repeated else a - 2
        aut_target = 2 + m(k, a - 1) - (0 if repeated else a)
        aut_source = 2 + m(k, a - 1)
        dim = hom + ext - aut_target - aut_source + 1
        if dim != (z - 1) + (q - 1) + (ell + M - 1):
            raise ArithmeticError("Ordered-line presentation dimension")
        # An exceptional class v and a nonzero lower entry f. Delete the
        # zero determinants via v(f), restore them via the dual section.
        omit = restore = 0
        if repeated:
            for c, hyperplanes in enumerate((4, -4, 3)):
                n = a - 4 + c
                if n < 0:
                    continue
                count = hyperplanes * (n + 1)
                rank = 2 * a - max(0, a - (4 - c))
                if q - rank != low + n:
                    raise ArithmeticError("Conormal syzygy and dual section")
                omit += count * (q - rank)
                restore += count * (low + n)
        else:
            if q - (a + 1) != low + a - 1:
                raise ArithmeticError("Skew restriction and dual section")
            omit = a * (q - (a + 1))
            restore = a * (low + a - 1)
        if omit != restore or deleted(a, repeated) < 1:
            raise ArithmeticError("Missing determinants")
        value += weight * sign(dim) * (z * q * (M + ell) - omit + restore)
    return value
