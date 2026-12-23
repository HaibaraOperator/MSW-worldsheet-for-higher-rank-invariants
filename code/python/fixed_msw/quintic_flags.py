"""Boundary curves on X5 with a line and a maximal degree-(d-1) member.

Use only fixed-polynomial tests. See QUINTIC_FLAGS.md for the geometry.
"""

from fractions import Fraction as Q
from math import ceil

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
