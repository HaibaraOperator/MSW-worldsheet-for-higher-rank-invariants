"""A marked two-by-two square, all subspace tests at one polynomial.

The coefficient of (q-1)^(-1) is taken *after* subtracting the
equal-polynomial product. The q here is the affine-line class.
See CALCULATION.md for the three quotient types and the signs.
"""

from fractions import Fraction as Q
from math import comb

from geometry import MODELS, m


def grass(n):
    """Value and first derivative of the class of Gr(2,n) at 1."""
    val = comb(n, 2)
    return val, (n - 2) * val


def weights(s):
    g, dg = grass(2 * s - 2)
    h, dh = grass(s - 1)
    p, _ = grass(s - 2)
    mult = (s - 1) ** 2
    if g - 2 * h != mult:
        raise ArithmeticError("Split term does not cancel")
    # Count columns after dividing by GL(U), then remove the common
    # image lines. The common kernel of two dependent marks is forbidden.
    # A. Distinct points, ordinary evaluations.
    distinct = dg - 2 * dh + (2 * s - 2) * p - (2 * s - 2) * mult
    # B. Curvilinear length two. The stabilizer of the regular module
    # has class q(q-1). Its projected tangent contributes one copy.
    tangent = g - h - p + (2 * s - 1) * p
    # C. k_p + k_p, both directions independent. The determinant
    # Milnor fibre at the zero triple has no constant or linear term.
    split = Q(dg - 2 * dh - h, 2) - Q(3 * mult, 4) - s * mult
    # One product for distinct positions, half a product on the diagonal.
    product = ((s - 2) - s) * mult
    return (product - distinct, Q(product, 2) - 3 * tangent - split, -(2 * s - 2) * (s - 2))


def marked_square(k):
    s, e = m(k, 1), MODELS[k][2]
    distinct, same, extra = weights(s)
    # Failure of separation by H on length-two schemes. The whole double
    # fibre on X8, the residual of one point in a triple fibre on X6.
    vertical = {5: 0, 3: e, 2: 4}[k]
    return distinct * Q(e * (e - 1), 2) + same * e + extra * vertical


def fixed_log(s):
    """Independent unnormalized flag calculation, using ordered column frames.

    Numerators include the equal-polynomial extension stack before taking the
    residue. The three returned weights multiply unordered pairs, points,
    and the locus of vertical cyclic quotients respectively.
    """
    from fixed_quiver import add, at_one, mul, onto, scale, shift

    one = (1,)
    q = (0, 1)
    t = (-1, 1)
    gl = onto(2, 2)

    def diff(a, b):
        return add(a, scale(b, -1))

    def residue(num, den):
        b = at_one(den, len(den) - 1)
        j = next(i for i, x in enumerate(b) if x)
        a = at_one(num, j)
        if any(a[: j - 1]):
            raise ArithmeticError("Uncancelled stack pole")
        return -Q(a[j - 1], b[j])

    def columns(a):
        return onto(a, 2)

    def marked(kind, delta):
        # A frame on the plane of columns divides by GL(2).
        n = columns(2 * s - 2)
        low = columns(s - 1)
        p = columns(s - delta)
        if kind == "split":
            return diff(n, mul(add(q, one), low)), mul(gl, gl)
        if kind == "distinct":
            n = diff(diff(n, scale(low, 2)), mul(t, p))
            aut = mul(t, t)
        else:
            n = diff(diff(n, low), shift(p, 1))
            aut = mul(q, t)
        # Dependent generators give a graph modulo scalar endomorphisms.
        extra = mul(diff(shift(one, 2 * s - 1), one), p)
        return add(mul(n, mul(t, t)), mul(extra, aut)), mul(mul(gl, aut), mul(t, t))

    def count(kind, delta=2):
        num, den = marked(kind, delta)
        if kind == "cyclic":
            return residue(num, den)
        # Direct enumeration of the two primitive constituents and the
        # triangular extension block. Dimensions jump by two at the diagonal.
        same = kind == "split"
        f = add(shift(one, s - 1), (-1,))
        flag = shift(mul(f, f), s if same else s - 2)
        divisor = mul(mul(t, t), mul(t, t))
        num = diff(mul(num, divisor), scale(mul(den, flag), Q(1, 2) if same else 1))
        return residue(num, mul(den, divisor))

    a = count("distinct")
    b = count("cyclic")
    jump = count("distinct", 1) - a
    if jump != count("cyclic", 1) - b:
        raise ArithmeticError("Unequal vertical increments")
    return a, 3 * b + count("split"), jump


def tests(k):
    """Filtered projection, section types and the independent flag residue."""
    from bounds import section_gap
    from geometry import start
    from projection import profiles

    w = MODELS[k][3]
    a = start(k, 2, k)
    top = tuple((2, -2 * j * w) for j in range(k))
    if profiles(k, 2, k, a + 1) or profiles(k, 2, k, a + 2) != [(0, top)]:
        raise ArithmeticError("Unexpected sectionless profile")
    if section_gap(k, k) <= 2 or profiles(k, 1, 0, 2):
        raise ArithmeticError("Primitive or full-section competitor")
    s = m(k, 1)
    if fixed_log(s) != weights(s):
        raise ArithmeticError("Marked square residue")
    return True


def regular_euler(num, den):
    """Cancel powers of q-1 before evaluating at 1. No floating limits."""
    from fixed_quiver import at_one
    from geometry import exact

    b = at_one(den, len(den) - 1)
    j = next(i for i, x in enumerate(b) if x)
    a = at_one(num, j)
    if any(a[:j]):
        raise ArithmeticError("Uncancelled stabilizer pole", a, b)
    return exact(Q(a[j], b[j]))


def triple_weights(s, j=3):
    """Four cyclic quotient types, then three noncyclic ones at ordinary positions.

    j is the linear evaluation rank on the cyclic algebra. For j=2 these
    are baseline weights before coincidences in the projection. j=1 is
    the whole triple fibre. It is curvilinear at each point.
    """
    from fixed_quiver import add, gaussian, mul, scale, shift

    if j not in (1, 2, 3) or s not in (4, 5):
        raise ValueError((s, j))
    p1 = (1, 1)
    delta = 2 if j == 1 else 3

    def g(n):
        return gaussian(n, 2)

    a = g(2 * s - delta)
    graph = shift(g(s - delta + 1), 2 * s - 2)
    c = []
    for f, bad in zip((3, 2, 1, 1), ((-3, 3), (-1, 2), (0, 1), (0, 1, 1))):
        planar = len(c) == 3
        if planar and j == 1:
            break
        # Planes of generators, bad directions, incidences with length two.
        planes = (1 - f, 1, 1)
        good = add(planes, scale(bad, -1))
        two = () if planar else shift(bad, 1)
        units = add(add(mul(planes, p1), scale(bad, -1)), scale(two, -1))
        num = add(mul(good, a), mul(bad, graph))
        num = add(num, scale(mul(two, g(s - min(2, j))), -1))
        num = add(num, scale(mul(units, g(s - j)), -1))
        den = shift(((1,), (-1, 1), (1, -2, 1))[f - 1], 3 - f)
        dependent = (2 * s - 1) * comb(s - j, 2)
        c.append(regular_euler(num, den) + dependent)
    if j != 3:
        return tuple(c)
    # A double simple plus another point and a tangent plus a simple at
    # one point have different groups but the same quotient polynomial.
    split = regular_euler(add(graph, scale(shift(g(s - 2), 1), -1)), (0, -1, 1))
    dual = comb(2 * s - 3, 2) - 2 * comb(s - 2, 2)
    return (*c, split, split, dual)


def three_vertical(k, e):
    """Integrate corrections pointwise on the base of the cover."""
    from fixed_quiver import add, gaussian, mul, scale, shift

    if k == 5:
        return 0
    s = m(k, 1)
    diff = add(gaussian(s - 1, 2), scale(gaussian(s - 2, 2), -1))
    # Extra weight of a separated vertical pair. The two local corrections
    # on a planar algebra and its dual cancel. The noncyclic jump agrees.
    jump = regular_euler(mul(diff, add(shift((1,), 2 * s - 2), (0, -1))), (-1, 1))
    triple = {}
    if k == 3:
        triple = {
            3 - i: u - v
            for i, (u, v) in enumerate(zip(triple_weights(s, 1), triple_weights(s, 2)))
        }
    fibres = []
    for f in range(1, k + 1):
        v = 1 if k == 2 else f
        fibres.append(jump * (v * (e - f) + f * (f - 1) + int(f < k)) + triple.get(f, 0))
    # Only the integrals of 1 and f are needed. Check affine dependence.
    slope = fibres[1] - fibres[0]
    intercept = fibres[0] - slope
    if any(t != intercept + f * slope for f, t in enumerate(fibres, 1)):
        raise ArithmeticError("Unknown ramification stratum")
    return 4 * intercept + e * slope


def square_three(k, neutral):
    """Three finite marks on a square and the isolated CM alternative."""
    from bounds import section_gap
    from geometry import points, sign, start
    from pencil_marks import primitive_unit
    from projection import profiles

    _, _, e, w = MODELS[k]
    s = m(k, 1)
    top = tuple((2, -2 * j * w) for j in range(k))
    if profiles(k, 2, k, start(k, 2, k) + 3) != [(1, top)] or section_gap(k, k) != 4:
        raise ArithmeticError("Extra hull type at three marks")
    if profiles(k, 1, 0, 1) or m(k, 2) - k != 2 * s:
        raise ArithmeticError("Primitive quotient or quadric dimension")
    unit = primitive_unit(k)
    if unit != primitive_unit(k, (3, 19, 307, 4919, 91841)):
        raise ArithmeticError("Hyperplane integral")
    intrinsic = neutral - sign(s - 1) * unit
    cm = sign(s) * (s - 3) * (2 * s - 3) * intrinsic
    base = triple_weights(s)
    diffs = {x - y for x, y in zip(triple_weights(s, 2), base)}
    if len(diffs) != 1:
        raise ArithmeticError("Nonuniform linear evaluation jump")
    # Euler numbers of the seven position strata, ignoring projection.
    sizes = (e * (e - 1) * (e - 2) // 6, 3 * e * (e - 1), 3 * e, 3 * e, e * (e - 1), 3 * e, 3 * e)
    square = sum(x * y for x, y in zip(base, sizes))
    rank_drop = unit - (s - 3) * points(e, 3) - 4 * int(k == 3)
    square += diffs.pop() * rank_drop + three_vertical(k, e)
    return cm - square
