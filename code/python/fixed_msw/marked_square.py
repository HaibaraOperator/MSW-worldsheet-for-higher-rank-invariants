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
