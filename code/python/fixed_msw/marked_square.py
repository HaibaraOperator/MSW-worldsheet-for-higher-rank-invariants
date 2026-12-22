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
