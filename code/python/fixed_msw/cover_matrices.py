"""Two marks on even charges of the double octic, both orientations.

Test the rank-one resolutions on ordinary three-space, the stability bounds
on the cover, and the dimensions of the two incidence germs independently.
"""

from fractions import Fraction as Q
from math import comb, floor

from bounds import middle, primitive_bound
from geometry import P, curve_family, m, sign, support
from graph_incidence import double_fibre


def chi(t):
    """Polynomial Euler characteristic on ordinary projective three-space."""
    return (t + 1) * (t + 2) * (t + 3) // 6


def presentation(a, t):
    """Resolve K0 on P3, check the constant term at the proper section,
    and compute the number of degree-t sections of its pullback to X8.
    """
    ranks = {2: (4, -4, 1), 3: (3, -2)}[a]

    def e(j):
        return sum(mult * chi(j - h) for h, mult in enumerate(ranks, 1))

    for j in range(-2, 4):
        # I_p and the plane unit shifted by 1-a.
        proper = chi(j) - 1 + chi(j + 1 - a) - chi(j - a)
        if e(j) != proper or e(j) != chi(j + 1) - (a * (j + 1) + 4 - a):
            raise ArithmeticError("Two limits of the same sheaf")
    tangent = 1 - sum(mult * e(h) for h, mult in enumerate(ranks, 1))
    if tangent != 4 * a:
        raise ArithmeticError("Ordinary deformation dimension")
    # At t=2 for the conic, the last two terms on the cover have
    # equal top cohomology connected by the four independent variables.
    if t < 2 or (t == 2 and (a != 2 or ranks[1] * m(2, 0) + ranks[2] * m(2, 1) != 0)):
        raise ArithmeticError("Unaccounted higher cohomology")
    return tangent, e(t) + e(t - 4)


def cover_term(r, d, nets):
    k, D = 2, 2 * r - d
    a, b = D // 2, d // 2
    if (a, b) not in ((2, 1), (3, 1), (3, 2), (3, 3)) or not middle(k, r, d, 2):
        raise ValueError((r, d))
    V = support(k, r, d)
    if any(2 * P(k, t) >= r * t for t in range(1, d + 1)):
        raise ArithmeticError("Ordinary section")
    delta = Q(D, r) - 1
    lim = (r - 1) * delta
    costs = [
        support(k, r, D)
        - 2
        - m(k, r - 1)
        + (r - 1) * x
        - P(k, x)
        - primitive_bound(k, D - k * (r - 1) - x)
        for x in range(floor(lim) + 1)
    ]
    if not 0 <= delta < 1 or lim >= 2 or costs != ([-2, 3] if lim >= 1 else [-2]):
        raise ArithmeticError("Possible proper section")
    mu = -r + Q(d, r)
    if 1 - 2 * a > mu or (1 - 2 * a == mu) != (a == b):
        raise ArithmeticError("Primitive kernel slope")
    B = m(k, b) - m(k, b - 1)
    A = m(k, a) - m(k, a - 1)
    if a == b and (r * A >= V - 2 or r * (m(k, r - 1) - 2) <= (r - 1) * (V - 2)):
        raise ArithmeticError("Equal-slope kernel or image")
    # Primitive curve tests made on either half of the same pair.
    if double_fibre(10, D) != 12 or (b > 1 and double_fibre(10, d) != 12):
        raise ArithmeticError("Fibre incidence")
    tang, W = presentation(a, r - 1)
    tau = 1 if r - 1 < 4 else 2
    M = m(k, r - 1) - tau
    if W != support(k, r, D) - 2 or B + M != W:
        raise ArithmeticError("Section rank at a proper limit")
    dim = tang + W - 1
    curves, base = curve_family(k, d)
    n = base + V - 1
    # The projected point has three coordinates. A plane through it
    # has dimension two. The remaining low equation is projective
    # modulo that plane, also for the distinguished row of a pencil.
    singular = 3 + 2 + (B - 1) + (V - 1 - 3 - tau)
    if (
        singular != n + 5 - 2 * (2 + tau)
        or dim != singular + 1
        or sign(dim) != sign(n)
        or sign(dim) != sign(W - 1)
    ):
        raise ArithmeticError("High singular family")
    if b > 1 and n + 5 - 8 + 1 != 4 * b + V - 3:
        raise ArithmeticError("Low singular family")
    high = curves * (2 + 2 * 2) if b == 1 else 4 * 3 * B
    proper = 4 * 3 * M
    full = (comb(4, 2) // 2 if a == 2 else nets) * W
    if high + proper != 12 * W:
        raise ArithmeticError("Restored support dimension")
    return sign(n) * high + sign(dim) * (proper + full)
