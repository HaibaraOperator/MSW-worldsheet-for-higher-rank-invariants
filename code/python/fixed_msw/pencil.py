"""Small residual systems at a fixed pencil subcurve, flag P.

These are conditional on the boundary and weight hypotheses in
CALCULATION.md. Only a complete proposed coefficient is returned.
"""

from math import comb

from geometry import MODELS, lines, m, sign


def simple(s, product, vanishing, cost):
    """One projective linear relation with independent entries."""
    n = 2 * s - product
    return sign(n - 1 + cost) * (n - 2 * vanishing)


def pair_surface(k):
    """Euler number of a smooth degree-five surface in ordinary P^3."""
    if k != 5:
        raise ValueError(k)
    return k * (k * k - 4 * k + 6)


def second_quintic(e, N, C, U):
    """Degree seven. Correct the regular primitive reduction at cost two."""
    S = pair_surface(5)
    # Ground conic. One quotient killing the unit, its flags, and
    # the double-divisor adjustment. Six nonfree generator incidences.
    z, Y, J = 2, -4, 6
    M = (z - 1) * e + Y + J
    marked_ground = 2 * M + (2 * z - J) + 2 * z
    # A simple conic relation of cost one, with a canonical mark.
    pencil_points = 2 * (e - Y) + 2
    residual_points = 2 + (2 - J)
    conic_marks = pencil_points + residual_points
    # Coprime quadratic pencil on a conic and its independent relation.
    quadratic = (3 - 2) * (5 - 2 * 2)
    # Distinct lines. Integrate the marked blowup, remove the ordinary
    # marked primitive part, and add the two possible degree-one pencils.
    pencil_over_pair = 4 * e + 2 * S + 2 * 4
    other_marks = 2 * (8 + 4)
    marked_pair = -(pencil_over_pair + other_marks) + 2 * S
    pair_pencils = -2 * 2
    # Double line. Three singular hyperplanes with a cyclic quotient.
    # Each has four planar section choices. Include the independent
    # pencils over the conormal directions, then remove the ordinary term.
    cyclic = 3 * 4
    independent = 2 * 2 * 2 - 3 * 2
    ribbon = -cyclic - independent + 2 * 3
    return (
        (marked_ground + conic_marks + quadratic) * C
        + (marked_pair + pair_pencils) * U
        + ribbon * N
    )


def correct(k, d, i, regular, C, T):
    """Input is the regular planar expression, including the primitive marks."""
    N, s, e = lines(k), m(k, 1), MODELS[k][2]
    U = comb(N, 2)
    b = list(regular)
    if (k, d) == (5, 7):
        # The ordered hyperplanes lie in P^2 x P^2 blown up at one point.
        pair = -(3 * 3 - 1 + 4) + 3
        marked = 2 * (s - 3)
        b[1] += (marked + simple(s, 4, 2, 1)) * C + pair * U
        if i == 2:
            b[2] += second_quintic(e, N, C, U)
    elif (k, d, i) == (5, 8, 2):
        # At cost two the simple relation belongs to a twisted cubic.
        # The residual elliptic family has Euler number zero.
        b[2] += (2 + simple(s, 5, 1, 2)) * T - 3 * 2 * N * C
    elif (k, d, i) == (3, 5, 2):
        # The disjoint elliptic and pencil configuration occurs once
        # per graph at the special Picard point.
        b[2] += (-2 + simple(s, 4, 1, 2)) * C + 2 * 2 * U + N
    else:
        raise ValueError((k, d, i))
    return b
