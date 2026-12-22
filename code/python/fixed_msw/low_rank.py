"""Rank-two local incidence models, qualified L2 in the data.

Euler counts at the prescribed polynomial. Restrict all matrix families to
nonzero determinant. No enumeration in a second stability condition.
See CALCULATION.md for the local hypotheses behind these rows.
"""

from math import comb

from fixed_quiver import quiver
from geometry import MODELS, lines, m, points, sign


def two_targets(a):
    """Fixed connected contribution for two *different* line targets.

    At q=1 take the negative simple residue after subtracting the product.
    The planes with either projection zero have already been removed.
    """
    g = comb(2 * a, 2) - 2 * comb(a, 2)
    dg = (2 * a - 2) * comb(2 * a, 2) - 2 * (a - 2) * comb(a, 2)
    if g != a * a:
        raise ArithmeticError("Double pole in the distinct-target logarithm")
    return a * a - (dg - (2 * a - 3) * g)


def neutral(k):
    """Three marks on a quadric. Include only genuine additional matrices."""
    e = MODELS[k][2]
    v = m(k, 2) - 3
    full = v * points(e, 3)
    if k == 3:
        jump = 4  # complete triple fibre
        matrices = comb(6, 3) - 4
    elif k == 2:
        jump = 4 * e + 2 * e  # full double fibre and a further quotient
        matrices = 3 * comb(5, 2) * e - 6 * e
    else:
        raise ValueError(k)
    return sign(m(k, 2) - 1) * (full + jump + matrices)


def single_graph():
    """X8, one mark. Quadrics miss the conjugate graph."""
    e = MODELS[2][2]
    ideal = 6 * (e + 2) + 2
    moving = comb(5, 2) - 2
    return lines(2) * (ideal + moving)


def repeated_plane(k, conics):
    """Two line targets, a simple conic and (on X6) an elliptic jump."""
    a, N = m(k, 1) - 2, lines(k)
    pair = two_targets(a) * comb(N, 2) + quiver(a, 2)[2][0] * N
    if k == 5:
        return pair + (comb(6, 2) - 2) * conics
    if k != 3:
        raise ValueError(k)
    # Pic^2 minus the jump point has Euler number -1. At the jump,
    # separate the ordinary four-space and the planes projecting onto
    # the fifth direction. On both ordinary loci delete a P^1.
    ordinary = comb(4, 2) - 2
    exceptional = -4
    elliptic = ordinary - ordinary + exceptional
    return pair + comb(4, 2) * conics + elliptic * N


def residual_marks(k, d):
    """Ordinary two-mark evaluation excess and the deleted planes.

    The residual rational curve J has Euler number 2. 'total' integrates
    e(C) over the planes for one residual support. 'contacts' counts
    incidences, not intersection multiplicities on a singular member.
    """
    e = MODELS[k][2]
    count, total, contacts, vertical = {
        (5, 3): (1, 0, 6, 0),
        (5, 4): (3, e + 2, 4, 0),
        (3, 2): (1, 0, 4, e + 2),
        (2, 1): (1, 2, 4, 2),
    }[k, d]
    flag = 2 * ((e + 2) * count + total) - contacts
    delta = flag + 2 * count + vertical
    # A zero-determinant parent, a coprime pencil, or a vertical map.
    nonmatrices = (
        2 * ((e - 2) * count + total - contacts) + 8 * count + contacts,
        2 * count,
        vertical,
    )
    if sum(nonmatrices) != delta:
        raise ArithmeticError("Residual mark mismatch")
    return delta, nonmatrices


def point_families(k, d):
    """Point kernels, pencils and projected fibres, per residual support."""
    e = MODELS[k][2]
    jump, (z1, z2, z3) = residual_marks(k, d)
    if (k, d) == (5, 3):
        flags = 4 * 5 * (e - 2) + (3 * 5 + 15) * 2
        pencils, vertical = comb(5, 2), 0
    elif (k, d) == (5, 4):
        flags = 5 * 6 * (e - 2) + (4 * 6 + 21) * 2
        pencils, vertical = comb(6, 2), 0
    elif (k, d) == (3, 2):
        flags = 12 * (e + 2) - 16 * 4 - 18 * 2 + 22 * 4
        pencils, vertical = comb(4, 2), 4 * (e + 2)
    elif (k, d) == (2, 1):
        flags = 12 * e + 2 * (18 - 12) + 2 * (16 - 12)
        pencils, vertical = comb(4, 2), 2 * 4
    else:
        raise ValueError((k, d))
    return jump + (flags - z1) + (pencils - z2) + (vertical - z3)


def cubic_pair_terms(e, N):
    """X5 point kernels for two distinct or coincident lines, plus new pencils."""
    different = 20 * (e - 4) + 4 * (10 + 6 + 18)
    repeated = 5 * (e - 2) + 2 * (3 + 15)
    # Two choices of line and point for the former, direction and point
    # of a ribbon for the latter.
    return -(different + 4) * comb(N, 2) - (repeated + 4) * N


def extra(k, d, i, conics, twisted, h13):
    """Return a full conditional index, or None when this chart is unavailable."""
    e = MODELS[k][2]
    N = lines(k)
    p2 = points(e, 2)
    B = p2 + 2 * e + 3
    if d == 0 and i == 3 and k in (3, 2):
        return neutral(k)
    if (k, d, i) == (2, 1, 1):
        return single_graph()
    if (k, d, i) == (5, 3, 1):
        return -8 * (twisted - e * conics) + 2 * conics + repeated_plane(k, conics)
    if i != 2:
        return None
    if (k, d) == (5, 2):
        ideal = B * conics - (e + 4) * comb(N, 2) - 2 * N
        return -8 * ideal - 6 * N * conics + comb(5, 2) * twisted
    if (k, d) == (3, 1):
        return -6 * B * N + repeated_plane(k, conics)
    if (k, d) == (5, 3):
        ideal = p2 * conics - (e + 2) * twisted + N * conics
        return 7 * ideal + point_families(k, d) * conics + cubic_pair_terms(e, N)
    if (k, d) == (5, 4):
        ideal = h13 + (e * e + 2 * p2 - 3) * N
        return 7 * ideal + point_families(k, d) * N
    if (k, d) == (3, 2):
        ideal = comb(N, 2) - (e + 2) * conics + p2 * N
        return 5 * ideal + point_families(k, d) * N
    if (k, d) == (2, 1):
        return 5 * B * N + point_families(k, d) * N
    return None
