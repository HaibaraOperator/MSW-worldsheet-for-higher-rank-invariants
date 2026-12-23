"""Incidence calculations in ranks two through six, flags G and J.

Euler counts at the prescribed polynomial. Restrict all matrix families to
nonzero determinant. No enumeration in a second stability condition.
See CALCULATION.md for the deformation calculations behind these rows.
"""

from itertools import combinations, pairwise
from math import comb

from fixed_quiver import quiver
from geometry import MODELS, lines, m, points, sign
from projection import profiles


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
    """Return the incidence count, or None outside the supported charts."""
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


def neutral_check(k):
    """No-section lists and signed coordinate nets at the first neutral jump."""
    if k not in (2, 3):
        raise ValueError(k)
    w = MODELS[k][3]
    profile = tuple((2, -1 - 2 * w * j) for j in range(k))
    for i in range(1, 4):
        if profiles(k, 2, 0, i) != ([] if i < k else [(i - k, profile)]):
            raise ArithmeticError("Neutral plane list")

    # The Pluecker form pairs exactly complementary coordinate edges.
    coords = tuple(combinations(range(4), 2))
    valid = 0
    lift = 0
    for plane in combinations(coords, 3):
        if len(set().union(*plane)) == 3:
            continue
        radical = sum(not any(set(row).isdisjoint(other) for other in plane) for row in plane)
        if radical not in (1, 3):
            raise ArithmeticError("Wedge rank")
        valid += sign(9 + radical)
        lift += int(coords[0] in plane)
    if valid != 16 or lift != 8:
        raise ArithmeticError("Coordinate net test")

    e = MODELS[k][2]
    support = m(k, 2) - 3
    if k == 3:
        excess = 4
        marked = valid
        dim = 9
        base = 3 + 5
    else:
        excess = 4 * e + 2 * e
        marked = 3 * e * lift
        dim = 3 + 2 + 2 * (5 - 2)
        base = 6 + support - 3
    if dim != base + 1:
        raise ArithmeticError("Neutral smoothing dimension")
    return sign(m(k, 2) - 1) * (support * points(e, 3) + excess + marked)


def octic_graph_check():
    """First charged octic correction, from the positive hull orientation."""
    from geometry import start

    k = 2
    if profiles(k, 2, 1, start(k, 2, 1)) or profiles(k, 2, 1, start(k, 2, 1) + 1) != [
        (0, ((2, -1), (2, -8)))
    ]:
        raise ArithmeticError("Octic charged plane list")
    # Quadrics through a projected line. Off the ramification divisor
    # there are two independent normal derivatives, on it one.
    width = m(k, 2) - 3
    marked = (width - 1) * MODELS[k][2] + (2 - 4) * (width - 2) + 4 * (width - 1)
    # Relative dimension of planes in the linear relation space.
    space = 2 * m(k, 1) - 3
    dim = 2 * (space - 2)
    base = 1 + (width - 2 - 1)
    if dim != base + 1:
        raise ArithmeticError("First charged mark dimension")
    return lines(k) * (marked + comb(space, 2) - 2)


def quintic_two_columns(d, i, C, T):
    """No-section locus in ambient rank two. Return the correction to
    the rank-ten low factor in the two zero-slack quintic cases.
    """
    from geometry import P, start, support

    k = 5
    s = m(k, 1)
    if (d, i) not in ((2, 2), (3, 1)):
        raise ValueError((d, i))
    j = k - d
    expected = ((d + 1, -d - 1), (5 - d, -2 * (5 - d)), (2, -6), (2, -8))
    if profiles(k, 2, d, start(k, 2, d) + i) != [(0, expected)] or profiles(
        k, 2, d, start(k, 2, d) + i - 1
    ):
        raise ArithmeticError("Quintic plane list")
    # Pushforwards of the hull and its twisted dual to the plane.
    h2 = sum(n * comb(-p // n - 1, 2) for n, p in expected)
    dual = sum(n for n, p in expected if -p == 4 * n)
    x = support(k, 2, d) - i
    if (
        x != h2
        or 2 * s - h2 != 2
        or dual != 2
        or any(2 * P(k, t) >= 2 * t for t in range(1, d + 1))
    ):
        raise ArithmeticError("Two independent lifts")
    # Length i divisor on the degree j residual. All its marks give
    # one remaining equation of rank 4i after eliminating i-1 values.
    rank = 2 * s - (2 + j)
    V = x + i
    ell = int(j == 3)
    singular = i + V - (i - 1) - 2 * i - 1
    if singular + 1 != ell + 2 * (rank - 2):
        raise ArithmeticError("Picard and support dimensions")
    N = lines(k)
    if j == 3:
        # The elliptic Picard factor and the symmetric square of the
        # elliptic curve have Euler number zero. The line-conic pair
        # uses the nonzero map between the two spaces of linear forms.
        matrix = comb(rank, 2) * T
        pair = (s - 2) * (s - 3)
        return matrix + sign(pair - 1) * pair * N * C
    # Two distinct lines, or two copies. Equal-polynomial logarithm.
    a = s - 2
    deleted = 2 * comb(s - 3, 2)
    restored = 2
    if deleted != restored or 2 * (s - 1) != x:
        raise ArithmeticError("Restored conic determinant")
    return (
        (comb(rank, 2) - deleted + restored) * C
        + two_targets(a) * comb(N, 2)
        + quiver(a, 2)[2][0] * N
    )


def sextic_two_columns(C):
    """X6 rank two, charged elliptic jump. Coordinate weights on the
    ordinary four-space and the open fifth-coordinate chart separately.
    """
    from geometry import start, support

    k = 3
    x = support(k, 2, 1) - 2
    if (
        profiles(k, 2, 1, start(k, 2, 1) + 2)
        != [(0, ((2, -2), (2, -4), (2, -8))), (0, ((2, -1), (2, -5), (2, -8)))]
        or profiles(k, 2, 1, start(k, 2, 1) + 1)
        or x != 2 * (m(k, 1) - 1)
    ):
        raise ArithmeticError("Two elliptic profiles")
    # Two dimensional columns in the four normal entries. A plane
    # supported on a single row has identically zero determinant.
    ordinary = 0
    for plane in combinations(range(4), 2):
        if len({i // 2 for i in plane}) < 2:
            continue
        if any((1, 3, -3, -1)[i] == 0 for i in plane):
            raise ArithmeticError("Reverse fixed direction")
        ordinary += sign(9)
    # With a nonzero fifth projection the ordinary line belongs to P^3.
    # The rank-one quadric is the product of two projective lines.
    isotropic = 2 * 2
    nonisotropic = 4 - isotropic
    additional = sign(9) * (isotropic - nonisotropic)
    smooth_dimension = 1 + 2 * (4 - 2)
    if smooth_dimension != 2 + (x + 2) - 1 - 2 * 2 or ordinary != -4 or additional != -4:
        raise ArithmeticError("Elliptic germ")
    generic = -sign(smooth_dimension) * (comb(4, 2) - 2)
    N = lines(k)
    a = m(k, 1) - 2
    return (
        comb(4, 2) * C
        + two_targets(a) * comb(N, 2)
        + (quiver(a, 2)[2][0] + generic + ordinary + additional) * N
    )


def marked_line_column(k):
    """Rank two, degree k-1, two losses. Count point fibres and new
    kernels directly from the dimensions of evaluation on the line.
    """
    from geometry import start, support

    if k not in (2, 3, 5):
        raise ValueError(k)
    s, e = m(k, 1), MODELS[k][2]
    d = k - 1
    V = support(k, 2, d)
    n = 2 * (s - 4) + V - 1
    expected = {
        5: [(1, ((2, -1), (2, -2), (2, -4), (2, -6), (2, -8)))],
        3: [(0, ((3, -3), (2, -6), (1, -4))), (1, ((2, -1), (2, -4), (2, -8)))],
        2: [(1, ((2, -1), (2, -8)))],
    }
    if V != 2 * s - 1 or profiles(k, 2, d, start(k, 2, d) + 2) != expected[k]:
        raise ArithmeticError("Rank-two projected line")
    z = s - 2
    r1 = 2 * s - 3
    r2 = 2 * z
    if n != 2 * (r1 - 2) or n != 2 + 2 * (r2 - 2):
        raise ArithmeticError("Generated line targets")
    # Integrate the difference between planes in the full column
    # space and those in a hyperplane, only at missed directions.
    miss = {5: 0, 3: 0, 2: 2}[k]
    points = (2 * e + 2) * comb(r1 - 1, 2) + miss * (r1 - 1)
    # Complement of the common-root divisor in Gr(2,3).
    generated = (comb(3, 2) - 2) * comb(r2, 2)
    if k == 5:
        return sign(n) * lines(k) * (points + generated)
    # Unit-valued proper pair. Ext^1(I_Z,B) has dimension b-1,
    # Ext^1(B,I_Z) has dimension b+2, where b is the fibre length.
    for b in (2, 3):
        dim = 6 + 1 + (b - 1) - 1 - (b + 2)
        if dim != 3 or dim + 4 - 1 != n or n + 5 - 6 + 1 != n:
            raise ArithmeticError("Vertical extension dimensions")
    if k == 2:
        vertical = (s - 2) * (s - 3)
    else:
        contacts = 4
        vertical = (e - (2 - contacts)) + (2 - contacts) * 2 + contacts
    return sign(n) * lines(k) * (points + generated + 4 * vertical)


def check_fibre_relations():
    """Polynomial checks in the residual cubic algebra on X6 and the
    cyclic chart meeting the lifted graph. No nonzero-root assumption.
    """
    from octic_five import symbols

    a, b, Y, h, u, g, d, q, T, c, v, W, j = symbols(13)
    z = -Y * h
    R = z * z + a * z + b
    coeff = -R * h
    g0 = (a + z) * h
    # In the algebra u^2=-(a+z)u-R the second generator is g0+h*u.
    square = -(a + z) * u - R
    if (
        z * R != Y * coeff
        or u * g0 + square * h != coeff
        or Y * (g0 + h * u) != square + a * u + b
    ):
        raise ArithmeticError("Exceptional vertical quotient")
    # Support value algebra alpha^2=u+v*alpha. Given the two entries
    # of A and V, eliminate the alpha coefficient, then compare the
    # constant entry at a lifted-line or vertical collision.
    A1 = d * q + j * T + c * h
    A0 = -v * A1 - c * g
    if A0 + v * A1 + c * g or u * A1 + c * W != c * (W + u * h) + u * (d * q + j * T):
        raise ArithmeticError("Cyclic fibre collision")
    return True


def marked_cubic_targets(C):
    """X5 rank two and degree three at loss two.
    Integrate over which row functionals of a mark survive, with
    separate stabilizers for distinct graphs and a repeated graph.
    """
    from geometry import start, support
    from projection import projection_test

    k, r, d, i = 5, 2, 3, 2
    if projection_test(k, r, d, i, either=True) or profiles(k, r, d, start(k, r, d) + i) != [
        (0, ((2, -1), (2, -3), (2, -4), (2, -6), (2, -8))),
        (1, ((4, -4), (2, -4), (2, -6), (2, -8))),
    ]:
        raise ArithmeticError("Degree-three hull profiles")
    m1, e, N = m(k, 1), MODELS[k][2], lines(k)
    x = support(k, r, d) - i
    if 2 * (m1 - 1) != x + 1 or x != 7:
        raise ArithmeticError("Degree-three slopes")
    # For distinct targets the relative scalar is fixed when both row
    # images survive. With just one image left projectivize the graph.
    a = m1 - 2
    both = comb(2 * a - 1, 2) - 2 * comb(a - 1, 2)
    one = a * (a - 1)
    ordinary = both + 2 * one
    on_line = 2 * both + 3 * one
    distinct = (e - 4) * ordinary + 4 * on_line
    # On a repeated target also remove the shear. A rank-two mark
    # has trivial projective stabilizer.
    rank_one = one - 1
    rank_two = comb(2 * a - 1, 2) - 2 * comb(a - 1, 2)
    repeated = (e - 2) * rank_one + 2 * (2 * rank_one + rank_two)
    # A conic and the two kinds of line targets have different signs.
    conic = (2 * e + 2) * comb(5, 2) + comb(5, 2)
    dims = (2 * (6 - 2), 2 * (2 * a - 2) - 1, 2 * (2 * a - 2) - 3)
    new = (2 + 2 * (5 - 2), 1 + 2 * a, 1 + 1 + 2 * a - 1)
    if tuple(old + 3 - h + 1 for old, h in zip(dims, (4, 4, 2))) != new or new[0] != x + 1:
        raise ArithmeticError("Point smoothing dimensions")
    return (
        sign(new[0]) * conic * C
        + sign(new[1]) * (distinct + 2 * 2) * comb(N, 2)
        + sign(new[2]) * (repeated + 2 * 2) * N
    )


def quintic_neutral_four():
    """Rank two, four neutral points on X5. Include both base-locus types."""
    k = 5
    e = MODELS[k][2]
    N = lines(k)
    if any(profiles(k, 2, 0, i) for i in range(4)):
        raise ArithmeticError("Earlier quintic no-section lists")
    expected = ((3, -3), (2, -4), (2, -6), (3, -12))
    if profiles(k, 2, 0, 4) != [(0, expected)]:
        raise ArithmeticError("Quintic no-section list at four")
    chi = m(k, 2) - 4
    h = expected[-1][0]
    if h != 3 or h * m(k, 1) - chi != 4:
        raise ArithmeticError("Linear relations for the envelope")
    # Four collinear points, or a full line in the quintic.
    flags = 4 * e - 2 * N + 5 * N
    singular = 6 + comb(4, 2) - 1
    if singular + 1 != 3 + h * (6 - h):
        raise ArithmeticError("Quadratic smoothing")
    # Three alternating forms on a four-space. Exclude one ruling.
    axes = tuple(combinations(range(4), 2))
    valid = sum(len(set().union(*u)) == 4 for u in combinations(axes, 3))
    if valid != comb(6, 3) - 4:
        raise ArithmeticError("Net strata")
    # Distinct and repeated graph pairs, after deleting zero determinants.
    graph_forms = m(k, 1) - 2
    off = h * graph_forms
    same = off - comb(graph_forms, 2)
    point = 3 + h * (6 - h)
    frames = 4**2 - 2
    shear = 5 - graph_forms
    distinct = frames + off - (4**2 - 1)
    repeated = distinct + 2 * shear
    if repeated != point or distinct != off - 1 or same != comb(graph_forms + 1, 2):
        raise ArithmeticError("Framed dimensions")
    return chi * points(e, 4) + flags + e * valid + N * (N - 1) * off + N * same


def neutral_cubic(k):
    """Rank three at neutral grade k. The matrix term is a connected index."""
    if k not in MODELS or any(profiles(k, 3, 0, a) for a in range(k)):
        raise ArithmeticError("Neutral cubic support test")
    w = MODELS[k][3]
    expected = tuple((3, -3 * (1 + i * w)) for i in range(k))
    if profiles(k, 3, 0, k) != [(0, expected)]:
        raise ArithmeticError("No-section profile at neutral grade k")
    s = m(k, 1)
    if 3 * s - 3 * (3 + int(w == 1)) != 3:
        raise ArithmeticError("Linear relations on three sections")
    h = comb(s, 3)
    dimension = 9 * (s - 2) + 1
    V = m(k, 3)
    base = 3 * (s - 3)
    pairs = 3 * k - base
    singular = base + V - k - pairs
    if singular + 1 != dimension or pairs not in (3, 6, 9) or (V - 1 - dimension) % 2:
        raise ArithmeticError("Cubic smoothing dimension")
    jump = h
    graphs = 0
    if k == 5:
        N = lines(k)
        # A line on X has a projective five-space of collinear schemes.
        jump += (k + 1 - 1) * N
        # Two disjoint lines, or a repeated one with one reverse arrow.
        off = V - 2 * (3 + 1)
        same = comb(3 + 3 - 1, 3) + 2 * comb(3 + 2 - 1, 2)
        deleted = 3 + 3
        if same + deleted != off + 1 or off + 1 != dimension:
            raise ArithmeticError("Repeated graph tensor")
        graphs = N * (N - 1) * off + N * same
    net = quiver(s, 3)[3][0] - sign(dimension) * h
    result = sign(V - 1) * ((V - k) * points(MODELS[k][2], k) + jump) + net + graphs
    return result


def marked_cubic_neutral(k):
    """One point beyond the neutral cubic on the two covers."""
    from fixed_quiver import cubic_point

    if k not in (2, 3):
        raise ValueError(k)
    w = MODELS[k][3]
    shape = tuple((3, -3 * (1 + i * w)) for i in range(k))
    if profiles(k, 3, 0, k + 1) != [(1, shape)]:
        raise ArithmeticError("Cubic marked profile")
    # Successive ranks generated from the first block cannot drop.
    from itertools import product

    for later in product(range(4), repeat=k - 1):
        b = (3,) + later
        if any(x < y for x, y in pairwise(b)) or min(b) == 3:
            continue
        if sum((2 - a * w) * x for a, x in enumerate(b)) <= 0:
            raise ArithmeticError("Generated block could have smaller rank")
    n = k + 1
    e = MODELS[k][2]
    V = m(k, 3)
    dim = 3 + 2 + 36 - 3 - 17
    pairs = 3 * n - 6
    if 6 + V - n - pairs + 1 != dim or V - (n - 1) - pairs != 15:
        raise ArithmeticError("Marked cubic smoothing")
    jump = (4 - 1 + 3) * e  # Replace the graph of the projection by a plane bundle.
    koszul = 3 + 3  # One marked direction off the vertex, a plane at the vertex.
    return sign(V - 1) * ((V - n) * points(e, n) + jump) + sign(dim) * e * (cubic_point() - koszul)


def neutral_quartic(k):
    """Neutral rank four at the first quadratic matrix term. See QUARTIC.md."""
    from geometry import P

    if k not in (2, 3):
        raise ValueError(k)
    n = 2 * k
    e = MODELS[k][2]
    w = MODELS[k][3]
    shape = tuple((2, -2 * (1 + i * w + j)) for i in range(k) for j in (0, 1))
    if profiles(k, 4, 0, n - 1) or profiles(k, 4, 0, n) != [(0, shape)]:
        raise ArithmeticError("Neutral quartic projection")
    s = m(k, 2)
    V = m(k, 4)
    b0 = 4 * (s - 2) + 1
    # Independent columns or a linear relation leading to a pair.
    if any(
        sum(a * comb(l + p // a + 2, 2) for a, p in shape if l + p // a >= 0) != h
        for l, h in ((1, 2), (2, 8), (3, 2 * s - 2))
    ):
        raise ArithmeticError("Three section dimensions")
    if any(a * (4 - a) <= 2 for a in (1, 2, 3)):
        raise ArithmeticError("Proper pencil image or subsupport")
    pairs = [(x, 4 * x - 2 * P(k, x)) for x in range(1, k + 1) if 4 * x - 2 * P(k, x) <= n]
    if pairs != ([(1, n), (3, n)] if k == 3 else [(2, n)]):
        raise ArithmeticError("Line or pencil")
    # Pencil incidence and tensor kernel on the diagonal.
    g = comb(4, 2)
    b = s - 2 * m(k, 1) + 1
    y = V - 6 * k
    tensor = 2 * (2 * s - m(k, 1)) - (2 * m(k, 1) - 1)
    if tensor != y + 1 or 8 + tensor != b0:
        raise ArithmeticError("Pencil pair dimension")
    pencil = g * g * tensor - g * b
    # Length 2k complete intersection, possibly on a sextic graph.
    N = lines(k) if k == 3 else 0
    jump = g * b + n * N
    base = 4 + b - 1
    transverse = 3 * n - base
    if V - n + base - transverse + 1 != b0 or (V - 1 - b0) % 2:
        raise ArithmeticError("Quadratic presentation smoothing")
    # On X6 the same line has one extra tensor and a seven-dimensional kernel.
    line = 0
    if N:
        if V - 10 + 1 != b0 or V - 5 - 2 * 4 - 3 != b0 - 7:
            raise ArithmeticError("Repeated sextic graph")
        line = N * (N - 1) * (V - 10) + N * (b0 - 7)
    matrix = quiver(s, 2)[2][0] - sign(b0) * g * g
    return sign(V - 1) * ((V - n) * points(e, n) + jump) + matrix + sign(b0) * (pencil + line)


def marked_quartic_octic():
    """One mark on a quartic matrix or a pencil pair on X8. See QUARTIC.md."""
    from fixed_quiver import cubic_point

    k = 2
    e = MODELS[k][2]
    V = m(k, 4)
    s = m(k, 2)
    n = 5
    shape = ((2, -2), (2, -4), (2, -10), (2, -12))
    if profiles(k, 4, 0, n) != [(1, shape)]:
        raise ArithmeticError("Marked quadratic hulls")
    # In the twist by one, the first four ranks have total plane degree -2.
    # Any partial second increment contributes at least -5 per rank.
    if any(2 * (-2 - 5 * r) <= -5 * (4 + r) for r in range(4)):
        raise ArithmeticError("An incomplete generated block is possible")
    # A double fibre over a length-two subscheme of the base and one mark.
    base = comb(4, 2) + 4 * 3
    universal = 4 - 1 + 3
    jump = (base + 2 * universal) * e
    dim = 3 + 1 + 4 * s - 2 - 7
    if 9 + V - n - (3 * n - 9) + 1 != dim or dim != 4 * s - 7 + 2:
        raise ArithmeticError("Marked quartic sign")
    # At a fixed projected point a pencil contains it, or misses it.
    passing = comb(3, 2)
    total = comb(4, 2)
    pencils = 0
    deleted = 0
    b = s - 7
    M = V - 6 * k + 1
    for u in (0, 1):
        for t in (0, 1):
            a = passing if u else total - passing
            c = passing if t else total - passing
            for same in (0, 1):
                diag = int(u == t) * a
                weight = diag if same else a * c - diag
                if not weight:
                    continue
                deleted += weight * (1 + int(bool(u or t)))
                # The pole covector, then all directions with first row nonzero.
                pole = t * (M - b * same)
                other = (1 + u) * (M - 1 - t - (b - t) * same)
                pencils += weight * (pole + other)
    matrix = cubic_point(s, 2) - deleted
    return sign(V - 1) * ((V - n) * points(e, n) + jump) + sign(dim) * e * (matrix + pencils)


def octic_pencil_neutral(r):
    """The first neutral pencil pairs in X8 ranks 5 and 6. See OCTIC_PENCILS.md."""
    from geometry import P
    from projection import reverse, sections

    if r not in (5, 6):
        raise ValueError(r)
    k = 2
    n = 2 * r - 4
    V = m(k, r)
    lists = profiles(k, r, 0, n)
    if len(lists) != {5: 1, 6: 5}[r]:
        raise ArithmeticError("Neutral plane lists")
    # Either a top block has zero discriminant, or both ends consume one.
    for slack, B in lists:
        for T in (B, reverse(B, r + 3)):
            if (
                T[:2] != ((2, -2), (1, -2))
                or T[2][1] >= -2 * T[2][0]
                or (sections(T, 1), sections(T, 2)) != (2, 7)
            ):
                raise ArithmeticError("Pencil relation")
        if slack > 2 or (slack == 2 and r != 6):
            raise ArithmeticError("Simultaneous top defects")
    if any(a * (r - a) <= 2 for a in range(1, r)):
        raise ArithmeticError("Proper image of a pencil ideal")
    degrees = [x for x in (1, 2) if r * x - 2 * P(k, x) <= n]
    if degrees != ([2] if r == 5 else [1, 2]) or any(r * x - 2 * P(k, x) != n for x in degrees):
        raise ArithmeticError("Pencil or line threshold")

    # Tensors of two pencils. On the diagonal remove the kernel O_U(r-2).
    def ideal(t):
        return 2 * m(k, t - 1) - m(k, t - 2)

    M = 2 * ideal(r - 1) - ideal(r - 2)
    b = m(k, r - 2) - ideal(r - 2)
    g = comb(m(k, 1), 2)
    penc = g * g * M - g * b
    dim = M + 7
    if M != V - 4 * (r - 1) or (dim - (V - 1)) % 2:
        raise ArithmeticError("Pencil dimension")
    # The missing equation detects weights 1,1,r-2 on the double cover.
    if (n - 1) // 2 + 3 > r or n - 2 > r or 4 + n // 2 - 1 != r + 1:
        raise ArithmeticError("First missed monomial")
    base = 4 + b - 1
    transverse = 3 * n - base
    if base + V - n - transverse + 1 != dim:
        raise ArithmeticError("Pencil smoothing dimension")
    jump = g * b
    graphs = 0
    if 1 in degrees:
        # All different pairs, including the four contacts of conjugate lines.
        N = lines(k)
        raw = V - 2 * (r + 1)
        kernel = r + 3
        image = V - (r + 1) - 2 * r - (r - 4 + 1)
        if image + kernel != dim or dim != raw + 1 or r - 1 < 4 - 1:
            raise ArithmeticError("Repeated octic graph")
        conjugate = N
        graphs = (N * (N - 1) - conjugate) * raw + conjugate * raw + N * image
        jump += n * N
    return sign(V - 1) * ((V - n) * points(MODELS[k][2], n) + jump) + sign(dim) * (penc + graphs)
