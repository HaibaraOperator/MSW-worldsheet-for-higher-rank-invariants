"""Fixed complementary matrices at the first graph obstruction, flag M."""

from math import comb

from geometry import MODELS, P, lines, m, sign, support


def graph_term(k, r, d, i):
    """Additional term relative to independent high-row evaluation.

    Include the deleted zero determinants and the corresponding high-row
    evaluation excess explicitly. See CALCULATION.md for their cancellation.
    """
    a, ell = divmod(k * r - d, k)
    b = r - a
    if ell != 1 or a not in (2, 3) or i != a - 1 or d != k * b - 1:
        raise ValueError((k, r, d, i))
    s = m(k, 1)
    A, B = m(k, a) - m(k, a - 1), m(k, b) - m(k, b - 1)
    M = m(k, r - 1) - r
    z = s - 2
    if b == 1:
        family = comb(s, 2)
        missing = comb(z, 2) * a
        total = family * (M + A - 1)
        dim = 2 * (s - 2) + M + A - 2
    else:
        missing = z * a * (B - b - 1)
        if b < a:
            total = s * B * (M + A - 1)
        else:
            total = s * (A - 1) * (M + B)
        dim = s + B + M + A - 4
    N = lines(k)
    high_sign = sign(support(k, r, d) - 1 + (0 if b == 1 else z + B - b - 3))
    if sign(dim) != high_sign:
        raise ArithmeticError("Complementary matrix parity")
    return N * (sign(dim) * (total - missing) + high_sign * missing)


def octic_fibre(r, d, nonplanar):
    """X8 even complement. The resolution check is in cover_matrices.py.
    A mark along the vertical fibre is the excess."""
    k, s = 2, 4
    D = k * r - d
    a, b = D // 2, d // 2
    if (a, b) not in ((2, 1), (3, 1), (3, 2), (3, 3)):
        raise ValueError((r, d))
    W = support(k, r, D) - 2
    B = m(k, b) - m(k, b - 1)
    tau = 1 if r - 1 < 4 else 2
    M = m(k, r - 1) - tau
    high = 4 * (s - 1) * B
    proper = 4 * (s - 1) * M
    if high + proper != 12 * W:
        raise ArithmeticError("Fibre incidence mismatch")
    return sign(W - 1) * (high + proper + nonplanar * W)


def octic_middle_first():
    """X8 rank three, degree three, first loss, per the common sign model."""
    # The proper section has one mark over the missed generator of the
    # primitive graph. The nonplanar pencil and graph are disjoint.
    low = 3
    base = 2 * 2
    partial = m(2, 2) - 1
    W = support(2, 3, 3) - 1
    if low + partial != W:
        raise ArithmeticError("Middle incidence mismatch")
    return -lines(2) * (base * low + base * partial + W)


def first_pair(C):
    """X6, rank three, degree four. Correct the low evaluation at loss two."""
    k, r, d = 3, 3, 4
    D = k * r - d
    N = lines(k)
    h = m(k, 1) + P(k, d) - d
    V = support(k, r, D) - 2
    # The conic at one mark gives a high excess and a proper image.
    high = (h - 1) * 2 * C
    proper = (m(k, r - 1) - 1) * 2 * C
    if high + proper != V * 2 * C:
        raise ArithmeticError("Conic support rank")
    nonplanar = -2 * C + 4 * comb(N, 2) + 2 * N
    return sign(V - 1) * (V * nonplanar - high - proper)


def complementary_excess(k, r, d, ordinary, boundary):
    """Complementary section correction with the tested support rank, flag M.

    The inputs are signed coefficient vectors on the complementary curve
    side. Subtract the regular primitive contribution, mark by remaining
    free points and include its complementary support multiplicity.
    """
    D = k * r - d
    if (k, r, d) not in ((3, 3, 4), (3, 4, 5), (5, 4, 9), (2, 5, 5)):
        raise ValueError((k, r, d))
    delta = [boundary[c] - ordinary[c] for c in range(3)]
    e = MODELS[k][2]
    V = support(k, r, D)
    if delta[0] != 0:
        raise ArithmeticError("Ground count cannot be corrected")
    if D == 2 * k + 1 and sign(V - 1) * (V - 1) * delta[1] != graph_term(k, r, d, 1):
        raise ArithmeticError("First graph comparison")
    return sign(V - 1) * (V - 2) * (delta[2] + e * delta[1])


def degree_two_residual(k, conics=0):
    """Rank three. Check two independent counts of the exceptional pencil.

    X5 has simple conics, distinct graph lines and coincident graph lines.
    X6 has the elliptic residual to a graph. Independent pivot and
    smoothing tests for both models are in graph_matrices.py.
    """
    if k not in (3, 5) or (k == 5 and conics <= 0):
        raise ValueError(k)
    s = m(k, 1)
    N = lines(k)
    simple = conics if k == 5 else N
    # Value of h^0(O_R(1)), h^0(I_R(2)) and h^0(I_R(1)).
    a = 3 if k == 5 else 2
    q = m(k, 2) - (5 if k == 5 else 4)
    z = s - a
    h = s * q  # proper directions use the degree-two residual
    pivot = 2 * q - z
    mat = comb(s, 2) * pivot
    # Mark one of the two complementary sections. This doubles the Euler
    # number before the missing directions in the original calculation.
    full = (s * (q - z) - z * a) * (s - 1)
    residual = h * (s - 1)
    proper = z * a * (m(k, 2) - 2 - q)
    deleted = comb(z, 2) * a
    if full + residual + proper != 2 * (mat - deleted):
        raise ArithmeticError("Residual pencil and marked directions")
    total = sign(pivot - 1) * mat * simple
    if k == 5:
        # The distinct pair is ordered. The normal extension survives
        # for coincident lines and increases the row automorphism as well.
        q = m(k, 2) - 3
        z = s - 2
        rank = 2 * q - z
        if rank != 2 * q + 2 - s:
            raise ArithmeticError("Conormal parameter count")
        pairs = comb(z, 2) * rank
        proper = z * q * (z - 1)
        different = (z * (q - z) - 2) * (z - 1) + proper + 2 * (m(k, 2) - 1 - q)
        coincident = (z * (q - z) - 3) * (z - 1) + proper + 3 * 2
        if different != coincident or different != 2 * pairs:
            raise ArithmeticError("Two-line pencil and marked directions")
        total += sign(rank - 1) * pairs * N * N
    return total


def quintic_eight(conics):
    """Rank four, degree eight. The proper image can gain one graph."""
    k, r, D = 5, 4, 12
    W = support(k, r, D) - 2
    s, N = m(k, 1), lines(k)
    M = m(k, r - 1) - r
    z = s - 2
    b = m(k, 2) - s
    # The full nonplanar pair loses the supports divisible by its
    # hyperplane. A positive saturation contributes separate extensions.
    ordinary = z * (b - 1) - 2
    repeated = z * (b - 1) - 3
    extensions = z * (b - 3)
    if W - M != b - 3:
        raise ArithmeticError("Independent pivot rank")
    # The same unstable pivot also occurs in the restored zero-gain
    # directions. A cubic through the first line removes M choices in
    # each direction. This is the correction relative to the old model.
    separate = ordinary * (W - M) + extensions * M + 2 * (W - M)
    coincident = repeated * (W - M) + extensions * M + 3 * (W - M)
    unsigned = separate * N * (N - 1) + coincident * N - s * (b - 2) * conics * W
    alt = (27 * N * N - 40 * conics) * W - 6 * M * N * N
    if unsigned != alt:
        raise ArithmeticError("Positive saturation check")
    return sign(W - 1) * unsigned


def marked_graph(k):
    """Rank three, d=k-1, loss two. Conditional marked pencil models.

    Count the quotient of the matrix directly, then mark one of its two
    complementary sections and check the sum over its full and proper images.
    """
    s, e = m(k, 1), MODELS[k][2]
    z = s - 2
    q = m(k, 2) - 3
    b = m(k, 2) - s
    W = 2 * q - z
    A, B, Z = comb(s - 1, 2), comb(s, 2), comb(z, 2)
    vertical = int(k == 2)
    # Projective quotients [a,beta] of O(-1) + I_L at the marked point.
    first = A * W * e
    second = (B * (W - 1) - A) * (e + 2) + 2 * vertical * (A + B)
    ec = {5: e + 2, 3: 0, 2: 2}[k]
    deleted = 2 * Z * (e + 2) + 2 * ec - 4
    marked = first + second - deleted

    # The same marked count with a projective choice of section.
    Y = {5: 2, 3: -2, 2: 0}[k]
    J = {5: 2, 3: 4, 2: 4}[k]
    planes = (z - 1) * e + Y
    O = (s - 1) * e
    h = q - z
    ci = (b - 2) * O + (s - 1) * (0 if vertical else 2) - 2 * planes
    extra = 2 * h + 2 * (s - 1) * (h - 2) - 2 * z - J + 4 * vertical * (s - 1)
    full = (s - 1) * ((s * h - 2 * z) * e + ci + extra) - (h * O - 2 * planes)
    one = s * (s - 1) * ((q - 1) * (e + 2) + 2 * vertical) + (s - 1) * (
        (s - 2) * q * e + e + 2 - 2 * vertical
    )
    zero = 2 * z * planes + (s - 1) * (2 * z * (e + 1) + J) - 2 * deleted
    if 2 * marked != full + one + zero:
        raise ArithmeticError("Marked graph comparison")

    # High loss on the residual pencil. New unmarked CM chart.
    high = (2 * e + 6) * Z + 2 * ec - 4 + 2 * vertical
    fresh = 2 * z
    if high - deleted != 2 * Z + 2 * vertical:
        raise ArithmeticError("Marked pencil restoration")
    additional = 0
    if vertical:
        # X8 only. Full skew, proper with graph, proper with no graph.
        additional = 2 * (support(k, 3, 5) - 2) + 2 * (s - 1) * q + z * (m(k, 2) - 1)
    if sign(W - 1) != sign(support(k, 3, k - 1) - 1):
        raise ArithmeticError("Pencil sign")
    return sign(W - 1) * lines(k) * (marked + high + fresh + additional)
