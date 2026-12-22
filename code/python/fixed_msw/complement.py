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
    """X8 even complement. Assume the proper-section stratum has the sign of
    the adjacent full family. A mark along the vertical fibre is the excess."""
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
    nonplanar = -2 * C + 4 * comb(N, 2) + N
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
