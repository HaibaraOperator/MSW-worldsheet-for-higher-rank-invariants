"""Two point quotients of the first graph family on the quintic.

See GRAPH_TWO.md. Every integral is at the stated Hilbert polynomial.
"""

from fractions import Fraction as Q
from math import ceil

from bounds import check_maps, section_gap, tail
from geometry import MODELS, P, lines, m, points, sign, start
from projection import profiles


def test(k, r, d, i, all_twists, point_degree):
    a, rem = divmod(d, k)
    if not (k == 5 and a in (2, 3, 4) and rem == 1 and i == a + 1 and 2 * d < k * r):
        raise ValueError((k, r, d, i))
    D = k * r - d
    if check_maps(k, r, d, i) or not all_twists(k, D, i) or point_degree(k, i) > r - 1:
        raise ArithmeticError("Graph support")
    if r < a + 2 or any(2 * P(k, t) >= r * t for t in range(1, d + 1)):
        raise ArithmeticError("Marked graph restriction or section")
    target = P(k, d) - i
    if (
        target != P(k, d - 1) - 2
        or section_gap(k, d - 1) <= 2
        or [x for x in range(1, d) if P(k, x) + P(k, d - x) >= target] != [1, d - 1]
    ):
        raise ArithmeticError("Disjoint or neutral factor")
    if 3 * d - m(k, 3) + tail(k, d, 4, d) >= target:
        raise ArithmeticError("No cubic")
    splits = []
    for j in (2, 3):
        if (j - 1) * d - m(k, j - 1) + tail(k, d, j, d) < target:
            continue
        bound = Q(j * d, 2) + Q(d * d, 2 * j * k) - target
        u = min(d % (k * j), -d % (k * j))
        if bound >= (start(k, 2, u) if j == 2 else 0) and (
            (a, j, u, bound) != (2, 2, 1, Q(81, 20)) or profiles(k, j, u, bound)
        ):
            raise ArithmeticError("Quadric projection for a line at cost two")
        for b in range(1, j):
            v = j - b
            for x in range(1, int(Q(b * d, j) - Q(k * b * v, 2)) + 1):
                g = P(k, x) + v * x + P(k, d - x)
                if b > 1:
                    g -= section_gap(k, x)
                if v > 1:
                    g -= section_gap(k, d - x)
                if g >= target:
                    splits.append((j, b, x, g - target))
    if splits != [(2, 1, 1, 2)]:
        raise ArithmeticError("Graph and complete intersection")

    def eta(t):
        return start(k, 1, t % k)

    t = d - k
    top = eta(t) + i + Q(k, 4) - Q(t * t, 4 * k)
    u = min(d % (2 * k), -d % (2 * k))
    if top >= start(k, 2, u) and (a, u, top) != (2, 1, Q(81, 20)):
        raise ArithmeticError("Primitive ceiling")
    costs = [
        (x, eta(x) + eta(t - x) + Q(x * (t - x), k) - eta(t)) for x in range(1, ceil(Q(t, 2)))
    ]
    if [(x, p) for x, p in costs if p <= i] != [(1, a - 1)]:
        raise ArithmeticError("Primitive split at graph cost plus two")


def sign_test(a, j, length, away):
    """Parity in the framed presentation, including any points off the graph."""
    k = 5
    s = m(k, 1)
    U = m(k, a - 1) + 2
    t = j + length
    n = t - away
    chart = 4 * n * (n + 1)
    frames = n * n + (n + 1) ** 2
    # A length-v punctual summand off the graph contributes 3v^2-v^2.
    punctual = 2 * away**2
    quotient_maps = 2 * t + a + 1
    column = m(k, a) + s - (a + t + 1)
    parity = sign(chart - frames + punctual + quotient_maps + column - U)
    b = m(k, a) - m(k, a - 1)
    if parity != sign(s + b - 3 + t) or column <= 0:
        raise ArithmeticError("Framed quotient parity")
    return parity


def graph_marks(a):
    """Euler numbers on O_R, O_R(1), O_R(2) with 2, 1, 0 marks."""
    k = 5
    s, e = m(k, 1), MODELS[k][2]
    q = m(k, a) - m(k, a - 1) - 1
    p2 = points(e, 2)
    # Two marks after projection to the lower summand.
    lower = q * (s - 2) * p2
    # One mark in each summand. A common position loses one condition
    # only at its tangent hyperplane.
    mixed = q * (s - 1) * e * (e + 2) - ((s - 2) * (e - 1) + 1) * (e + 2)
    # Two marks on the ideal of the graph. Separate distinct locations,
    # the split module and the tangent directions of the cyclic quotient.
    different = ((e + 2) ** 2 - (e + 3 * 2)) // 2
    split = 2
    cyclic = 3 * (e - 2) + 2 * (2 + 2)
    if different + split + cyclic != p2 + 2 * e + 3:
        raise ArithmeticError("Point quotient on a line")
    upper = (q * s - 2 * (s - 1)) * (different + split + cyclic) + cyclic
    # The scalar on the graph is nonzero or both entries vanish there.
    disjoint = 2 * (e + 2) + 2 * (e - 2)
    exceptional = 2 * (s - 2) * (e + 2) + 2 * (s - 3) * (e - 2) + 2 * (s - 1)
    single = disjoint + exceptional
    # For a quadratic denominator only a double root contributes.
    coprime = 2 * (s - 2)
    return lower + mixed + upper, single, coprime


def add_two(k, r, d, i, all_twists, point_degree, B):
    """Replace the first three graph corrections in a regular low row."""
    from graph_incidence import first_graph, larger_graph, next_graph

    test(k, r, d, i, all_twists, point_degree)
    a = i - 1
    s, e = m(k, 1), MODELS[k][2]
    q = m(k, a) - m(k, a - 1) - 1
    N = lines(k)
    for t in range(3):
        for j in range(t + 1):
            for away in range(t - j + 1):
                sign_test(a, j, t - j, away)
    first = first_graph(k, r, d) if a == 2 else larger_graph(k, r, d)
    second = next_graph(k, a)
    if first != N * sign(a - 1) * sign_test(a, 0, 0, 0) * s * q:
        raise ArithmeticError("Unmarked graph check")
    one = q * (s - 1) * e + (q * s - (s - 1)) * (e + 2) + 2 * (s - 1)
    if second + e * first != N * sign(a) * sign_test(a, 0, 1, 0) * one:
        raise ArithmeticError("One-point graph check")
    total = sum(sign_test(a, j, 2 - j, 0) * v for j, v in enumerate(graph_marks(a)))
    B[i - 2] += first
    B[i - 1] += second
    B[i] += N * sign(i) * total - points(e, 2) * first - e * second


def point_actions(p):
    """Enumerate two-dimensional point actions over a small prime field.

    These test the coordinate reductions of GRAPH_TWO.md. Central
    nilpotent actions commute, and the images of a lift of the free
    generator obey X v = Y u. Return counts by normal form.
    """
    from itertools import product

    zero = (0, 0)
    nil = zero + zero
    vectors = list(product(range(p), repeat=2))

    def mv(M, v):
        return ((M[0] * v[0] + M[1] * v[1]) % p, (M[2] * v[0] + M[3] * v[1]) % p)

    def subtract(a, b, t):
        return tuple((x - t * y) % p for x, y in zip(a, b, strict=True))

    def square(M, N):
        return mv(M, N[::2]) + mv(M, N[1::2])

    def multiple(v, u):
        return next((t for t in range(p) if not any(subtract(v, u, t))), None)

    mats = [M for M in product(range(p), repeat=4) if square(M, M) == nil]
    if len(mats) != p * p:
        raise ArithmeticError("Two by two nilpotent cone")
    totals = [0] * 4
    for Z, X, Y in product(mats, repeat=3):
        if any(square(M, N) != square(N, M) for M, N in ((Z, X), (Z, Y), (X, Y))):
            continue
        for u, v in product(vectors, repeat=2):
            if mv(X, v) != mv(Y, u):
                continue
            if X == Y == nil:
                if Z == nil:
                    # Two independent images give a split grading. For
                    # dependent images rotate the two normal coordinates.
                    if (
                        multiple(u, v) is None
                        and multiple(v, u) is None
                        and (u[0] * v[1] - u[1] * v[0]) % p == 0
                    ):
                        raise ArithmeticError("Split grading")
                    totals[0] += 1
                else:
                    a, b = (
                        (u, v) if mv(Z, u) != zero or (mv(Z, v) == zero and u != zero) else (v, u)
                    )
                    if not any(
                        subtract(b, a, t) == tuple((z * w) % p for w in mv(Z, a))
                        for t, z in vectors
                    ):
                        raise ArithmeticError("Cyclic tangent action")
                    totals[1] += 1
                continue
            M, N, a, b = (X, Y, u, v) if X != nil else (Y, X, v, u)
            c = multiple(N, M)
            if c is None:
                raise ArithmeticError("Commuting nilpotents")
            w = subtract(b, a, c)
            if mv(M, w) != zero:
                raise ArithmeticError("Second action on the free generator")
            if mv(M, a) != zero:
                if multiple(w, mv(M, a)) is None:
                    raise ArithmeticError("Quadratic coordinate shift")
                totals[2] += 1
            else:
                if not any(mv(M, t) == a for t in vectors):
                    raise ArithmeticError("Change of lift")
                totals[3] += 1
    return tuple(totals)


def check_potential():
    """Check all four sets of derivatives for the two-arrow presentation."""
    from itertools import product

    inspected = 0
    for n in (1, 2):
        # A_i maps V to W, B_i maps W to V.
        def val(A, B, n=n):
            return sum(
                A[0][j][i] * A[1][l][k] * (B[0][i][l] * B[1][k][j] - B[1][i][l] * B[0][k][j])
                for i, j, k, l in product(range(n), range(n + 1), range(n), range(n + 1))
            )

        for seed in range(1, 7):
            A = [
                [
                    [((q * 11 + seed * i + j * 7 + i * j + seed**2) % 13) - 6 for i in range(n)]
                    for j in range(n + 1)
                ]
                for q in range(2)
            ]
            B = [
                [
                    [((q * 5 + j * seed + i * 4 + i * j + seed) % 11) - 5 for j in range(n + 1)]
                    for i in range(n)
                ]
                for q in range(2)
            ]
            initial = val(A, B)
            for first, second in ((A, B), (B, A)):
                row, col = len(first[0]), len(first[0][0])
                for q, i, j in product(range(2), range(row), range(col)):
                    first[q][i][j] += 1
                    slope = val(A, B) - initial
                    first[q][i][j] -= 1
                    other = first[1 - q]
                    bracket = sum(
                        (second[0][j][k] * second[1][l][i] - second[1][j][k] * second[0][l][i])
                        * other[k][l]
                        for k, l in product(range(row), range(col))
                    )
                    if slope != sign(q + int(first is B)) * bracket:
                        raise ArithmeticError("Trace derivative")
                    inspected += 1
    return inspected
