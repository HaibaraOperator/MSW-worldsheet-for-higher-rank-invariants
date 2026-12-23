"""X8 neutral loss ten in rank seven, with both pencils and graphs.

The first grade with a pencil pair is also the first *marked* graph pair.
See OCTIC_SEVEN.md, including the sign analysis at the four contacts.
"""

from fractions import Fraction as Q
from math import ceil, comb, floor

from bounds import costs, gap, tail
from geometry import GAMMA, MODELS, P, m, sign, start


def signatures():
    k, r, D, i = 2, 7, 14, 10
    t = D - k
    full = [("full", a, a, r * a - 2 * P(k, a), 0) for a in (0, 1, 2)]
    kernels = [("kernel", a, 0, j, a - t) for _, a, _, j, _ in full]
    twisted = [("twist", D, 0, 0, 0)]
    proper = [("proper", a, b, j, h) for _, a, b, j, h in kernels]
    proper.extend([("proper", a, a, 8, -t) for a in (1, 2)])
    if set(costs(k, r, 0, i)) != set(full + kernels + twisted + proper):
        raise ArithmeticError("Extra rank-seven map")
    if any(a * (r - a) <= 2 for a in range(1, r)):
        raise ArithmeticError("Proper image")
    minimum = P(k, D) - i
    tests = [4 * D - m(k, 4) + tail(k, D, 5, D)]
    residual = []
    for a in range(2, 5):
        tests.append(floor(Q(a * D, 2) + Q(D * D, 2 * k * a) + k * a * GAMMA[k]))
        for b in range(1, a):
            v = a - b
            for x in range(1, ceil(Q(b * D, a) - Q(k * b * v, 2))):
                bound = P(k, x) + v * x + P(k, D - x)
                if b > 1:
                    bound -= gap(k, x)
                if v > 1:
                    bound -= gap(k, D - x)
                if bound >= minimum:
                    residual.append((a, b, x, bound))
    if max(tests) >= minimum or residual != [(2, 1, 1, 47), (2, 1, 2, 46)]:
        raise ArithmeticError("Minimal polynomial for the complementary ideal")

    def eta(x):
        return start(k, 1, x % k)

    u = (t + k) % (2 * k)
    E = eta(t) + i + Q(k, 4) - Q(t * t, 4 * k)
    if E >= start(k, 2, min(u, 2 * k - u)):
        raise ArithmeticError("Semistable obstruction to the lift")
    splits = [
        (x, eta(x) + eta(t - x) + Q(x * (t - x), k) - eta(t)) for x in range(1, ceil(Q(t, 2)))
    ]
    if [(x, c) for x, c in splits if c <= i] != [(1, 9), (2, 10)]:
        raise ArithmeticError("Primitive kernel split")


def missed():
    # Length of the perfect quotient, ordinary algebra dimension, weight-one span.
    possible = []
    for n in range(9, 11):
        for a in range((n + 1) // 2, n + 1):
            for h in range(2, min(a, 4) + 1):

                def lower(v, a=a, n=n, h=h):
                    return min(a, h + v - 1) + min(n - a, max(v - 3, 0))

                if all(lower(v) + lower(7 - v) <= n for v in range(1, 4)):
                    possible.append((n, a, h))
    if possible != [(9, 9, 2), (10, 5, 2), (10, 9, 2), (10, 10, 2)]:
        raise ArithmeticError("Possible missed evaluations", possible)


def correction(n, M, N, e):
    signatures()
    missed()
    r = 7
    V = m(2, r)
    b = m(2, 5) - 2 * m(2, 4) + m(2, 3)
    T = V - 4 * (r - 1)
    h = M - n
    if (V, n, M, b, T, e) != (140, 10, 124, 8, 116, MODELS[2][2]):
        raise ArithmeticError("Rank-seven dimensions")
    # A smooth pencil stratum, a mark on two graph ideals, and their common boundary.
    B = T + 7
    base = 4 + b - 1
    if B != base + V - n - (3 * n - base) + 1 or B != M - 1 or B != M + 3 - 4:
        raise ArithmeticError("Smoothing dimensions")
    if 3 * n - (n + 2) - 1 != 17 or 3 * n - base != 19:
        raise ArithmeticError("Transverse pairs at a contact")
    g = comb(4, 2)
    pencil = g * g * T - g * b
    extra_jump = g * b - 2 * N
    j1 = n * (e - 2) + 4 * (n - 1)
    j2 = n + 1
    points = extra_jump + N * (j1 + 2 * j2)
    # Different graphs with disjoint projections or with four contacts.
    off = (e - 4) * (M - 1) + 4 * (2 * M - 2)
    contacts = 4
    same_base = e * (M - 1) - 4 * (2 * M - 2) + contacts * (M + 2 * (M - 2) + 1)
    distinct = N * (N - 2) * off + N * same_base
    # The strict transform of the conjugate graph supplies one extra value
    # away from the line and at the vertical direction over each contact.
    away = (e - 2) * (h - 1) + (2 - contacts)
    on = 2 * ((M + 2 * (M - 2)) - (n + 2 * (n - 1))) + contacts
    repeated = N * (away + on)
    if off != same_base or away + on + j1 + 2 * j2 != off + 2:
        raise ArithmeticError("Restoration of the graph contribution")
    return sign(V - 1) * (points + pencil + distinct + repeated)
