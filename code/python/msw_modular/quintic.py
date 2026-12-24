"""Four new conditional fixed-polynomial counts at (r,j)=(2,5) on X5.

Compute each entry before imposing or testing a modular equation. See the
four QUINTIC_*.md notes for classification and local weight hypotheses.
Run with ../fixed_msw on the module search path (or from the repository).
"""

import sys
from fractions import Fraction as Q
from math import comb
from pathlib import Path

from ambient import WEIGHTS, divisor_flags, embedded, relative_points, whole
from common import ROOT, charge, covers, write

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "fixed_msw"))
from geometry import MODELS, conics, lines, m, points, start
from pencil_marks import pencil_euler, primitive_unit
from primitive import expand
from projection import profiles


def geometry():
    # All numbers are derived from the generic equation or the rank-one series.
    e = MODELS[5][2]
    p = [points(e, j) for j in range(6)]
    N, C = lines(5), conics()
    h = expand(5, 5)
    results = []
    for w in WEIGHTS:
        n, c, r = embedded(w)
        assert (n, c) == (N, C)
        u = [relative_points(i, w) for i in range(4)]
        assert u[:2] == [3, e + 2]
        j3 = divisor_flags(3, 0, w)
        j4 = divisor_flags(4, 0, w)
        assert j4 == 4 * e + 3 * N
        assert divisor_flags(5, 0, w) == 10 + 5 * N
        positions = (
            divisor_flags(3, 1, w) - divisor_flags(4, 1, w) + divisor_flags(4, 2, w)
        )
        b43 = e * j3 + positions
        l3 = pencil_euler(5, 4, w) - 3 * j4
        H3 = primitive_unit(5, w)
        H4 = p[4] + l3 + 2 * j4
        assert H3 - 2 * p[3] == j3
        assert h[0][3] - H3 == N * (N - 1)
        results.append((r, u, j3, j4, b43, l3, H4))
    assert results[0] == results[1]
    return (e, p, N, C, h, *results[0])


def profiles_test():
    def f(d):
        a = start(5, 2, d)
        return profiles(5, 2, d, 5 + a % 1)

    assert f(0) == [
        (0, ((2, -1), (2, -3), (2, -5), (2, -7), (2, -9))),
        (1, ((3, -3), (2, -4), (2, -6), (3, -12))),
    ]
    assert f(1) == [(0, ((3, -3), (2, -4), (3, -9), (2, -8)))]
    assert f(4) == [
        (0, ((4, -4), (2, -4), (3, -9), (1, -4))),
        (2, ((2, -1), (2, -2), (2, -4), (2, -6), (2, -8))),
    ]
    assert f(5) == [
        (0, ((2, -1), (2, -2), (2, -4), (3, -9), (1, -4))),
        (2, ((2, 0), (2, -2), (2, -4), (2, -6), (2, -8))),
    ]
    assert m(5, 2) == 15


def neutral(e, p, N):
    ones = (4 * e - 2 * N) * (e - 1) + 2 * (e * (e + 2) - 4 * N) + N * (5 * e + 6)
    twos = 2 * (10 - N + 6 * N)
    assert ones + twos == 6 * e**2 + 20 + (3 * e + 10) * N
    off = 3 * (comb(5, 3) - 2)
    col = comb(6, 3) - 4
    pieces = {
        "ordinary": 10 * p[5],
        "miss one": ones,
        "miss two": twos,
        "marked net": e * (e * off + col),
        "skew": N * (N - 1) * ((e - 4) * 8 + 4 * (9 + 7)),
        "repeated": N * ((e - 2) * 5 + 2 * (11 + 2 * 9 - 5 - 2 * 4)),
        "outside": (5 - e) * col,
        "extra": 0,
    }
    assert sum(pieces.values()) == 10 * p[5] + 30 * e * e + 100 + 8 * (e + 4) * N * N
    return pieces


def line(e, p, N, C):
    return {
        "ordinary": -9 * N * sum((i + 1) * p[3 - i] for i in range(4)),
        "miss one": -2 * (e + 2) * N,
        "cubic": 7 * N * C,
        "pencils": -(comb(5, 2) - 2) * (e + 2) * N,
    }


def residual(g):
    e, p, N, C, h, r, u, J, _, _, _, _ = g
    ell = h[1][3] - N * (p[2] + 2 * e + 3 + u[2])
    B = [3 * N, (e + 2) * N, ell + N * u[2], N * u[3] - r - N * C]
    ordinary = sum(B[i] * p[3 - i] for i in range(4))
    Q2 = (2 * e + 3) * (2 * e + 2) // 2 + 4 * e
    planes = J + 2 + 2 * e - u[2]
    pieces = {
        "ordinary": 6 * ordinary,
        "extra ordinary miss": N * 2 * planes,
        "two marked columns": N * (10 * Q2 + 5 * (u[2] - 3)),
        "one marked column family": N * (10 * (2 * e + 2) + 10),
        "cubic pencil": 15 * N,
        "proper section": 3 * N * planes,
        "conic against quartic": -10 * N * C,
        "two lines against quartic": 5 * N * comb(N - 1, 2),
    }
    # Independently cancel the incidence of pairs on the residual quartic.
    low = 3 * p[3] + (e + 2) * p[2] - e * (p[2] + 2 * e + 3) + u[3] - C
    other = 10 * Q2 + 30 * e + 40 + 5 * J + 5 * comb(N - 1, 2) - 10 * C
    assert sum(pieces.values()) == 6 * (low * N + e * h[1][3] - r) + N * other
    return pieces


def square_derivatives():
    """First derivatives at one of the flag-subtracted numerators."""

    # A first jet is (value,derivative).
    def mul(*a):
        x, y = 1, 0
        for u, v in a:
            x, y = x * u, x * v + y * u
        return x, y

    def add(*a):
        return tuple(map(sum, zip(*a)))

    def neg(a):
        return -a[0], -a[1]

    def power(i):
        return 1, i

    def P(n):
        return n, comb(n, 2)

    def G(n):
        return comb(n, 2), comb(n, 2) * (n - 2)

    def first(l, n, d, miss):
        # j=0,4 or j=1,3 with length n for the smaller factor.
        # d=dim Hom(I_large,O_small); the reversed Hom has dimension d+4-2n.
        a = 10 - n - l
        A = add(neg(mul(power(1), G(a))), mul(P(2), power(10 - 2 * n), G(5 - l)))
        B = add(G(a), neg(mul(P(2), G(5 - l))))
        pair = add(mul(power(d), A), mul(power(d + 4 - 2 * n), B))
        assert pair[0] == 0
        return pair[1] + sum(k * (G(a - i)[0] - G(a)[0]) for i, k in miss)

    assert [
        first(4, 0, 0, ()),
        first(3, 0, 0, [(1, 3)]),
        first(3, 0, 0, [(1, 2)]),
        first(2, 0, 0, [(1, 2), (2, 1)]),
    ] == [45, 57, 63, 93]
    for d in (1, 3, 4):
        assert first(3, 1, d, ()) == 27
        assert all(first(2, 1, d, [(1, b)]) == 57 - 6 * b for b in (1, 2, 3))
    for d in range(10):
        middle = mul(
            power(d),
            add(
                G(6),
                neg(mul(P(2), G(3))),
                neg(mul((Q(1, 2), 0), power(2), P(2), P(3), P(3))),
            ),
        )
        assert middle == (0, Q(21, 2))
    return middle[1]


def middle(g):
    e, p, N, _C, h, _r, _u, j3, j4, b43, l3, H4 = g
    s = N * (N - 1)
    core = h[0][4] - H4 - 55 * s
    t04 = 45 * p[4] + 12 * l3 + 6 * b43 + 48 * j4
    t13 = 27 * e * p[3] + 30 * e * j3 - 6 * (b43 + e * j3)
    t22 = square_derivatives() * p[2] ** 2
    pieces = {
        "connected square": -Q(t04 + t13 + t22, 2),
        "primitive cost four": -6 * core,
        "marked primitive cost three": -(12 * e + 6 * (55 + 2) + 4) * s,
        "two orientations": -12 * s,
        "proper section in dual": -8 * s,
    }
    check = (
        -6 * h[0][4]
        - Q(33 * p[4] + 27 * e * p[3], 2)
        - Q(21 * p[2] ** 2, 4)
        - 12 * e * j3
        - 12 * j4
        + (-12 * e - 36) * s
    )
    assert sum(pieces.values()) == check
    return pieces


def counts():
    profiles_test()
    g = geometry()
    e, p, N, C, h = g[:5]
    terms = {0: neutral(e, p, N), 1: line(e, p, N, C), 4: residual(g), 5: middle(g)}
    bar = {d: whole(sum(v.values())) for d, v in terms.items()}
    omega = {}
    for d, v in bar.items():
        contribution = sum(Q(h[a][j], n * n) for (_, a, j), n in covers(5, 2, d, 5))
        omega[d] = whole(v - contribution)
    return terms, bar, omega


def save(folder):
    terms, bar, omega = counts()
    write(
        folder / "quintic_terms.csv",
        "r d j family signed_contribution",
        [(2, d, 5, a, b) for d, t in terms.items() for a, b in t.items()],
    )
    notes = {0: "NEUTRAL", 1: "LINE", 4: "QUARTIC", 5: "SQUARE"}
    out = []
    for d in bar:
        q1, qh, chi = charge(5, 2, d, 5)
        out.append(
            (
                "X5",
                2,
                d,
                5,
                -qh,
                q1,
                chi,
                bar[d],
                bar[d] - omega[d],
                omega[d],
                "conditional",
                f"QUINTIC_{notes[d]}.md",
            )
        )
    write(
        folder / "quintic_poles.csv",
        "X r d j q_power q1 chi bar_Omega multicover Omega status note",
        out,
    )
    return bar, omega


if __name__ == "__main__":
    print(save(ROOT / "basis" / "X5"))
