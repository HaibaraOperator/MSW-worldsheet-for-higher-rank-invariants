"""Recompute horizontal counts as products and verify the polar substitution."""

import argparse
from math import prod
from pathlib import Path

# isort: off
from common import read
from octic_fifth import STEM
from geometry import MODELS, lines, points
from ambient import WEIGHTS
from branch_lines import strata, graph_conics
from pencil_check import check
from surface_flags import primitive


def mul(u, v):
    return [sum(u[i] * v[j - i] for i in range(j + 1)) for j in range(6)]


def series(n):
    # ((1+q)/(1-q))^n for n ordinary base points, allowing n < 0.
    g = [1] + [0] * 5
    q = [1] + [2 * (1 if n >= 0 else (-1) ** j) for j in range(1, 6)]
    for _ in range(abs(n)):
        g = mul(g, q)
    return g


def independent(p):
    n = 2 - len(p)
    factors = [[1] * (a + 1) + [2 * (a % 2 == 0)] * max(0, 6 - a) for a in p]

    def omit(i):
        v = series(n - int(i < 0))
        for j, F in enumerate(factors):
            if i != j:
                v = mul(v, F)
        return v

    T = omit(len(p))
    support = n * (T[4] - omit(-1)[4])
    nc = 0
    for i, a in enumerate(p):
        g = omit(i)
        support += T[4] - g[4]
        if a >= 2:
            nc += mul(g, [0] + factors[i][2:7])[4]
    return T, support, nc


def audit(k, src):
    assert k == 2
    e = MODELS[2][2]
    b = 8 - e
    N = lines(2)
    C = graph_conics(WEIGHTS[1][:4])[2]
    U = N * (N - 2) // 2
    records = strata((1, 11, 131, 1511))
    col = trans = third = mixed = sing = 0
    for r in read(src / f"{STEM}_marks.csv"):
        p = tuple(map(int, r["partition"].split()))
        w = records.pop(p)
        assert int(r["Euler"]) == w
        v, sup, nc = independent(p)
        h = v[1]
        assert h == int(r["h"]) and v[2] + 2 == int(r["H2"])
        assert v[3:] == [int(r["horizontal" + str(i)]) for i in range(3, 6)]
        assert sup == int(r["support"]) and nc == int(r["noncartier"])
        col += w * (4 * v[3] + 4 * v[5] + (e - h) * v[4] + 2 * sup - nc)
        trans += w * (v[3] + 2 * h + (v[2] + 2) * (e - h))
        third += w * h**3
        mixed += w * (v[3] + 2 * h)
        sing += w * sum(a >= 2 for a in p) * h
    assert not records

    # Local Euler-Quot/Hilbert ratios through order three.
    def convolve(h, q):
        return [sum(h[i] * q[j - i] for i in range(j + 1)) for j in range(4)]

    assert convolve([1, 1, 2, 3], [1, 1, 0, 0]) == [1, 2, 3, 5]
    assert convolve([1, 1, 2, 3], [1, 1, 1, 0]) == [1, 2, 4, 6]
    for c in (2, 3):
        assert convolve([1, 1, 3, 3 + c], [1, 1, 1, 0]) == [1, 2, 5, 7 + c]
    # Count projected triples on a plane by span, separating constant tuples.
    same2 = 4 * (4 - b) + b
    same3 = 8 * (4 - b) + b
    line3 = third - 3 * same3
    G3 = (e**3 - same3 - line3) + 2 * line3 + 3 * same3
    G = 2 * (e * e - same2) + 3 * same2
    V = 3 * (points(e, 3) + mixed) + (G3 + 3 * G) // 2 + sing - b + (3 + 8) * 3 * e
    grand = (
        -primitive(2)[0, 5]
        + V
        + col
        + trans
        + (-2 * e - 12) * C
        + (e + 20) * U
        + 14 * N
    )
    pieces = read(src / f"{STEM}_pieces.csv")
    assert all(
        prod(int(r[c]) for c in ("base", "weight")) == int(r["contribution"])
        for r in pieces
    )
    assert grand == sum(int(r["contribution"]) for r in pieces)
    (t,) = read(src / f"{STEM}_terms.csv")
    assert (t["degree"], t["loss"], t["factor"]) == ("4", "5", "")
    assert int(t["coefficient"]) == grand
    (a,) = read(src / f"{STEM}_checks.csv")
    assert grand == int(a["geometry"]) == int(a["series"]) and int(a["difference"]) == 0
    print("X8", grand, "verified", flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--before", type=Path)
    p.add_argument("--after", type=Path)
    p.add_argument("--dest", type=Path)
    a = p.parse_args()
    check(2, a.before, a.after, a.dest, STEM, audit)
