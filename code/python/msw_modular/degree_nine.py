"""Conditional degree-nine calculation on a general quintic at loss three."""

import sys
from itertools import product
from math import comb, floor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "fixed_msw"))
from bounds import gap
from geometry import P, conics, lines, m, points, sign, start, support

from common import F, covers, key, lead, read, write
from incidence import evaluate, signatures
from read_shared import at, folder, load


def tests():
    k, d, i = 5, 9, 3
    g = P(k, d) - i
    assert g == 8 and gap(k, d) == i
    assert max(P(k, x) + P(k, d - x) for x in range(1, d)) == 7
    assert [a for a in range(1, d) if a <= P(k, a)] == [5, 8]
    assert [P(k, x) for x in range(1, 5)] == [-1, -1, 0, 2]
    assert start(5, 1, 1) + start(5, 1, 3) + F(3, 5) == start(5, 1, 4) + 3
    # Minimum rank of evaluation by quadrics on a spanning section of length nine.
    for a in range(3, 9):
        residual = 4 if a == 3 else min(2, 9 - a)
        restriction = 3 if a == 3 else 4 if a < 8 else 5
        assert residual + restriction >= 6
    assert m(k, 1) + 6 > 2 * d - g
    # Check the finite-field split of a projectivised five-dimensional column space.
    # The values of the counting polynomials at q=1 are 1, 0 and 4.
    for q in (2, 3, 5, 7):
        ranks = [0, 0, 0]
        for a, b, c, d in product(range(q), repeat=4):
            j = 2 if (a * d - b * c) % q else int(any((a, b, c, d)))
            ranks[j] += 1
        assert ranks[0] == 1 and ranks[1] == (q + 1) ** 2 * (q - 1)
        assert ranks[2] == (q**2 - 1) * (q**2 - q)
        assert q**4 + sum(ranks[1:]) // (q - 1) == sum(q**j for j in range(5))
    # Check dimensions of the line family and the quartic presentation.
    assert comb(5, 2) - 5 - 1 == 4
    assert 2 * m(k, 1) - (comb(4, 2) - 1) == 5


def run(path, dest):
    tests()
    k, d, i = 5, 9, 3
    N, C = lines(k), conics()
    e = -200
    assert (N, C) == (2875, 609250)
    assert C == conics((3, 7, 37, 97, 211))
    h = {
        int(t["j"]): int(t["Omega"])
        for t in read(path / "X5_r1_j1000.csv")
        if t["d"] == "1"
    }
    L = m(k, 1) + P(k, d) - d
    assert L == 7 and h[1] == 3 * N
    old = {
        (int(t["d"]), int(t["loss"])): int(t["B"])
        for t in read(path / "curve_constants.csv")
    }
    assert (d, i) not in old
    B = {(0, a): int(a == 0) for a in range(i + 1)}
    B.update({(d, a): (L - a) * h[1 + a] for a in range(i + 1)})
    for a in range(i):
        assert B[d, a] == old[d, a]
    regular = B[d, i]
    raw_line = sign(4) * 2 * 4 * N * C
    raw_transverse = sign(7) * N * (e + 2)
    raw_plane = 0
    raw_reverse = 4 * raw_transverse
    raw_quartic = raw_transverse + raw_plane + raw_reverse
    assert raw_quartic == sign(7) * 5 * N * (e + 2)
    B[d, i] += sign(i) * (raw_line + raw_quartic)
    write(
        dest / "nine_factors.csv",
        "X d loss regular line_intrinsic transverse_intrinsic plane_intrinsic reverse_intrinsic sign curve B",
        [
            [
                "X5",
                d,
                i,
                regular,
                raw_line,
                raw_transverse,
                raw_plane,
                raw_reverse,
                sign(i),
                "b_9_3",
                B[d, i],
            ]
        ],
    )
    t = {key(w): w for w in read(path / "polar.csv")}
    _, rows = load(path)
    out = []
    for r in range(7, 11):
        j = floor(start(k, r, d)) + i
        sig = signatures(k, r, d, i)
        assert sig == (("full", 0, d, 0, 0),)
        w = support(k, r, d) - i
        assert not list(covers(k, r, d, j))
        assert t[r, d, j]["status"] == "free" and w == int(t[r, d, j]["chi"])
        u = t[r, d, j]["parameter"]
        y, _ = evaluate(k, r, d, i, sig, B)
        assert y == at(rows[u], {"b_9_3": B[d, i]})
        ordinary = sum(points(e, i - a) * B[d, a] for a in range(i)) + regular
        assert y == sign(w - 1) * w * (sign(i) * ordinary + raw_line + raw_quartic)
        out.append(
            ["X5", r, d, j, lead(k, r, d) + j, u, w, "b_9_3", B[d, i], y, 0, y, "N9"]
        )
    write(
        dest / "nine_candidates.csv",
        "X r d j q_power parameter width curve B bar_Omega multicover Omega flag",
        out,
    )
    print("b_9_3", B[d, i], [(z[1], z[3], z[-2]) for z in out])


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dest", type=Path, required=True)
    run(folder("X5"), parser.parse_args().dest)
