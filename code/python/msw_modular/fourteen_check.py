"""Check degree fourteen against the individual quotient ranks and the polar tables."""

import argparse
from collections import Counter
from itertools import combinations
from pathlib import Path

# isort: off
from common import read
from incidence import P
from geometry import MODELS, lines, points
from pencil_check import check
from quintic_fourteen import STEM


def audit(k, src):
    assert k == 5
    e = MODELS[5][2]
    N = lines(5)
    F = read(src / f"{STEM}_frames.csv")
    # Total single-column incidences and dual projectivizations of their evaluation cokernels.
    I1 = next(
        int(t["total"])
        for t in read(src / "pencil_point_incidence.csv")
        if t["columns"] == "1"
    )
    I2 = next(
        int(t["total"])
        for t in read(src / "two_points_incidence.csv")
        if t["columns"] == "1"
    )
    ranks = [
        sum(
            int(t["rank" + str(j)])
            for t in read(src / "two_points_evaluation.csv")
            if t["source"] == "all"
        )
        for j in range(3)
    ]
    assert sum(ranks) == int(F[2]["quot"])
    assert sum(a * (14 - j) for j, a in enumerate(ranks)) == I2
    for j, (direct, dual) in enumerate(
        ((14, 0), (I1, 2), (I2, 2 * ranks[0] + ranks[1]))
    ):
        assert int(F[j]["pencil"]) == dual - direct

    def count(n):
        return sum(1 for _ in combinations(range(n), 3))

    # At a point, a quotient of the residual kernel kills a hyperplane of columns.
    first = count(7)
    marks = count(6) * (e * 2 + 2)
    correction = [
        -(14 - 2 * j) * points(e, j) - u
        for j, u in enumerate((0, first, marks + count(6)))
    ]
    assert correction == [int(t["correction"]) for t in F]
    t = Counter()
    for row in read(src / f"{STEM}_plane.csv"):
        d, i, x, f, c, j, w, h, B, v = map(int, list(row.values())[1:])
        assert d == 14 and f == P(k, d) - P(k, x) - P(k, d - x) - x and i == f + c + j
        assert w == 5 + P(k, d - x) - d - c and v == (-1) ** (i - j + w - 1) * w * h * B
        t[i] += v
    new = {}
    for row in read(src / f"{STEM}.csv"):
        i, a, b, B = map(int, list(row.values())[2:])
        assert (
            t.pop(i) == a
            and b == (0 if i < 4 else N * correction[i - 4])
            and a + b == B
        )
        if i > 4:
            new[i] = B
    assert not t
    table = read(src / f"{STEM}_terms.csv")
    assert new == {int(r["loss"]): int(r["coefficient"]) for r in table}
    # Contract the two earlier rank-three affine equations directly.
    for j, tag in [(7, "pencil_point"), (8, "two_points")]:
        (r,) = read(src / (tag + ".csv"))
        u = int(r["constant"]) + int(r["multiplier"]) * new[j - 2]
        if j == 8:
            u += new[5] * int(r["multiplier_2"])
        (v,) = read(src / (tag + "_gv.csv"))
        assert int(v["Omega"]) == u
        print("X5", 3, 1, j, u, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--before", type=Path)
    p.add_argument("--after", type=Path)
    p.add_argument("--dest", type=Path)
    args = p.parse_args()
    check(5, args.before, args.after, args.dest, STEM, audit)
