"""Verify the marked conic, line pairs, and degree-thirteen substitution."""

import argparse
from itertools import combinations, product
from math import comb
from pathlib import Path

# isort: off
from common import read
from incidence import P
from geometry import MODELS, conics, lines
from pencil_check import check
from marked_net_check import numerical
from thirteen_mark import STEM


def binary():
    # Row spaces over F2. A mixed hyperplane in 3+3 has pure intersections
    # of dimensions two and two. The final two tests use all target directions
    # or one forbidden pure three-space.
    counts = [0] * 4
    for J in combinations(range(5), 3):
        free = [(i, j) for i, c in enumerate(J) for j in range(c + 1, 5) if j not in J]
        for q in product((0, 1), repeat=len(free)):
            u = [1 << c for c in J]
            for v, (i, j) in zip(q, free):
                u[i] |= v << j
            full = [a ^ b ^ c for a in (0, u[0]) for b in (0, u[1]) for c in (0, u[2])]
            counts[0] += 1
            counts[1] += (
                max(sum((t & mask) == 0 for t in full) for mask in (7, 28)) <= 2
            )
            counts[2] += (
                max(sum((t & mask) == 0 for t in full) for mask in (7, 28)) <= 2
                and sum((t & 4) == 0 and (t & 3) == (t >> 3) for t in full) <= 2
            )
            counts[3] += sum(t < 8 for t in full) <= 2
    n, a, b, c = counts
    assert n == 155 and n - a == 2 * 7 and n - b == 3 * 7 and n - c == 1 + 7 * 3 * 2
    print("F2 intersections", *counts, flush=True)


def audit(k, src):
    assert k == 5
    e = MODELS[5][2]
    C = conics((3, 7, 31, 103, 127))
    N = lines(5)
    U = comb(N, 2)
    x = comb(5, 3)
    mixed = x - 2 * 3
    positive = x - 1 - 3 * 2
    same = numerical(3)[1]
    pure = 3 * 2 * 2
    # Count support contributions by the increment to the generic fibre.
    a = -x * (2 * e + 2 + 1)
    b = (2 * pure + mixed) * e + 4 * (pure + mixed) + 4 * positive
    c = same * e + 2 * (same + mixed) + 4 * positive
    linesums = [0] * 3
    for t in read(src / f"{STEM}_pieces.csv"):
        r, w, u, v = map(int, list(t.values())[4:])
        assert r * w * u == v
        linesums[[C, U, N].index(r)] += v
    assert linesums == [C * a, U * b, N * c]
    ordinary = 0
    for t in read(src / f"{STEM}_plane.csv"):
        d, i, p, f, j, l, h, H, B, v = map(int, list(t.values())[1:])
        assert d == 13 and f == P(k, d) - P(k, p) - P(k, d - p) - p and i == f + j + l
        assert h == 5 + P(k, d - p) - d - j and v == (-1) ** (i - l + h - 1) * h * H * B
        ordinary += v
    value = ordinary + sum(linesums)
    (q,) = read(src / f"{STEM}_terms.csv")
    assert not q["factor"] and int(q["coefficient"]) == value
    (r,) = read(src / "two_curve_frames.csv")
    (r4,) = (
        t
        for t in read(src / "residual_nets.csv")
        if (t["degree"], t["loss"]) == ("13", "4")
    )
    index = (
        int(r["constant"])
        + int(r["multiplier"]) * value
        + int(r["multiplier_2"]) * int(r4["B"])
    )
    assert index == int(read(src / "two_curve_frames_gv.csv")[0]["Omega"])
    print("X5", value, "Omega", index, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--before", type=Path)
    p.add_argument("--after", type=Path)
    p.add_argument("--dest", type=Path)
    args = p.parse_args()
    binary()
    check(5, args.before, args.after, args.dest, STEM, audit)
