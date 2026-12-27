"""Check the graph contribution, the reverse flags and the resulting polar substitutions."""

import argparse
from itertools import combinations, product
from pathlib import Path

# isort: off
from common import name, read
from incidence import P
from geometry import MODELS, lines
from graph_pair_mark import STEM
from pencil_check import check


def vertical(p):
    # Three-spaces of U + H_p over F_p. U has two basis elements, of
    # which the first also vanishes at the extra projected point.
    total = 0
    # Mod out by the compulsory pair (first element, 0) and look at
    # two-spaces in the remaining four-space.
    for piv in combinations(range(4), 2):
        free = [
            (i, j) for i, c in enumerate(piv) for j in range(c + 1, 4) if j not in piv
        ]
        for values in product(range(p), repeat=len(free)):
            a, b = ([int(c == j) for j in range(4)] for c in piv)
            for x, (i, j) in zip(values, free):
                (a, b)[i][j] = x
            if not (a[0] or b[0]):
                continue
            if not any(
                (a[u] * b[v] - a[v] * b[u]) % p for u, v in combinations((1, 2, 3), 2)
            ):
                continue
            total += 1
    assert total == (1 + p + p * p) * (p * p - 1)
    return total // (p - 1)


def audit(k, src):
    X = name(k)
    e = MODELS[k][2]
    y = 2 + (2 if k == 2 else 0) - 4
    v = 2 if k == 2 else e - y
    a = 0
    for r in read(src / f"{STEM}_plane.csv"):
        d, i, x, f, c, j, w, h, B, t = map(int, list(r.values())[1:])
        assert (
            d == 3 * k - 1
            and f == P(k, d) - P(k, x) - P(k, d - x) - x
            and i == f + c + j
        )
        assert w == 4 + P(k, d - x) - d - c and t == (-1) ** (i - j + w - 1) * w * h * B
        a += t
    # Each coordinate quotient annihilates either all five coordinates
    # or precisely a four-space. Count the flags instead of using a binomial.
    net = 0
    for r in read(src / f"{STEM}_pieces.csv"):
        if r["locus"] in ("quadratic", "vertical_reverse"):
            continue
        w = sum(
            i >= int(r["evaluation_rank"]) or i not in U
            for i in range(int(r["target_rank"]))
            for U in combinations(range(5), 3)
        )
        assert w == int(r["weight"])
        net += int(r["base"]) * w
    assert net == 8 * e + 6 * y + 20
    b = a + (-1) ** k * lines(k) * (net + 4 + 6 * v)
    (row,) = read(src / f"{STEM}.csv")
    assert int(row["B"]) == b
    assert int(row["vertical_reverse"]) == (-1) ** k * lines(k) * v * 6
    assert int(read(src / f"{STEM}_terms.csv")[0]["coefficient"]) == b
    (f,) = read(src / "frame.csv")
    idx = (
        sum(
            int(f[q])
            for q in ("low", "high_constant", "open", "no_base", "base", "other")
        )
        + int(f["signed_width"]) * b
    )
    assert idx == int(row["Omega"])
    print(X, b, idx, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--before", type=Path)
    p.add_argument("--after", type=Path)
    p.add_argument("--dest", type=Path)
    args = p.parse_args()
    print("Finite field tests", [(q, vertical(q)) for q in (2, 3, 5, 7)])
    for k in (2, 3):
        check(k, args.before, args.after, args.dest, STEM, audit)
