"""Count alternating pencil flags in coordinates and verify every changed polynomial."""

import argparse
from itertools import combinations
from pathlib import Path

# isort: off
from common import read
from incidence import P
from geometry import MODELS
from pencil_check import check
from ten_point import STEM


def audit(k, src):
    assert k == 5
    e = MODELS[k][2]
    wedges = list(combinations(range(4), 2))
    # Contract with the last coordinate away from the centre. At the centre
    # only the first three Koszul pairs survive in the minimal fibre.
    ordinary = singular = local = 0
    for pair in combinations(wedges, 2):
        local += 1
        ordinary += sum(3 not in w for w in pair)
        singular += sum(3 in w for w in pair)
    assert ordinary == singular == local == 15
    weights = [
        (e, local),
        (e * (e - 1), ordinary),
        (e, singular),
        (e, local),
        (5 - e, local),
    ]
    rows = read(src / f"{STEM}_pieces.csv")
    assert [(int(t["base"]), int(t["weight"])) for t in rows] == weights
    term = 0
    for r in read(src / f"{STEM}_plane.csv"):
        d, i, x, f, c, j, w, h, B, v = map(int, list(r.values())[1:])
        assert d == 10 and f == P(k, d) - P(k, x) - P(k, d - x) - x and i == f + c + j
        assert w == 5 + P(k, d - x) - d - c and v == (-1) ** (i - j + w - 1) * w * h * B
        if i == 5:
            term += v
    result = term - 15 * (e * e + 5)
    assert result == term + sum(int(t["contribution"]) for t in rows[1:])
    (row,) = read(src / f"{STEM}_terms.csv")
    assert int(row["coefficient"]) == result and (row["degree"], row["loss"]) == (
        "10",
        "5",
    )
    (a,) = read(src / "alternating.csv")
    index = sum(
        int(a[n]) for n in ("ordinary", "complementary_constant", "open", "restored")
    ) + result * int(a["multiplier"])
    assert int(a["constant"]) - 15 * result == index
    print("X5", result, index, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--before", type=Path)
    p.add_argument("--after", type=Path)
    p.add_argument("--dest", type=Path)
    args = p.parse_args()
    check(5, args.before, args.after, args.dest, STEM, audit)
