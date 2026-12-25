"""Third loss of the octic conic family. Geometric assumptions in OCTIC_FOUR.md."""

import argparse
import sys
from collections import Counter
from pathlib import Path

from ambient import WEIGHTS
from common import key, read, write
from read_shared import at, folder, load, octic_three

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "fixed_msw"))
from branch_lines import graph_conics, incidence_series
from geometry import MODELS, P, m, points


def compute(src, dest):
    e = MODELS[2][2]
    assert m(2, 1) == 4 and m(2, 2) - m(2, 1) == 6
    assert P(2, 4) == 6 and P(2, 4) - 3 == 3
    assert [a for a in range(1, 4) if P(2, a) >= a] == [2]
    assert [a for a in range(1, 4) if P(2, a) + P(2, 4 - a) >= 3] == [2]
    p = [points(e, i) for i in range(4)]
    A = incidence_series(3)
    conics = [graph_conics(w[:4])[2] for w in WEIGHTS]
    assert conics[0] == conics[1]
    C = conics[0]
    h = {
        int(t["j"]): int(t["Omega"])
        for t in read(src / "X8_r1_j1000.csv")
        if t["d"] == "0"
    }
    primitive = [4, 3 * e, 2 * p[2] + 4, p[3] + A[3]]
    assert [-t + (C if i == 3 else 0) for i, t in enumerate(primitive)] == [
        h[j] for j in range(4)
    ]
    vertical = [0, 0, 4 * 3, 2 * ((4 - 1) * e + 3 * e)]
    assert vertical[3] == (3 - 1) * 3 * e + 2 * 3 * e
    skew = [0, 0, 6 // 2, A[1]]
    regular = [-(6 - i) * h[i] for i in range(4)]
    B = [x + y + v for x, y, v in zip(regular, vertical, skew, strict=True)]
    assert B[3] == 3 * (p[3] + A[3]) + 12 * e - 3 * C + 3 * e
    assert B[:3] == [int(t["B"]) for t in read(src / "bmt_seeds.csv") if t["d"] == "4"]
    write(
        dest / "octic_four.csv",
        "curve loss hyperplane_marks regular vertical skew B",
        (
            [f"b_4_{i}", i, primitive[i], regular[i], vertical[i], skew[i], B[i]]
            for i in range(4)
        ),
    )
    out = {}
    for table in ("curve", "bmt"):
        _, rows = load(src, 10, table)
        b = octic_three(src, 10, table) | {"b_4_3": B[3]}
        for t in read(src / (table + "_substitutions.csv")):
            r, d, j = key(t)
            p = t["parameter"]
            active = {v for w, x in rows[p] for v in w}
            if "b_4_3" not in active or not active <= b.keys():
                continue
            dep = max([int(v[4:]) for v in active - {"b_4_3"}], default="")
            y = at(rows[p], b)
            vals = [r, d, j, t["q_power"], p, dep, y]
            if p in out:
                assert out[p][:-1] == vals
                continue
            out[p] = vals + [table]
    assert len(out) == 5 and sum(t[5] == "" for t in out.values()) == 3
    assert sum(t[-1] == "curve" for t in out.values()) == 1
    write(
        dest / "octic_four_candidates.csv",
        "r d j q_power parameter degree_three_through_loss Omega support",
        sorted(out.values()),
    )
    print("X8", B, sorted(Counter(t[0] for t in out.values()).items()))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--dest", type=Path, required=True)
    compute(folder("X8"), ap.parse_args().dest)
