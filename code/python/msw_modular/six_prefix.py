"""X5, rank three and degree six at the first equal width. See SIX_PREFIX.md."""

import argparse
from collections import defaultdict
from math import floor
from pathlib import Path

# isort: off
from common import covers, key, lead, read, write
from incidence import P, start, support
from projection import profiles, reverse, sections
from prefix_cuts import COLUMNS
from prefix_height import kernel
from neutral_frames import factors
from dual_curves import hyp
from dual_poly import dual, expand
from dual_tests import limit
from shared import terms
from surface_flags import parts, threshold
from restricted import folder

STEM = "six_prefix"
Z = (3, 6, 8)


def force(out):
    seen = []
    logs = defaultdict(list)
    for u, h in profiles(5, 3, 6, start(5, 3, 6) + 3):
        B = reverse(h, 6)
        c = sections(B, 1)
        if B[0] == (1, -1) or c > u:
            test = "opposite"
            ref = ""
        else:
            assert kernel(5, 3, 6, h, u, logs, 3)
            test = "growth"
            ref = len(logs["prefix"])
        seen.append(("X5", 6, 3, u, " ".join(f"{r}/{d}" for r, d in h), c, test, ref))
    assert len(seen) == 45 and len(logs["prefix"]) == 18
    assert [r[-3:] for r in logs["prefix"] if r[-3] > 1] == [(2, 5, 2)]
    write(
        out / (STEM + "_profiles.csv"),
        "X degree loss slack rank_degree reverse_demand reason trial",
        seen,
    )
    for label in ("prefix", "growth"):
        write(out / (STEM + "_" + label + ".csv"), COLUMNS[label], logs[label])


def calculate(src, out):
    force(out)
    r, d, j = Z
    k = 5
    D = k * r - d
    assert j == 3 + floor(start(k, r, d)) and not list(covers(k, *Z))
    assert limit(k, r, d) == 0 and threshold(k, D, 1) == 3
    assert all(2 * P(k, b) < 3 * b for b in range(1, D + 1))
    for s in (1, 2):
        for x in (0, 1):
            left = 2 * max(3 * (d + x) - s * d, 3 * x + s * d)
            bound = 3 * k * s * (3 - s)
            assert left == bound if x else left < bound
    B = factors(k, src, False)
    rules = {a: {None: b} for a, b in B.items()}
    old = {key(t): t for t in read(src / "dual_polar.csv")}
    rows = []
    for i in range(4):
        L, R, Y = dual(k, r, d, i, [("full", 0, d, 0, 0)], B, rules)
        low, high = L[()], R.get((), 0)
        assert not set(R) - {()} and Y == {(): low + high}
        h0, h1 = (hyp(k, D, i, x, rules)[None] for x in (0, 1))
        v = support(k, 3, D) - i
        diff = h1 - h0
        move = v * diff
        assert v == support(k, r, d) - i - 3
        if i < 3:
            assert not (diff or high)
            assert int(old[r, d, j - 3 + i]["Omega"]) == low
        else:
            assert diff == -B[1, 0] * B[7, 0]
            assert expand(terms(k, r, d, i, [("full", 1, 7, 3, 0)], B), rules) == {
                (): move
            }
            assert old[Z]["status"] == "input"
        assert sum(t[-1] for t in parts(k, D, i, 1, B)) == h1
        assert high == v * (B[D, i] - h0)
        assert high - move == v * (B[D, i] - h1)
        rows.append(
            (
                "X5",
                r,
                d,
                j - 3 + i,
                i,
                B[D, i],
                h0,
                h1,
                low,
                high,
                v,
                move,
                low + move,
                high - move,
                low + high,
            )
        )
    write(
        out / (STEM + "_checks.csv"),
        "X r d j loss B9 flags_0 flags_1 ordinary_0 opposite_0 common_width move ordinary_1 opposite_1 Omega",
        rows,
    )
    omega = low + high
    write(
        out / (STEM + ".csv"),
        "X r d j q_power loss parameter Omega",
        [("X5", r, d, j, lead(k, r, d) + j, i, old[Z]["parameter"], omega)],
    )
    print("X5", Z, "Omega", omega, "growth", len(read(out / (STEM + "_growth.csv"))))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--dest", type=Path)
    a = p.parse_args()
    src = folder("X5")
    out = src if a.dest is None else a.dest / "X5"
    out.mkdir(parents=True, exist_ok=True)
    calculate(src, out)
