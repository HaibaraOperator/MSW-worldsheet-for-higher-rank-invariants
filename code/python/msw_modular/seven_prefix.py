"""X5 charge seven at rank three via a saturated plane prefix. See SEVEN_PREFIX.md."""

import argparse
from collections import defaultdict
from math import floor
from pathlib import Path

# isort: off
from common import covers, key, lead, read, write
from incidence import P, start, support
from projection import profiles, reverse, sections
from prefix_height import kernel
from prefix_cuts import COLUMNS
from saturated_prefix import proof
from dual_tests import limit
from dual_poly import dual
from surface_flags import parts
from restricted import folder
from neutral_frames import factors

STEM = "seven_prefix"
Z = (3, 7, 9)


def force(out):
    seen = []
    logs = defaultdict(list)
    for u, h in profiles(5, 3, 7, start(5, 3, 7) + 3):
        B = reverse(h, 6)
        c = sections(B, 1)
        ref = ""
        if B[0] == (1, -1) or c > u:
            test = "opposite"
        elif kernel(5, 3, 7, h, u, logs, 3):
            test = "growth"
            ref = len(logs["prefix"])
        else:
            test = "saturated"
            side, i, rows = proof(7, h)
            assert side == "dual" and i == 1 and u == 0
            ref = len(seen) + 1
            logs[test].extend(("X5", 7, 3, ref, side, i, *row) for row in rows)
        seen.append(("X5", 7, 3, u, " ".join(f"{r}/{d}" for r, d in h), c, test, ref))
    assert (len(seen), len(logs["prefix"]), len(logs["saturated"])) == (69, 29, 1)
    write(
        out / (STEM + "_profiles.csv"),
        "X degree loss slack rank_degree reverse_demand reason trial",
        seen,
    )
    write(
        out / (STEM + "_saturated.csv"),
        "X degree loss profile direction blocks growth step rank degree_at_step min_slope lower_bound allowed",
        logs.pop("saturated"),
    )
    for label in ("prefix", "growth"):
        write(out / (STEM + "_" + label + ".csv"), COLUMNS[label], logs[label])


def calculate(src, out, gv):
    k = 5
    r, d, j = Z
    D = k * r - d
    assert j == 3 + floor(start(k, r, d)) and not list(covers(k, *Z))
    assert limit(k, r, d) == 0 and 3 * k - 2 * d == 1
    assert all(2 * P(k, b) < 3 * b for b in range(1, D + 1))
    assert all(2 * max(3 * d - s * d, s * d) < 15 * s * (3 - s) for s in (1, 2))
    B = factors(k, src, gv)
    rules = {a: {None: b} for a, b in B.items()}
    old = {key(t): t for t in read(src / "dual_polar.csv")}
    rows = []
    for i in range(4):
        L, R, Y = dual(k, r, d, i, [("full", 0, d, 0, 0)], B, rules)
        low, high = L[()], R.get((), 0)
        v = support(k, 3, D) - i
        assert Y[()] == low + high and v == 19 - i
        flags = sum(t[-1] for t in parts(k, D, i, 0, B))
        l = Y.get(((d, i),), 0)
        h = Y.get(((D, i),), 0)
        assert set(Y) <= {(), ((d, i),), ((D, i),)}
        if i < 3:
            assert not (l or h) and low + high == int(old[r, d, j - 3 + i]["Omega"])
        else:
            assert old[Z]["status"] == "input"
            assert (l, h) == ((0, 0) if gv else (-17, 16))
        rows.append(("X5", r, d, j - 3 + i, i, flags, low, high, v, l, h, Y[()]))
    tag = STEM + ("_gv" if gv else "")
    write(
        out / (tag + "_checks.csv"),
        "X r d j loss flags_0 ordinary_constant opposite_constant opposite_width B7_coefficient B8_coefficient constant",
        rows,
    )
    ans = Y[()]
    if gv:
        (ref,) = read(out / (STEM + ".csv"))
        assert ans == int(ref["constant"]) - 17 * B[7, 3] + 16 * B[8, 3]
    write(
        out / (tag + ".csv"),
        "X r d j q_power loss parameter constant curve multiplier curve_2 multiplier_2 Omega",
        [
            (
                "X5",
                r,
                d,
                j,
                lead(k, r, d) + j,
                i,
                old[Z]["parameter"],
                ans,
                "" if gv else "b_7_3",
                l,
                "" if gv else "b_8_3",
                h,
                ans if gv else "",
            )
        ],
    )
    print("X5", tag, Z, ans, l, h)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--dest", type=Path)
    p.add_argument("--gv", action="store_true")
    a = p.parse_args()
    src = folder("X5")
    out = src if a.dest is None else a.dest / "X5"
    out.mkdir(parents=True, exist_ok=True)
    force(out)
    calculate(src, out, False)
    if a.gv:
        calculate(src, out, True)
