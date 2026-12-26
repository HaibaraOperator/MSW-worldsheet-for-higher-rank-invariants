"""Extra rank-three equation on X5. See CUBIC_DEGREE_FOUR.md."""

import argparse
from collections import Counter
from math import floor
from pathlib import Path

# isort: off
from common import F, covers, key, lead, name, read, write
from cubic_lifts import charge, projection
from incidence import start
from neutral_frames import factors
from restricted import folder


def solve(gv, out):
    k, d, i = 5, 4, 4
    src = folder(name(k))
    B = factors(k, src, gv)
    model = name(k)
    T = {key(t): t for t in read(src / "dual_polar.csv")}
    j0 = floor(start(k, 3, d))
    u = 3, d, j0 + i
    profiles = list(projection(k, d, i))
    counts = Counter(row[-1] for row in profiles)
    assert counts["linear"] == 2 and counts["kernel"] == 5
    if not gv:
        print(model, u, counts)
        write(
            out / "degree_four_profiles.csv",
            "X r d j allowance slopes dual_cost minimum reason",
            [(model, *u, *t) for t in profiles],
        )
    for a in range(i):
        (lo, _, _, hi, var, _, _), _, _ = charge(k, d, a, B)
        assert not var and lo + hi == F(T[3, d, j0 + a]["bar_Omega"])
    (lo, width, delta, hi, var, _, _), pairs, detail = charge(k, d, i, B)
    assert lo == sum(t[-1] for t in pairs)
    assert not list(covers(k, *u)) and T[u]["status"] == "input"
    assert var == ("" if gv else "b_11_4")
    ans = lo + hi
    mult = width if var else 0
    print(model, u, ans, mult, var, lead(k, 3, d) + u[2], flush=True)
    label = "degree_four_gv" if gv else "degree_four"
    write(
        out / f"{label}.csv",
        "X r d j q_power loss parameter ordinary width difference_constant complementary_constant constant curve multiplier Omega",
        [
            (
                model,
                *u,
                lead(k, 3, d) + u[2],
                i,
                T[u]["parameter"],
                lo,
                width,
                delta,
                hi,
                ans,
                var,
                mult,
                ans if not var else "",
            )
        ],
    )
    write(
        out / f"{label}_overlap.csv",
        "X r d j degree loss curve common points difference",
        [(model, *u, 3 * k - d, *z) for z in detail],
    )
    if not gv:
        write(
            out / "degree_four_pairs.csv",
            "X r d j x y threshold loss_left width contribution",
            [(model, *u, *z) for z in pairs],
        )
    return ans, mult, B.get((3 * k - d, i))


def run(out, gv):
    pos = out / name(5) if out else folder(name(5))
    a, b, v = solve(False, pos)
    assert v is None
    if gv:
        c, d, v = solve(True, pos)
        assert d == 0 and c == a + b * v


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--gv", action="store_true")
    p.add_argument("--dest", type=Path)
    args = p.parse_args()
    run(args.dest, args.gv)
