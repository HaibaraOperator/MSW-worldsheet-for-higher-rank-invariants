"""Fixed-polynomial rank-four tests on the covers. See QUARTIC_PREFIX.md."""

import argparse
from collections import defaultdict
from math import floor
from pathlib import Path

# isort: off
from common import F, covers, name, key, lead, read, write
from incidence import P, start, support
from bounds import middle, primitive_bound
from geometry import m
from minimal_surface import avoid_any
from projection import profiles, reverse, sections
from prefix_cuts import COLUMNS
from prefix_height import kernel
from neutral_frames import factors
from dual_curves import hyp
from dual_poly import dual
from dual_tests import limit
from surface_flags import parts, threshold
from restricted import folder

STEM = "quartic_prefix"
CASES = {2: (1, 3), 3: (3, 4)}


def force(k, d, i, out):
    seen = []
    logs = defaultdict(list)
    for u, h in profiles(k, 4, d, start(k, 4, d) + i):
        B = reverse(h, 7)
        c = sections(B, 1)
        if B[0] == (1, -1) or c > u:
            test, ref = "opposite", ""
        else:
            assert kernel(k, 4, d, h, u, logs, i)
            test, ref = "growth", len(logs["prefix"])
        seen.append(
            (name(k), 4, d, i, u, " ".join(f"{r}/{v}" for r, v in h), c, test, ref)
        )
    assert (len(seen), len(logs["prefix"]), len(logs["growth"])) == {
        2: (2, 0, 0),
        3: (12, 5, 7),
    }[k]
    write(
        out / (STEM + "_profiles.csv"),
        "X r d loss slack rank_degree reverse_demand reason trial",
        seen,
    )
    if logs["prefix"]:
        for label in ("prefix", "growth"):
            write(out / (STEM + "_" + label + ".csv"), COLUMNS[label], logs[label])


def curves(k, src, gv):
    B = factors(k, src, gv)
    if k == 3:
        for q in read(src / "marked_nets.csv"):
            z = (int(q["degree"]), int(q["loss"]))
            if z[0] == 9 and z[1] <= 4:
                assert B.setdefault(z, int(q["B"])) == int(q["B"])
    return B


def calculate(k, src, out, gv):
    d, i = CASES[k]
    r = 4
    D = r * k - d
    j0 = floor(start(k, r, d))
    Z = (r, d, j0 + i)
    assert j0 == 3 and middle(k, r, d, i) and not list(covers(k, *Z))
    force(k, d, i, out)
    h = limit(k, r, d)
    assert h == 2 and (r - 1) * F(k * r - 2 * d, 2 * r) == F(9, 4)
    assert 2 * h < D - k and min(support(k, r, d), support(k, r, D)) > i
    assert all(2 * P(k, t) < r * t for t in range(1, d + h + 1))
    for b in range(1, D + 1):
        if 2 * P(k, b) >= r * b:
            assert h >= D - b and 2 * avoid_any(k, b, h - D + b) < r * b
    B = curves(k, src, False)
    if gv:
        optional = curves(k, src, True)
        assert all(optional[z] == v for z, v in B.items())
    rules = {z: {None: v} for z, v in B.items()}
    old = {key(t): t for t in read(src / "dual_polar.csv")}
    cases = []
    entries = []
    for x in range(h + 1):
        y = x + d
        cost = threshold(k, D, x)
        assert cost == r * x + P(k, d) - P(k, x) - P(k, y)
        gap = min(
            k * r * s * (r - s) - 2 * max(r * y - s * d, r * x + s * d)
            for s in range(1, r)
        )
        assert gap > 0
        proper = (
            support(k, r, D)
            - m(k, r - 1)
            + (r - 1) * x
            - P(k, x)
            - primitive_bound(k, k - d - x)
        )
        assert proper == cost
        width = support(k, r, d) - i - r * x
        flag = m(k, 1) + P(k, D - x) - D - i + cost
        if cost <= i:
            assert min(width, flag) > 0
            entries.append(("full", x, y, cost, 0))
        cases.append(
            (name(k), r, d, i, x, y, cost, proper, gap, width, flag, int(cost <= i))
        )
    write(
        out / (STEM + "_pairs.csv"),
        "X r d loss x y first_loss proper_lower support_gap ordinary_width flag_width active",
        cases,
    )
    checks = []
    for l in range(i + 1):
        E = [a for a in entries if a[3] <= l]
        L, R, Y = dual(k, r, d, l, E, B, rules)
        A = sum(t[-1] for t in parts(k, D, l, h, B))
        assert A == hyp(k, D, l, h, rules)[None]
        low, high = L[()], R.get((), 0)
        assert not set(R) - {()} and Y == {(): low + high}
        z = (r, d, j0 + l)
        if l < i:
            assert int(old[z]["Omega"]) == low + high
        else:
            assert old[z]["status"] == "input"
        checks.append((name(k), *z, l, B[D, l], A, B[D, l] - A, low, high, low + high))
    write(
        out / (STEM + "_checks.csv"),
        "X r d j loss B flags residual ordinary opposite Omega",
        checks,
    )
    write(
        out / (STEM + ".csv"),
        "X r d j q_power loss parameter Omega",
        [(name(k), *Z, lead(k, r, d) + Z[-1], i, old[Z]["parameter"], low + high)],
    )
    print(name(k), Z, "ordinary", low, "opposite", high, "Omega", low + high)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--dest", type=Path)
    p.add_argument(
        "--gv", action="store_true", help="Also check the common factors with GV"
    )
    a = p.parse_args()
    for k in CASES:
        src = folder(name(k))
        out = src if a.dest is None else a.dest / name(k)
        out.mkdir(parents=True, exist_ok=True)
        calculate(k, src, out, a.gv)
