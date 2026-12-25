"""Further optional incidence equations from lifted sections. See LIFT.md.

Evaluation on the published data needs only the Python standard library.
Regeneration uses the sibling fixed_msw geometry, without any index archive.
"""

import argparse
from collections import Counter
from functools import cache
from math import ceil, floor
from pathlib import Path

# isort: off
from incidence import P, evaluate, seed, start, support
from bounds import (
    CAP,
    maps,
    pencil_tail,
    primitive_bound,
    proper_lift,
    section_gap,
    tail,
)
from geometry import GAMMA, m, sign

from common import ROOT, F, covers, key, lead, name, read, write

from rank_zero import single
from restricted import conditions, expand, folder
from shared import curve, terms


@cache
def energy(k, a, d):
    """Test the original threshold, allowing all equal-slope splittings."""
    u = min(d % (k * a), -d % (k * a))
    ans = start(k, a, u)
    for b in range(1, a):
        h = F(d * b, a) - F(k * b * (a - b), 2)
        if h.denominator == 1:
            x = int(h)
            ans = min(
                ans,
                energy(k, b, x) + energy(k, a - b, d - x) + F(k * a * b * (a - b), 8),
            )
    return ans


@cache
def first(k, d, a):
    """Upper bound on g-1 at *minimal* equation degree a."""
    if a == 1:
        return P(k, d)
    bound = (a - 1) * d - m(k, a - 1) + tail(k, d, a, d)
    top = floor(F(a * d, 2) + F(d * d, 2 * k * a) - energy(k, a, d))
    for b in range(1, a):
        v = a - b
        for x in range(1, ceil(F(b * d, a) - F(k * b * v, 2))):
            top = max(top, first(k, x, b) + v * x + first(k, d - x, v))
    return min(P(k, d), bound, top)


@cache
def gap(k, d):
    """Induct on the degree, explicitly covering auxiliary curves through 10k."""
    assert 0 < d <= 10 * k
    assert pencil_tail(k, d, 0) == P(k, d) + d
    top = max(
        [first(k, d, a) for a in range(2, 8)] + [7 * d - m(k, 7) + tail(k, d, 8, d)]
    )
    sep = max((P(k, x) + P(k, d - x) for x in range(1, d)), default=-(10**6))
    top = min(top, max(sep, tail(k, d, 0, d - 1) - d))
    orig = section_gap(k, d) if d <= CAP[k] else 0
    return max(orig, P(k, d) - top)


def raw_maps(k, r, d, i, g):
    # Only test rank-zero objects with changed gamma. Restore it before
    # invoking any cached genus or lift calculation.
    old = GAMMA[k]
    try:
        GAMMA[k] = g
        return list(maps(k, r, d, i))
    except ValueError:
        return []
    finally:
        GAMMA[k] = old


def test(k, r, d, i, g):
    """Return a certificate only for a single untwisted, unopposed ideal."""
    if 2 * d >= k * r:
        return []
    result = []
    for n, a, t, s, l, u in raw_maps(k, r, d, i, g):
        if n != 1 or (a, t, r - s) not in ((0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)):
            return []
        if max(l, u) >= 10 * k + 1:
            return []
        if t == 0 and s == r:
            e = d - k * r * a
            for x in range(max(-e, 0), min(floor(l), floor(u) - e) + 1):
                y = x + e
                cost = r * min(x, y) + P(k, abs(e)) - P(k, x) - P(k, y)
                if cost > i:
                    continue
                if a:
                    loss = gap(k, x)
                    if loss <= i - cost:
                        return []
                    result.append(("twist", x, y, cost, i - cost, loss, ""))
                else:
                    if x or support(k, r, d) - i <= 0:
                        return []
                    if any(
                        2 * max(y * r - b * d, b * d) >= k * b * r * (r - b)
                        for b in range(1, r)
                    ):
                        return []
                    if any(2 * P(k, b) >= r * b for b in range(1, y + 1)):
                        return []
                    result.append(("full", x, y, cost, i - cost, "", ""))
        else:
            for x in range(floor(l) + 1):
                for y in range((floor(u) if t else x) + 1):
                    h = d - k * (r - 1) + x - y
                    low = (
                        support(k, r, d)
                        - m(k, r - 1)
                        - P(k, x)
                        - P(k, y)
                        + (r - 1) * y
                        - primitive_bound(k, h)
                    )
                    assert low.denominator == 1
                    if low > i:
                        continue
                    loss = i - int(low)
                    if x or (not t and y) or (t and not proper_lift(k, h, loss)):
                        return []
                    result.append(
                        ("kernel" if t else "proper", x, y, int(low), loss, "", h)
                    )
    return result if sum(v[0] == "full" for v in result) == 1 else []


def admitted(k, r, d, i):
    return (("full", 0, d, 0, 0),) if test(k, r, d, i, F(0)) else ()


def direct_input(k, src):
    f = ROOT / "inputs" / (name(k) + ".csv")
    if not f.exists():
        f = src.parent / (name(k) + ".csv")
    return {key(v): v for v in read(f)}


def additional(k):
    for r in range(3, 11):
        for d in range((k * r + 1) // 2):
            j0 = floor(start(k, r, d))
            for i in range(ceil(-lead(k, r, d)) - j0):
                if single(k, r, d, i, F(0)):
                    continue
                cert = test(k, r, d, i, F(0))
                if not cert:
                    break
                yield (r, d, j0 + i), i, cert


def schema(src, r=10, store=None):
    """Return all coordinates needed for lift.py, with their first uses."""
    table = {
        v["coordinate"]: key(v)
        for v in read(src / "restricted_coordinates.csv")
        if int(v["r"]) <= r
    }
    for row in read((store or src) / "lift_equations.csv"):
        u = key(row)
        if u[0] > r:
            continue
        assert table.pop(row["parameter"]) == u
        a = row["pivot"]
        if a:
            assert a not in table or u < table[a]
            table[a] = u
    return table


def assignment(src, values, r=10, store=None):
    """Transform a complete lifted assignment to the restricted coordinates."""
    if not 1 <= r <= 10:
        raise ValueError(r)
    table = schema(src, r, store)
    if values.keys() != table.keys() or not all(
        type(n) is int for n in values.values()
    ):
        raise ValueError(f"Expected {len(table)} integer coordinates at rank {r}.")
    result = dict(values)
    for v in read((store or src) / "lift_terms.csv"):
        if int(v["r"]) > r:
            continue
        a = v["parameter"]
        w = int(v["coefficient"]) * (values[v["curve"]] if v["curve"] else 1)
        result[a] = result.get(a, 0) + w
    return {
        v["coordinate"]: result[v["coordinate"]]
        for v in read(src / "restricted_coordinates.csv")
        if int(v["r"]) <= r
    }


def lift(src, values, r=10):
    return expand(src, assignment(src, values, r), r)


def build(k, src, out):
    model = name(k)
    for d in range(1, 10 * k + 1):
        assert gap(k, d) > 0
    B, _, seeds = seed(k, 128, direct_input(k, src), admitted)
    seeded = {(10, d, j) for d, i, j, b in seeds}
    for z, v in conditions(k, src).items():
        u = tuple(map(int, z.split("_")[1:]))
        assert B.get(u, v) == v
        B[u] = v
    polar = {key(t): t for t in read(src / "restricted_polar.csv")}
    old = {t["coordinate"]: key(t) for t in read(src / "restricted_coordinates.csv")}
    pivots = old.copy()
    comparisons = Counter()
    seed_checks = Counter()
    inc = Counter()
    absolute = Counter()
    certs = []
    eq = []
    connections = []
    coeffs = []
    additions = {}
    for u, i, cert in additional(k):
        r, d, _ = u
        x = polar[u]
        t = (("full", 0, d, 0, 0),)
        assert admitted(k, r, d, i) == t
        if x["bar_Omega"]:
            assert F(x["bar_Omega"]) == evaluate(k, r, d, i, t, B)[0]
            if u in seeded:
                seed_checks[r] += 1
            else:
                comparisons[r] += 1
            continue
        assert x["status"] == "input" and x["multicover"] == "0"
        for v, h in covers(k, *u):
            assert polar[v]["Omega"] == "0"
        p = x["parameter"]
        assert pivots.pop(p) == u
        row = terms(k, r, d, i, t, B)
        if not row:
            row = {(): 0}
        active = curve(d, i)
        pivot = ""
        if (d, i) not in B:
            assert row[(d, i),] == sign(support(k, r, d) - 1) * (support(k, r, d) - i)
            if active not in pivots or u < pivots[active]:
                pivot = active
                prev = pivots.get(active, ("", "", ""))
                connections.append([model, *u, p, pivot, row[(d, i),], *prev])
                pivots[active] = u
        val = ""
        if not any(row):
            val = row[()]
            absolute[r] += 1
        for m0, v in sorted(row.items()):
            assert len(m0) <= 1
            z = curve(*m0[0]) if m0 else ""
            if z:
                assert pivots[z][0] <= r
            coeffs.append([model, *u, p, z, v])
        g = F(0)
        for w in range(16, 0, -1):
            s = GAMMA[k] * w / 16
            if test(k, r, d, i, s):
                g = s
                break
        for v in cert:
            certs.append([model, *u, i, *v])
        inc[r] += 1
        eq.append([model, *u, i, x["q_power"], p, pivot, val, 0, val, g])
        additions[p] = (u, i, t)
    for v in read(src / "restricted_witness.csv"):
        assert v["parameter"] in pivots
    write(
        out / "lift_equations.csv",
        "X r d j loss q_power parameter pivot Omega multicover bar_Omega tested_gamma",
        eq,
    )
    write(out / "lift_terms.csv", "X r d j parameter curve coefficient", coeffs)
    write(
        out / "lift_pivots.csv",
        "X r d j parameter curve diagonal old_r old_d old_j",
        connections,
    )
    write(
        out / "lift_tests.csv", "X r d j loss signature x y cost allowance gap h", certs
    )
    summary = []
    for t in read(src / "restricted_summary.csv"):
        r = int(t["r"])
        new = schema(src, r, out)
        assert new == {z: u for z, u in pivots.items() if u[0] <= r}
        left = sum(u[0] == r for u in new.values())
        numeric = int(t["numeric"]) + absolute[r]
        before = int(t["remaining"])
        summary.append(
            [
                model,
                r,
                t["polar"],
                inc[r],
                absolute[r],
                numeric,
                before,
                before - left,
                left,
                len(new),
                comparisons[r],
                seed_checks[r],
            ]
        )
        for trial in range(2):
            values = {
                z: (7 * j * j + trial * 19 * j + 5 + trial) % 79 - 39
                for j, z in enumerate(sorted(new))
            }
            a = assignment(src, values, r, out)
            q = expand(src, a, r)
            trial_B = B | {
                tuple(map(int, z.split("_")[1:])): v
                for z, v in values.items()
                if z.startswith("b_")
            }
            for z, (u, i, t) in additions.items():
                if u[0] > r:
                    continue
                assert q[z] == evaluate(k, u[0], u[1], i, t, trial_B)[0]
    write(
        out / "lift_summary.csv",
        "X r polar substitutions predictions numeric earlier_remaining eliminated remaining cumulative checks seed_checks",
        summary,
    )
    print(
        model,
        len(eq),
        "equations",
        sum(absolute.values()),
        "numbers",
        len(old) - len(pivots),
        "reductions",
        len(pivots),
        "remaining",
        sum(comparisons.values()),
        "checks",
        flush=True,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--dest", type=Path, required=True)
    p.add_argument("--k", type=int, nargs="+", default=[5, 3, 2], choices=[5, 3, 2])
    args = p.parse_args()
    for k in args.k:
        dest = args.dest / name(k)
        dest.mkdir(exist_ok=True, parents=True)
        build(k, folder(name(k)), dest)
