"""Track the independent quintic correction and compare common numerical positions."""

from collections import Counter

from common import key, name, read, write
from dual_curves import extend, numbers
from dual_poly import combine, dual
from incidence import MODELS, points, sign, support
from shared import curve
from surface_test import tests


def change(r, d, i, E, known, before, after):
    """Difference by telescoping the two factors. Both copies can depend on B6."""
    row = Counter()
    for _, x, y, f, _ in E:
        b = i - f - 3
        if b < 0 or 6 not in (x, y):
            continue
        w = support(5, r, d) - i - r * x
        c = sign(w + b + 2) * w * (after - before)
        for p, q, other in ((x, y, before), (y, x, after)):
            if p != 6:
                continue
            for m in range(b + 1):
                a = c * points(MODELS[5][2], b - m)
                z = q, m
                if z == (6, 3):
                    row[()] += a * other
                elif z in known:
                    row[()] += a * known[z]
                else:
                    row[(z,)] += a
    return {z: w for z, w in row.items() if w}


def subtract(a, b):
    return combine(a, {z: -w for z, w in b.items()})


def repair(src, out, A, h, sec, rules, before):
    # First correct the earlier shared equations. These deltas are evaluated
    # in the coordinate system used by read_boundary.inputs.
    B = numbers(rules)
    after = B[6, 3]
    prior = {key(t): t for t in read(src / "boundary_polar.csv")}
    delta = {}
    for u, i, E, L, why in tests(5):
        if not E:
            continue
        m = change(*u[:2], i, E, B, before, after)
        if m:
            assert prior[u]["status"] in ("numeric", "polynomial")
            delta[u] = m
    old_rules = extend(5, A | {(6, 3): before}, h)
    old_B = numbers(old_rules)
    full = dict(delta)
    # The high term also contains hyperplane subtractions. Check it again,
    # including possible induced corrections to larger curve degrees.
    for u, i, E, L, why in sec:
        if not E:
            continue
        r, d, _ = u
        p, q, a = dual(5, r, d, i, E, B, rules)
        s, t, b = dual(5, r, d, i, E, old_B, old_rules)
        assert subtract(a, b) == combine(subtract(p, s), subtract(q, t))
        if u in delta:
            assert delta[u] == subtract(a, b), u
        if a != b:
            full[u] = subtract(a, b)
    rows = []
    for u, poly in sorted(full.items()):
        for mon, coef in sorted(poly.items()):
            assert len(mon) <= 1
            rows.append(
                (
                    "X5",
                    *u,
                    prior[u]["q_power"],
                    "earlier" if u in delta else "both",
                    curve(*mon[0]) if mon else "",
                    coef,
                )
            )
    write(out / "dual_six_delta.csv", "X r d j q_power equation curve difference", rows)
    return delta, full


def audit(out, full):
    rows = []
    for t in read(out / "dual_polar.csv"):
        u = key(t)
        if u not in full or not t["Omega"]:
            continue
        assert full[u].keys() == {()}
        diff = full[u][()]
        rows.append(("X5", *u, t["q_power"], int(t["Omega"]) - diff, t["Omega"], diff))
    write(
        out / "dual_six_revisions.csv",
        "X r d j q_power previous Omega difference",
        rows,
    )
    print(
        "X5 contact corrections",
        len(full),
        "equations",
        len(rows),
        "numerical",
        flush=True,
    )


def compare(k, out):
    ordinary = read(out / "dual_polar.csv")
    gv = read(out / "dual_gv_polar.csv")
    counts = {r: Counter() for r in range(1, 11)}
    for x, y in zip(ordinary, gv, strict=True):
        assert key(x) == key(y)
        c = counts[int(x["r"])]
        if x["Omega"]:
            assert x["Omega"] == y["Omega"] and x["bar_Omega"] == y["bar_Omega"], (x, y)
            c["overlap"] += 1
            c["nonzero"] += int(x["Omega"] != "0")
        elif y["Omega"]:
            c["more"] += 1
        else:
            c["open"] += 1
    write(
        out / "dual_gv_compare.csv",
        "X r common common_nonzero differences additional open",
        [
            (name(k), r, c["overlap"], c["nonzero"], 0, c["more"], c["open"])
            for r, c in counts.items()
        ],
    )
