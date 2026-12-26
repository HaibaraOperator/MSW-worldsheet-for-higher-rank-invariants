"""Extend the fixed-polarization calculation through rank ten. See BOUNDARY.md."""

import argparse
from collections import Counter
from math import floor
from pathlib import Path

from common import F, covers, key, lead, name, read, write
from incidence import evaluate, sign, start, support
from lift import lift, schema
from minimal_surface import genus_checks
from read_boundary import coordinates, inputs
from restricted import folder
from sextic_six import apply as sextic_apply
from sextic_six import inputs as sextic_inputs
from shared import curve, terms
from surface_flags import compute
from surface_test import tests


def changes(k, src, B):
    """Track the earlier support-fibre sign review without silently switching convention."""
    diff = {}
    direct = {}
    if k == 5:
        for t in read(src / "support_sign_audit.csv"):
            if not int(t["difference"]):
                continue
            v = int(t["d"]), int(t["loss"])
            delta = -2 * int(t["intrinsic"])
            assert diff.setdefault(v, delta) == delta
            direct[key(t)] = int(t["difference"])
        assert len(diff) == 2 and len(direct) == 9
    return B | {u: B[u] + x for u, x in diff.items()}, direct


def rows(k, src, B, added, raw):
    """Condense each incidence to the list of full signatures and its first failed test."""
    model = name(k)
    alternate, audit = changes(k, src, B)
    pivots = {}
    first_use = {}
    families = {}
    pairs = []
    ranges = []
    signs = []
    checked = Counter()
    needed = set()
    counts = Counter()
    for u, i, entries, cert, reason in tests(k):
        r, d, j = u
        if not entries:
            ranges.append(
                (
                    model,
                    r,
                    d,
                    j - i,
                    j - 1,
                    i,
                    j,
                    reason,
                    *(
                        counts[z]
                        for z in ("full", "twist", "divide", "kernel", "proper")
                    ),
                )
            )
            counts.clear()
            continue
        counts.update(v[0] for v in cert)
        base = raw[u]
        if base["Omega"]:
            val = evaluate(k, r, d, i, entries, B)
            assert val and val[0] == F(base["bar_Omega"]), (u, val, base)
            checked[r] += 1
        else:
            assert base["main_status"] == "free" and base["multicover"] == "0", u
            assert all(raw[z]["Omega"] == "0" for z, n in covers(k, *u))
        if base["Omega"] and k != 5:
            continue
        if base["Omega"] and not any(
            y in (13, 17) or x in (13, 17) for _, x, y, *_ in entries
        ):
            continue
        row = terms(k, r, d, i, entries, B)
        if k == 5:
            other = terms(k, r, d, i, entries, alternate)
            for mon in sorted(row.keys() | other.keys()):
                delta = other.get(mon, 0) - row.get(mon, 0)
                if delta:
                    if u in audit:
                        assert delta == audit[u] and not mon
                    signs.append(
                        (
                            model,
                            *u,
                            *[curve(*z) for z in mon],
                            *([""] * (2 - len(mon))),
                            delta,
                            "direct" if u in audit else "propagated",
                        )
                    )
        if base["Omega"]:
            continue
        active = {z for m0 in row for z in m0}
        for z in active:
            first_use.setdefault(z, u)
        if (d, i) not in B:
            diagonal = sign(support(k, r, d) - 1) * (support(k, r, d) - i)
            assert row[((d, i),)] == diagonal and diagonal
            assert all(b < i for t in row if t != ((d, i),) for a, b in t)
            pivots.setdefault((d, i), (u, diagonal))
        needed_here = set()
        for _, x, y, f, _ in entries:
            pairs.append((model, *u, i, x, y, f, support(k, r, d) - i - r * x))
            needed_here.update((z, v) for z in (x, y) for v in range(i - f + 1))
        needed.update(needed_here)
        origin = "fixed_incidence"
        if needed_here.intersection(added):
            origin = "hyperplane"
        families[u] = (origin, None if active else row.get((), 0), needed_here)
    assert first_use.keys() == pivots.keys(), first_use.keys() - pivots.keys()
    for z, u in first_use.items():
        assert pivots[z][0][0] <= u[0]
    keys = {t[1:4] for t in signs}
    for u, delta in audit.items():
        if u not in keys:
            signs.append((model, *u, "", "", delta, "direct"))
    return families, pivots, pairs, ranges, sorted(signs), checked, needed


def check_values(k, src, out, prefix, old, known, added):
    """Expand two signed integer assignments and compare with the prior modular family."""
    previous = sextic_apply if k == 3 else lift
    current = coordinates(out, 10, prefix)
    for trial in (1, 2):
        values = {
            z: (7 * j * j + trial * 19 * j + 5 + trial) % 79 - 39
            for j, z in enumerate(sorted(current))
        }
        expanded = inputs(out, values, 10, prefix)
        expected = {
            z: values[z]
            if z in values
            else expanded[z]
            if z.startswith("u_")
            else known[tuple(map(int, z.split("_")[1:]))]
            for z in old
        }
        assert previous(src, expected) == expanded
        older = old.keys() & current.keys()
        assert all(current[z][0] <= old[z][0] for z in older)
        if trial == 2:
            for r in (1, 2, 3, 4, 6, 8, 9):
                lower = inputs(
                    out,
                    {z: v for z, v in values.items() if current[z][0] <= r},
                    r,
                    prefix,
                )
                assert all(v == expanded[z] for z, v in lower.items())
    pairs = {}
    for t in read(out / f"{prefix}_pairs.csv"):
        pairs.setdefault(key(t), []).append(
            ("full", int(t["x"]), int(t["y"]), int(t["cost"]), 0)
        )
    for t in read(out / f"{prefix}_polar.csv"):
        if t["status"] != "numeric" or key(t) not in pairs:
            continue
        r, d, j = key(t)
        assert evaluate(k, r, d, int(t["loss"]), pairs[r, d, j], known)[0] == int(
            t["Omega"]
        )


def build(k, out, extra=None):
    model = name(k)
    src = folder(model)
    out.mkdir(exist_ok=True, parents=True)
    genus_checks(k)
    old = sextic_inputs(src) if k == 3 else schema(src)
    prefix = "boundary" if extra is None else "gv"
    known, added = compute(k, out if extra is None else None)
    new = {} if extra is None else extra(k, known, out)
    assert not new.keys() & known.keys()
    known.update(new)
    raw = {key(t): t for t in read(src / "combined_polar.csv")}
    if k == 3:
        for t in read(src / "sextic_six.csv"):
            w = raw[key(t)]
            assert w["Omega"] == t["Omega"]
            w.update(
                Omega=t["Omega"],
                bar_Omega=t["bar_Omega"],
                multicover="0",
                numeric_layer="sextic_six",
            )
    classes, pivots, pairs, ranges, signs, checked, needed = rows(
        k, src, known, added, raw
    )
    coeff = []
    coords = []
    summary = []
    tally = {r: Counter() for r in range(1, 11)}
    for t in read(src / "polar.csv"):
        u = key(t)
        r, d, j = u
        v = raw[u]
        p = t["parameter"] if t["status"] == "free" else ""
        loss = j - floor(start(k, r, d))
        cnt = tally[r]
        cnt["total"] += 1
        value, cover, bar = v["Omega"], v["multicover"], v["bar_Omega"]
        if value:
            status = "numeric"
            source = v["numeric_layer"]
            cnt["previous"] += 1
        elif t["status"] == "dependent":
            status = "dependent"
            source = "modularity"
        elif u in classes:
            source, val, used = classes[u]
            if used.intersection(new):
                source = "gv_curve"
            if p in old:
                cnt["new_tests"] += 1
            if val is None:
                status = "polynomial"
            else:
                value = bar = val
                status = "numeric"
                cnt["new"] += 1
        else:
            assert old.get(p) == u, (u, p)
            status = "input"
            source = "unresolved"
            coords.append([model, *u, p, "index", 1])
        cnt[status] += 1
        if status == "numeric":
            assert (
                F(bar) == int(value) + F(cover) and F(v["q_power"]) == lead(k, r, d) + j
            )
            cnt["nonzero"] += int(int(value) != 0)
        coeff.append(
            (
                model,
                *u,
                v["mu"],
                v["q_power"],
                loss,
                status,
                source,
                p,
                value,
                cover,
                bar,
            )
        )
    for z, (u, diag) in pivots.items():
        coords.append([model, *u, curve(*z), "curve", diag])
        tally[u[0]]["curve"] += 1
    coord = {row[4]: tuple(row[1:4]) for row in coords}
    assert len(coords) == len(coord)
    # Prove that each still dependent pivot varies with a surviving same-rank input.
    witness = []
    weights = {key(t): t for t in read(src / "weights.csv")}
    for z in read(src / "restricted_witness.csv"):
        u = key(z)
        col = "w" + z["equation"]
        assert F(weights[u][col]) == 1
        candidates = [
            (-F(weights[q][col]), p)
            for p, q in coord.items()
            if p.startswith("u_")
            and q[0] == u[0]
            and q in weights
            and F(weights[q][col] or 0)
        ]
        w, p = min(candidates, key=lambda a: (abs(a[0]), a[1]))
        witness.append([model, *u, z["equation"], p, w])
    cumulative = 0
    for r, t in tally.items():
        assert t["previous"] + t["new"] == t["numeric"]
        assert t["total"] == sum(
            t[a] for a in ("input", "numeric", "polynomial", "dependent")
        )
        rem = t["input"] + t["curve"]
        before = sum(v[0] == r for v in old.values())
        cumulative += rem
        summary.append(
            [
                model,
                r,
                t["total"],
                t["previous"],
                t["new_tests"],
                t["new"],
                t["numeric"],
                t["nonzero"],
                t["polynomial"],
                t["dependent"],
                t["input"],
                t["curve"],
                before,
                rem,
                cumulative,
                checked[r],
            ]
        )
    assert cumulative == len(coords)

    def put(label, header, rows):
        write(out / f"{prefix}_{label}.csv", header, rows)

    put(
        "summary",
        "X r polar previous new_equations additional numeric nonzero polynomial dependent index_inputs curve_inputs previous_remaining remaining cumulative overlap_checks",
        summary,
    )
    put(
        "polar",
        "X r d j mu q_power loss status source parameter Omega multicover bar_Omega",
        coeff,
    )
    put("coordinates", "X r d j coordinate kind diagonal", sorted(coords))
    put("pairs", "X r d j loss x y cost width", pairs)
    put(
        "sectors",
        "X r d start_j last_j first_unchecked_loss first_unchecked_j reason full twist divide kernel proper",
        ranges,
    )
    put(
        "factors",
        "X degree loss B source",
        (
            (
                model,
                *z,
                known[z],
                "gv_curve" if z in new else "hyperplane" if z in added else "previous",
            )
            for z in sorted(needed & known.keys())
        ),
    )
    put("witness", "X r d j equation parameter delta_Omega", witness)
    if signs:
        put("fibre_delta", "X r d j left right delta_Omega scope", signs)
    check_values(k, src, out, prefix, old, known, added)
    print(
        model,
        prefix,
        len(classes),
        "equations",
        sum(t["new"] for t in tally.values()),
        "new",
        sum(t["numeric"] for t in tally.values()),
        "numeric",
        len(old) - len(coords),
        "eliminated",
        len(coords),
        "remaining",
        len(signs),
        "sign terms",
        flush=True,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--dest", required=True, type=Path)
    p.add_argument("--k", type=int, nargs="+", choices=[5, 3, 2], default=[5, 3, 2])
    args = p.parse_args()
    for k in args.k:
        build(k, args.dest / name(k))
