"""Specialize the fixed-polarization incidence formula using raw GV coefficients.

The separate gv_* outputs use the signed GV factor at each tested position,
including disagreements. Original numerical tables are kept unchanged.
"""

import argparse
from collections import Counter
from pathlib import Path

from common import ROOT, F, covers, key, name, read, write
from gv_series import inputs, product, recurse
from incidence import MODELS, P, evaluate, points, sign, support
from read_boundary import coordinates, cover_value
from read_boundary import inputs as literal
from restricted import folder
from surface_flags import factors
from surface_test import tests


def expand_curves(k, src, root, out):
    label = name(k)
    before = factors(k)
    new = {}
    for v in read(src / "hyperplane_factors.csv"):
        if v["status"] == "new":
            new[int(v["degree"]), int(v["loss"])] = int(v["B"])
    assert not new.keys() & before.keys()
    old = before | new
    degree = 5 * k - 1
    depth = 128
    raw, counts, omitted = inputs(k, root, degree)
    B, full, inferred = recurse(k, raw, old, degree, depth)
    assert B == product(k, full, degree, depth)
    assert all((d, P(k, d) + 1 - g) in old for d, g in inferred)
    used = {
        tuple(map(int, z.split("_")[1:]))
        for z in coordinates(src)
        if z.startswith("b_")
    }
    assert used <= B.keys() and not used & old.keys()
    table = []
    changes = {}
    for u, v in sorted(B.items()):
        d, i = u
        if not d:
            continue
        known = old.get(u, "")
        if (d, P(k, d) + 1 - i) in inferred:
            status = "geometry_input"
            assert known == v
        elif known == "":
            status = "shared_input" if u in used else "series"
        elif known == v:
            status = "match"
        else:
            status = "review"
            changes[u] = v - known
        table.append((label, d, i, i - P(k, d), v, known, status))
    write(out / "gv_factors.csv", "X degree loss exponent B fixed_B status", table)
    audit = []
    for d in range(1, degree + 1):
        top = P(k, d) + 1
        need = [top - g for a, g in inferred if a == d]
        tags = [counts[d, z] for z in ["periods", "integration", "CYCLOPS", "bound"]]
        assert sum(tags) + len(need) == top + 1
        audit.append(
            (
                label,
                d,
                top,
                *tags,
                omitted[d],
                len(need),
                " ".join(map(str, sorted(need))),
            )
        )
    write(
        out / "gv_sources.csv",
        "X degree genus_cap periods integration CYCLOPS bound wall_skipped inferred geometry_losses",
        audit,
    )
    print(
        label,
        len(raw),
        "raw GV",
        len(inferred),
        "geometric inputs",
        Counter(v[-1] for v in table),
        flush=True,
    )
    return B, old, changes


def test_changes(k, entry, diff):
    _, i, parts = entry
    # Identify all disputed factors that can enter this convolution.
    return {
        z
        for z in diff
        if any(z[0] in (x, y) and z[1] <= i - f for _, x, y, f, _ in parts)
    }


def build(k, root, out):
    src = folder(name(k))
    out.mkdir(exist_ok=True, parents=True)
    B, old, diff = expand_curves(k, src, root, out)
    historical = B | old
    table = {key(t): t for t in read(src / "boundary_polar.csv")}
    status = {u: t["status"] for u, t in table.items()}
    sign_audit = (
        {
            key(v): int(v["difference"])
            for v in read(src / "support_sign_audit.csv")
            if int(v["difference"])
        }
        if k == 5
        else {}
    )
    direct = {}
    records = []
    discrepancies = []
    additions = Counter()
    revised = Counter()
    alternate = {}
    # Fully independent re-evaluation of the direct rows includes the older
    # numerical entries. Only the new and changed contributions need storing.
    for u, i, entries, cert, reason in tests(k):
        if not entries:
            continue
        r, d, _ = u
        row = table[u]
        previous = row["Omega"]
        known = evaluate(k, r, d, i, entries, historical)[0]
        result, parts = evaluate(k, r, d, i, entries, B)
        if previous:
            assert known == F(row["bar_Omega"])
        if previous and known == result:
            continue
        assert row["status"] in ("numeric", "polynomial")
        assert row["multicover"] == "0" and all(
            table[z]["Omega"] == "0" for z, n in covers(k, *u)
        )
        if previous:
            revised[r] += 1
        else:
            additions[r] += 1
        if known != result:
            changed = test_changes(k, (u, i, entries), diff)
            assert changed
            scope = "existing" if previous else "new"
            discrepancies.append(
                (
                    name(k),
                    *u,
                    row["q_power"],
                    scope,
                    known,
                    result,
                    result - known,
                    " ".join(f"b_{z}_{v}" for z, v in sorted(changed)),
                )
            )
            if not row["parameter"]:
                direct[u] = result - known
        alternate[u] = known
        row.update(
            status="numeric",
            source="gv_revision" if previous else "gv_curve",
            Omega=str(result),
            bar_Omega=str(result),
        )
        for x, y, f, allow, w, part in parts:
            assert w == support(k, r, d) - i - r * x and allow == i - f
            # Check the point convolution in a second multiplication order.
            value = sum(
                points(MODELS[k][2], a)
                * sum(B[x, b] * B[y, allow - a - b] for b in range(allow - a + 1))
                for a in range(allow + 1)
            )
            assert part == sign(w + allow - 1) * w * value
            records.append((name(k), *u, i, x, y, f, allow, w, part))
    assert direct == sign_audit
    integers = {u: int(t["Omega"]) for u, t in table.items() if t["Omega"]}
    for u, t in table.items():
        corrected = cover_value(k, u, integers)
        if t["status"] == "numeric":
            assert corrected == t["multicover"]
        t["multicover"] = corrected
    assert set(alternate) >= {u for u, z in status.items() if z == "polynomial"}
    assert all(t["status"] != "polynomial" for t in table.values())
    for t in read(src / "boundary_witness.csv"):
        assert t["parameter"] in {
            v["parameter"] for v in table.values() if v["status"] == "input"
        }
    coords = [t for t in read(src / "boundary_coordinates.csv") if t["kind"] == "index"]
    inputs = {v["coordinate"] for v in coords}
    assert inputs == {v["parameter"] for v in table.values() if v["status"] == "input"}
    # Retaining disputed curve inputs must recover the old expansion exactly.
    for trial in (1, 2):
        test = {
            z: (j * 29 + trial * 7 * j * j) % 101 - 50
            for j, z in enumerate(sorted(inputs))
        }
        for z in coordinates(src):
            if z.startswith("b_"):
                test[z] = B[tuple(map(int, z.split("_")[1:]))]
        base = literal(src, test)
        for u, t in table.items():
            z = t["parameter"]
            if z:
                expected = (
                    test[z] if t["status"] == "input" else alternate.get(u, t["Omega"])
                )
                assert base[z] == int(expected), (z, base[z], expected)

    def store(label, header, rows):
        write(out / f"gv_{label}.csv", header, rows)

    store(
        "polar", list(next(iter(table.values()))), (v.values() for v in table.values())
    )
    store("coordinates", list(coords[0]), (t.values() for t in coords))
    store("pieces", "X r d j loss x y cost allowance width contribution", records)
    if diff:
        store(
            "differences",
            "X r d j q_power scope retained_inputs_Omega gv_Omega difference factors_in_range",
            discrepancies,
        )
    summary = []
    total = 0
    for r in range(1, 11):
        rows = [v for u, v in table.items() if u[0] == r]
        c = Counter(t["status"] for t in rows)
        total += c["input"]
        nn = sum(int(t["Omega"]) != 0 for t in rows if t["status"] == "numeric")
        assert len(rows) == c["input"] + c["dependent"] + c["numeric"]
        assert all(
            F(t["bar_Omega"]) == F(t["multicover"]) + int(t["Omega"])
            for t in rows
            if t["status"] == "numeric"
        )
        summary.append(
            (
                name(k),
                r,
                len(rows),
                c["numeric"] - additions[r],
                additions[r],
                revised[r],
                c["numeric"],
                nn,
                c["dependent"],
                c["input"],
                total,
            )
        )
    store(
        "summary",
        "X r polar before_GV added changed numeric nonzero dependent remaining cumulative",
        summary,
    )
    print(
        name(k),
        sum(additions.values()),
        "new",
        sum(revised.values()),
        "changed",
        len(inputs),
        "independent",
        flush=True,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--dest", required=True, type=Path)
    p.add_argument("--root", type=Path, default=ROOT.parents[2] / "data" / "GV&PT")
    p.add_argument("--k", type=int, nargs="+", choices=(5, 3, 2), default=[5, 3, 2])
    args = p.parse_args()
    for k in args.k:
        build(k, args.root, args.dest / name(k))
