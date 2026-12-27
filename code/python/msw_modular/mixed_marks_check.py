"""Trace a marked cubic calculation through the complete polar systems."""

import argparse
from collections import Counter, defaultdict
from pathlib import Path

from combined import GEOMETRY_STEPS, additional_geometry, height_rules
from common import key, name, read, write
from cubic_check import polys
from dual_poly import expand
from restricted import folder
from shared import curve


def reductions(k, src, gv, step):
    if gv and k != 5:
        return {}
    suffix = "_gv" if gv else ""
    raw = defaultdict(dict)
    for t in read(src / (step + suffix + "_terms.csv")):
        z = curve(int(t["degree"]), int(t["loss"]))
        a = t["factor"] or None
        assert a not in raw[z]
        raw[z][a] = int(t["coefficient"])
    if step == "mixed_marks":
        assert set(raw) == {
            curve(7 * k, 10 * k + i) for i in range(1, 2 if k == 2 else 3)
        }
    elif step == "linked_boundary":
        assert set(raw) == (
            {curve(18, 37)} if k == 2 else {curve(26, 51), curve(27, 55)}
        )
    else:
        assert step == "linked_mark" and set(raw) == {curve(8 * k, 14 * k + 1)}
    if gv:
        return raw
    base = height_rules(
        src,
        k == 5,
        k == 5,
        False,
        residual=True,
        neutral=k == 5,
        cuts=True,
        cap=True,
        mixed=True,
        growth=k != 2,
        linked=True,
        pencils=True,
    )
    order = GEOMETRY_STEPS[: GEOMETRY_STEPS.index(step)]
    resolved, _ = additional_geometry(src, base, order, name(k))
    rules = {}
    for z, row in raw.items():
        H = Counter()
        for p, v in row.items():
            for b, c in resolved.get(p, {p: 1}).items():
                H[b] += v * c
        rules[z] = {b: v for b, v in H.items() if v}
    return rules


def verify(k, src, old, new, gv, changed, sens, terms, step):
    X = name(k)
    tag = "combined_gv" if gv else "combined"
    label = "GV" if gv else "geometry"
    a, b = [{key(t): t for t in read(p / (tag + "_polar.csv"))} for p in (old, new)]
    assert a.keys() == b.keys()
    rules = reductions(k, src, gv, step)
    for z, row in sorted(rules.items()):
        for v, c in sorted(row.items(), key=lambda t: t[0] or ""):
            terms.append((X, label, z, v or "", c))
    selected = {u for u, t in a.items() if t["status"] == "polynomial"}
    L, R = [polys(src, p, gv, selected) for p in (old, new)]
    assert set(L) == selected
    for u, t in b.items():
        if u not in selected:
            assert t == a[u]
            continue
        before = {m: c for m, c in L[u].items() if c}
        active = {v for m in before for v in m if v in rules}
        if not active:
            assert t == a[u] and before == dict(R[u]), (u, t)
            continue
        assert t["source"] == step
        assert u[0] >= 8 and all(
            t[f] == a[u][f]
            for f in ("q_power", "parameter", "multicover", "mu", "loss")
        )
        E = expand(before, rules)
        assert all(sum(v in rules for v in m) <= 1 for m in before)
        for p in sorted(active):
            for m, c in sorted(before.items()):
                if p in m:
                    other = tuple(v for v in m if v != p)
                    sens.append((X, *u, label, p, other[0] if other else "", c))
        if t["Omega"]:
            assert t["status"] == "numeric" and not R[u] and set(E) <= {()}
            assert int(t["Omega"]) == E.get((), 0)
            status = "added"
        else:
            assert t["status"] == "polynomial" and E == dict(R[u]), u
            status = "polynomial"
        changed.append(
            (
                X,
                *u,
                t["q_power"],
                label,
                status,
                a[u]["source"],
                " ".join(sorted(active)),
                t["Omega"],
            )
        )


def run(k, before, after, dest, step="mixed_marks"):
    X = name(k)
    src = folder(X)
    out = dest / X if dest else src
    out.mkdir(parents=True, exist_ok=True)
    records, sens, terms = [], [], []
    for gv in [False, True]:
        verify(
            k,
            src,
            before / X,
            after / X if after else src,
            gv,
            records,
            sens,
            terms,
            step,
        )
    print(X, Counter((t[5], t[6], t[1]) for t in records), flush=True)
    write(
        out / f"{step}_changes.csv",
        "X r d j q_power branch outcome old_source curves Omega",
        records,
    )
    write(
        out / f"{step}_sensitivity.csv",
        "X r d j branch curve multiplier_variable coefficient",
        sens,
    )
    write(out / f"{step}_reduced.csv", "X branch curve factor coefficient", terms)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--before", type=Path, required=True)
    p.add_argument("--after", type=Path)
    p.add_argument("--dest", type=Path)
    p.add_argument(
        "--step",
        choices=("mixed_marks", "linked_mark", "linked_boundary"),
        default="mixed_marks",
    )
    a = p.parse_args()
    for k in [2, 3] if a.step == "linked_boundary" else [2, 3, 5]:
        run(k, a.before, a.after, a.dest, a.step)
