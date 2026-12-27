"""Confirm the effect of the extra cubic equations on each polar polynomial."""

import argparse
import csv
from collections import Counter, defaultdict
from pathlib import Path

from combined import height_rules
from common import key, name, read, write
from dual_poly import expand
from restricted import folder


def polys(src, b, gv, selected):
    model = "combined_gv" if gv else "combined"
    out = defaultdict(Counter)

    def append(path, keys):
        with path.open(encoding="utf-8-sig", newline="") as f:
            for t in csv.DictReader(f):
                u = key(t)
                if u in keys:
                    mon = tuple(sorted(a for a in (t["left"], t["right"]) if a))
                    out[u][mon] += int(t["coefficient"])

    if not gv:
        omit = {key(t) for t in read(b / "combined_replaced.csv")}
        append(src / "dual_terms.csv", selected - omit)
    append(b / (model + "_extra_terms.csv"), selected)
    return out


def run(k, before, after, dest):
    model = name(k)
    src = folder(model)
    out = dest / model if dest else src
    before = before / model
    after = after / model if after else src
    rows = []
    for gv in (False, True):
        tag = "combined_gv" if gv else "combined"
        a = {key(t): t for t in read(before / (tag + "_polar.csv"))}
        b = {key(t): t for t in read(after / (tag + "_polar.csv"))}
        assert a.keys() == b.keys()
        changed = {u for u, t in b.items() if t["source"] == "cubic_cap"}
        old = polys(src, before, gv, changed)
        new = polys(src, after, gv, changed)
        rules = height_rules(src, False, False, gv, cap=True)
        for z, t in b.items():
            if z not in changed:
                assert t == a[z]
                continue
            assert (
                t["q_power"] == a[z]["q_power"] and t["parameter"] == a[z]["parameter"]
            )
            assert a[z]["status"] == "polynomial"
            expected = expand(old[z], rules)
            if t["Omega"]:
                assert t["status"] == "numeric" and not new[z]
                assert not set(expected) - {()}
                assert expected.get((), 0) == int(t["Omega"])
                outcome = "added"
            else:
                assert t["status"] == "polynomial"
                assert expected == dict(new[z])
                outcome = "polynomial"
            rows.append(
                (
                    model,
                    *z,
                    t["q_power"],
                    "GV" if gv else "geometry",
                    outcome,
                    a[z]["source"],
                    t["Omega"],
                )
            )
    print(model, Counter((t[5], t[6]) for t in rows), flush=True)
    write(
        out / "cubic_cap_changes.csv",
        "X r d j q_power branch outcome old_source Omega",
        rows,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--before", required=True, type=Path)
    p.add_argument("--after", type=Path)
    p.add_argument("--dest", type=Path)
    args = p.parse_args()
    for k in [2, 3, 5]:
        run(k, args.before, args.after, args.dest)
