"""Compare the degree-7k equations and both matrix choices coefficient by coefficient."""

import argparse
from collections import Counter
from math import comb
from pathlib import Path

from common import key, name, read, write
from cubic_check import polys
from dual_poly import expand
from incidence import sign
from lift import m
from restricted import folder
from shared import curve


def direct(k, src):
    n, i = 7 * k, 10 * k
    s, t = m(k, 1), m(k, 2)
    nets = comb(s, 2) + 7 * comb(s, 3) + 12 * comb(s, 4) + comb(s, 2) * (s - 2)
    linear = sign(k) * s * (s + 3 * k) * nets
    compact = sign(3 * t) * comb(s, 3) * (3 * t - s)
    quad = sign(k) * comb(s, 2) * t * (t + k)
    assert (n, i) == (7 * k, 10 * k)
    weights = read(src / "mixed_cubic_weights.csv")
    tie = [z for z in weights if int(z["x"]) == k]
    assert len(tie) == 1 and comb(s, 2) * int(tie[0]["coefficient"]) == quad
    assert int(tie[0]["onset"]) == i and int(tie[0]["width"]) == t + k
    for suffix in ("", "_gv"):
        (row,) = read(src / f"mixed_cubic{suffix}.csv")
        assert int(row["net_contribution"]) == linear
        assert int(row["signed_compact"]) == compact
        assert sum(
            int(row[x]) for x in ("plane_constant", "quadric", "nested")
        ) + linear == int(row["proper_constant"])
        assert int(row["proper_constant"]) + compact == int(row["restored_constant"])
    return compact


def run(k, before, after, dest):
    model = name(k)
    src = folder(model)
    out = dest / model if dest else src
    out.mkdir(exist_ok=True, parents=True)
    minus = before / model
    plus = after / model if after else src
    matrix = direct(k, src)
    records = []
    slopes = []
    for gv in (False, True):
        tag = "combined_gv" if gv else "combined"
        old, new = (
            {key(t): t for t in read(p / f"{tag}_polar.csv")} for p in (minus, plus)
        )
        assert list(old) == list(new)
        change = {z for z, t in new.items() if t["source"] == "mixed_cubic"}
        L = polys(src, minus, gv, change)
        R = polys(src, plus, gv, change)
        f = curve(7 * k, 10 * k)
        label = "mixed_cubic_gv" if gv else "mixed_cubic"
        rule = {
            t["factor"] or None: int(t["coefficient"])
            for t in read(src / f"{label}_terms.csv")
        }
        if gv and k != 5:
            assert not rule and not change
        if not change:
            assert old == new
            continue
        assert rule
        proper = rule.copy()
        proper[None] -= matrix
        for z, t in new.items():
            if z not in change:
                assert t == old[z]
                continue
            a = old[z]
            assert a["status"] == "polynomial" and not a["Omega"]
            assert all(
                a[k0] == t[k0] for k0 in ("parameter", "q_power", "loss", "multicover")
            )
            base = expand(L[z], {f: rule})
            other = expand(L[z], {f: proper})
            # At most one factor of degree 7k occurs in any changed term.
            assert all(mon.count(f) <= 1 for mon in L[z])
            slope = Counter()
            for mon, c in L[z].items():
                if f in mon:
                    slope[tuple(v for v in mon if v != f)] += c
            assert slope and all(len(mon) <= 1 for mon in slope)
            for mon in sorted(base.keys() | other.keys() | slope.keys()):
                diff = base.get(mon, 0) - other.get(mon, 0)
                assert diff == matrix * slope[mon]
                if diff:
                    slopes.append(
                        (
                            model,
                            *z,
                            "GV" if gv else "geometry",
                            mon[0] if mon else "",
                            slope[mon],
                            diff,
                        )
                    )
            if gv:
                assert set(slope) == {()}
            delta = matrix * slope[()]
            if t["Omega"]:
                assert gv and t["status"] == "numeric" and not R[z]
                assert base == {(): int(t["Omega"])}
                status = "added"
            else:
                assert t["status"] == "polynomial" and base == dict(R[z])
                status = "polynomial"
            records.append(
                (
                    model,
                    *z,
                    t["q_power"],
                    "GV" if gv else "geometry",
                    status,
                    a["source"],
                    delta // matrix,
                    other.get((), 0),
                    delta,
                    base.get((), 0),
                    t["Omega"],
                )
            )
    print(model, Counter((t[5], t[6], t[1]) for t in records), flush=True)
    write(
        out / "mixed_cubic_sensitivity.csv",
        "X r d j branch factor derivative restored_minus_proper",
        slopes,
    )
    write(
        out / "mixed_cubic_changes.csv",
        "X r d j q_power branch outcome old_source slope_constant proper_constant constant_change restored_constant Omega",
        records,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--before", type=Path, required=True)
    p.add_argument("--after", type=Path)
    p.add_argument("--dest", type=Path)
    a = p.parse_args()
    for k in (2, 3, 5):
        run(k, a.before, a.after, a.dest)
