"""Combine the optional geometric branch, retaining provenance and all unknowns."""

import argparse
from collections import Counter
from pathlib import Path

from common import F, covers, key, lead, name, polar, read, write
from read_six import locate


def indexed(src, stem):
    rows = read(src / (stem + ".csv"))
    out = {key(t): t for t in rows}
    assert len(out) == len(rows)
    return out


def build(k, dest=None):
    model = name(k)
    src = locate(model)
    main = indexed(src, "polar")
    branch = indexed(src, "restricted_polar")
    lifted = indexed(src, "lift_equations")
    sextic = indexed(src, "sextic_six") if k == 3 else {}
    audit = (
        {
            u: t
            for u, t in indexed(src, "support_sign_audit").items()
            if int(t["difference"])
        }
        if k == 5
        else {}
    )
    counts = {int(t["r"]): t for t in read(src / "lift_summary.csv")}
    expected = {(r, d, j) for r in range(1, 11) for d, j in polar(k, r)}
    assert main.keys() == branch.keys() == expected
    assert (lifted.keys() | sextic.keys() | audit.keys()) <= expected
    assert len(audit) == (9 if k == 5 else 0)
    assert not ({u for u, q in lifted.items() if q["Omega"]} & sextic.keys())
    resolved = {}
    rows = []
    summary = []
    cumulative = 0
    for r in range(1, 11):
        total = Counter()
        for d, j in polar(k, r):
            u = r, d, j
            b = branch[u]
            a = main[u]
            power = lead(k, r, d) + j
            assert power == F(a["q_power"]) == F(b["q_power"]) < 0
            q = b
            layer = "open"
            if a["Omega"]:
                assert b["Omega"] == a["Omega"]
                layer = "main"
            elif b["Omega"]:
                layer = "restricted"
            elif u in lifted and lifted[u]["Omega"]:
                layer = "lift"
                q = lifted[u]
            elif u in sextic:
                layer = "sextic_six"
                q = sextic[u]
            assert F(q["q_power"]) == power
            omega = q["Omega"]
            assert bool(omega) == (layer != "open")
            total[layer] += 1
            terms = list(covers(k, *u))
            cover = ""
            if all(v in resolved for v, n in terms):
                cover = sum((F(resolved[v], n * n) for v, n in terms), F(0))
                if b["multicover"] == "":
                    total["extra_covers"] += 1
            if b["multicover"] != "":
                assert cover == F(b["multicover"]), u
            if omega:
                resolved[u] = int(omega)
                assert cover == F(q["multicover"])
                assert F(q["bar_Omega"]) == int(omega) + cover
                total["zero" if int(omega) == 0 else "nonzero"] += 1
            else:
                assert q["bar_Omega"] == ""
            if u in audit:
                assert audit[u]["stored_Omega"] == omega
                total["review"] += 1
            rows.append(
                [
                    model,
                    *u,
                    a["mu"],
                    power,
                    a["status"],
                    b["status"],
                    b["source"],
                    int(u in lifted),
                    layer,
                    omega,
                    cover,
                    q["bar_Omega"],
                    audit[u]["fibre_Omega"] if u in audit else "",
                ]
            )
        numeric = total["zero"] + total["nonzero"]
        t = counts[r]
        assert numeric == int(t["numeric"]) + total["sextic_six"]
        assert numeric + total["open"] == int(t["polar"]) == len(polar(k, r))
        # The five new degree-six rows share one curve factor.
        remaining = int(t["remaining"]) - int(k == 3 and r in (3, 6))
        cumulative += remaining
        assert cumulative == int(t["cumulative"]) - int(k == 3 and r >= 3) - int(
            k == 3 and r >= 6
        )
        summary.append(
            [
                model,
                r,
                len(polar(k, r)),
                total["main"],
                total["restricted"],
                total["lift"],
                total["sextic_six"],
                numeric,
                total["nonzero"],
                total["zero"],
                total["open"],
                total["review"],
                total["extra_covers"],
                remaining,
                cumulative,
            ]
        )
    print(
        model,
        len(rows),
        "poles,",
        len(resolved),
        "numeric,",
        sum(bool(v) for v in resolved.values()),
        "nonzero,",
        cumulative,
        "inputs,",
        sum(t[-3] for t in summary),
        "new covers",
    )
    if dest:
        write(
            dest / "combined_polar.csv",
            "X r d j mu q_power main_status restricted_status restricted_source lift_equation numeric_layer Omega multicover bar_Omega review_fibre_Omega",
            rows,
        )
        write(
            dest / "combined_counts.csv",
            "X r polar main restricted_added lift_added sextic_six_added numeric nonzero zero unresolved sign_review additional_covers new_inputs cumulative_inputs",
            summary,
        )
    return rows, summary


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--output", type=Path, help="Optional parent directory for X5, X6, X8"
    )
    args = p.parse_args()
    for k in (5, 3, 2):
        build(k, args.output / name(k) if args.output else None)
