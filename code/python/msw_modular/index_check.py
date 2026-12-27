"""Verify added numerical MSW inputs, multicover changes and rank-three specializations."""

import argparse
from collections import Counter
from pathlib import Path

# isort: off
from common import F, name, key, covers, read, write
from restricted import folder
from neutral_frames import factors
from prefix_check import review
from equal_cubic import form
from geometry import MODELS, points


def prefix(src):
    review(src, "six_prefix")
    P = read(src / "six_prefix_profiles.csv")
    assert len(P) == 45 and sum(t["reason"] == "opposite" for t in P) == 27
    B = factors(5, src, False)
    for r in read(src / "six_prefix_checks.csv"):
        i = int(r["loss"])
        assert int(r["B9"]) == B[9, i]
        simple = -(22 - i) * sum(
            B[6, a] * points(MODELS[5][2], i - a) for a in range(i + 1)
        )
        assert simple == int(r["ordinary_0"])
        move = -(19 - i) * B[1, 0] * B[7, 0] if i == 3 else 0
        assert move == int(r["move"])
        for h in "01":
            assert int(r["ordinary_" + h]) == simple + int(h) * move
            assert int(r["opposite_" + h]) == (19 - i) * (
                B[9, i] - int(r["flags_" + h])
            )
            assert int(r["Omega"]) == int(r["ordinary_" + h]) + int(r["opposite_" + h])
    (t,) = read(src / "six_prefix.csv")
    assert int(r["Omega"]) == int(t["Omega"]) and key(t) == (3, 6, 8)


def changes(k, src, stem, old, new, out, forms=False):
    X = name(k)
    rows = []
    for mode in ("combined", "combined_gv"):
        p = mode + "_polar.csv"
        A = {key(r): r for r in read(old / p)}
        B = {key(r): r for r in read(new / p)}
        T = {key(r): r for r in read(src / (stem + ".csv"))}
        assert list(A) == list(B)
        subs = {}
        for z, b in B.items():
            a = A[z]
            if z in T:
                t = T[z]
                assert (
                    a["status"] == "input"
                    and b["status"] == "numeric"
                    and b["source"] == stem
                )
                assert t["parameter"] == a["parameter"] == b["parameter"]
                assert t["Omega"] == b["Omega"] and b["q_power"] == t["q_power"]
                assert F(b["bar_Omega"]) == int(t["Omega"]) + F(b["multicover"])
                subs[b["parameter"]] = int(t["Omega"])
                label = "index"
            elif a != b:
                assert a == b | {"multicover": ""}
                divisors = list(covers(k, *z))
                assert any(v in T for v, n in divisors)
                assert F(b["multicover"]) == sum(
                    F(int(B[v]["Omega"]), n * n) for v, n in divisors
                )
                label = "multicover"
            else:
                continue
            rows.append((X, *z, b["q_power"], mode, label, b["Omega"], b["multicover"]))
        assert len(subs) == len(T)
        if forms:
            predicted = Counter()
            for (role, eta, u, *key_), value in form(old, mode).items():
                if u in subs:
                    value *= subs[u]
                    u = "constant"
                predicted[role, eta, u, *key_] += value
            new_form = form(new, mode)
            assert {v: c for v, c in predicted.items() if c} == new_form
            print(X, mode, "all", len(new_form), "exact terms match")
    print(X, stem, Counter((r[5], r[6]) for r in rows))
    write(
        out / (stem + "_changes.csv"),
        "X r d j q_power branch outcome Omega multicover",
        rows,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("step", choices=("six_prefix",))
    p.add_argument("--before", required=True, type=Path)
    p.add_argument("--after", type=Path)
    p.add_argument("--dest", type=Path)
    p.add_argument(
        "--forms",
        action="store_true",
        help="Require the two old and new rank-three expressions next to the corresponding tables",
    )
    a = p.parse_args()
    k = 5
    X = name(k)
    src = folder(X)
    prefix(src)
    out = src if a.dest is None else a.dest / X
    out.mkdir(parents=True, exist_ok=True)
    changes(
        k,
        src,
        a.step,
        a.before / X,
        src if a.after is None else a.after / X,
        out,
        a.forms,
    )
