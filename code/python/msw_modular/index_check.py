"""Verify added MSW inputs, multicover changes and rank-three specializations."""

import argparse
from collections import Counter
from pathlib import Path

# isort: off
from common import F, name, key, covers, read, write
from restricted import folder
from neutral_frames import factors
from prefix_check import review, classify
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


def seven(src):
    review(src, "seven_prefix")
    P = read(src / "seven_prefix_profiles.csv")
    assert len(P) == 69 and sum(t["reason"] == "opposite" for t in P) == 39
    (rec,) = read(src / "seven_prefix_saturated.csv")
    t = P[int(rec["profile"]) - 1]
    assert t["reason"] == "saturated" and rec["direction"] == "dual"
    h = tuple(tuple(map(int, z.split("/"))) for z in t["rank_degree"].split())
    H = tuple((r, -6 * r - d) for r, d in reversed(h))
    assert set(classify(H, 1)) == {(2, 2, 2, 2, 2, 0), (2, 2, 3, 3, 3, 2, 0)}
    assert H[:2] == ((2, -3), (2, -4)) and H[2][1] * 2 < -5 * H[2][0]
    lower = sum(d for r, d in H[:2]) - 2 * (3 + 4 + 5)
    assert (
        lower
        == int(rec["lower_bound"])
        > F(rec["allowed"])
        == 10 * F(sum(d for r, d in H), 15)
    )
    (geom,) = read(src / "seven_prefix.csv")
    (opt,) = read(src / "seven_prefix_gv.csv")
    vals = factors(5, src, True)
    assert (
        int(opt["Omega"]) == int(geom["constant"]) - 17 * vals[7, 3] + 16 * vals[8, 3]
    )
    series = read(src / "seven_prefix_gv_checks.csv")
    for t in series:
        i = int(t["loss"])
        v = sum(vals[7, a] * points(-200, i - a) for a in range(i + 1))
        assert -(20 - i) * v == int(t["ordinary_constant"])
    assert int(series[-1]["constant"]) == int(opt["Omega"])


def changes(k, src, stem, old, new, out, forms=False):
    X = name(k)
    rows = []
    for mode in ("combined", "combined_gv"):
        p = mode + "_polar.csv"
        A = {key(r): r for r in read(old / p)}
        B = {key(r): r for r in read(new / p)}
        suffix = (
            "_gv"
            if mode == "combined_gv" and (src / (stem + "_gv.csv")).exists()
            else ""
        )
        T = {key(r): r for r in read(src / (stem + suffix + ".csv"))}
        assert list(A) == list(B)
        subs = {}
        for z, b in B.items():
            a = A[z]
            if z in T:
                t = T[z]
                assert (
                    a["status"] == "input"
                    and b["status"] == ("numeric" if t["Omega"] else "polynomial")
                    and b["source"] == stem
                )
                assert t["parameter"] == a["parameter"] == b["parameter"]
                assert t["Omega"] == b["Omega"] and b["q_power"] == t["q_power"]
                if t["Omega"]:
                    assert F(b["bar_Omega"]) == int(t["Omega"]) + F(b["multicover"])
                    subs[b["parameter"]] = int(t["Omega"])
                    label = "index"
                else:
                    terms = {
                        q["left"]: int(q["coefficient"])
                        for q in read(new / (mode + "_extra_terms.csv"))
                        if key(q) == z
                    }
                    assert terms == {
                        "": int(t["constant"]),
                        t["curve"]: int(t["multiplier"]),
                        t["curve_2"]: int(t["multiplier_2"]),
                    }
                    assert any(
                        s["through"] == "3" and s["coordinate"] == t["parameter"]
                        for s in read(new / (mode + "_basis.csv"))
                    )
                    subs[b["parameter"]] = None
                    label = "equation"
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
                if subs.get(u) is not None:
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
    p.add_argument("step", choices=("six_prefix", "seven_prefix"))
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
    (seven if a.step == "seven_prefix" else prefix)(src)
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
