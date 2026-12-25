"""Compile and test the optional combined conditions. No free input defaults to zero."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction as Q
from pathlib import Path

from common import MODELS, covers, key, name, polar, read, write
from read_shared import (
    apply,
    at,
    elliptic,
    folder,
    load,
    nine,
    octic_four,
    octic_three,
    scroll,
    six,
    ten,
)


def reduce_terms(row, known):
    group = defaultdict(int)
    for args, c in row:
        rest = []
        for a in args:
            if a in known:
                c *= known[a]
            else:
                rest.append(a)
        group[tuple(sorted(rest))] += c
    return sorted((z, a) for z, a in group.items() if a)


def conditions(k, src):
    if k == 5:
        return (
            elliptic(src, 10)
            | scroll(src, 10)
            | nine(src, 10)
            | six(src, 10)
            | ten(src, 10)
        )
    return octic_three(src, 10, "bmt") | octic_four(src, 10, "bmt") if k == 2 else {}


def compile_rows(k, src, out):
    model = name(k)
    prefix = "curve" if k == 5 else "bmt"
    curves, raw = load(src, 10, prefix)
    B = conditions(k, src)
    conics = {
        a for a, terms in raw.items() if k == 2 and any("b_4_3" in z for z, c in terms)
    }
    marked = {
        a
        for a, terms in raw.items()
        if k == 2 and any(v in B for z, c in terms for v in z)
    }
    extra = (
        {}
        if k == 5
        else {x["parameter"]: int(x["Omega"]) for x in read(src / "cubic_two.csv")}
    )
    assert not raw.keys() & extra.keys()
    substitutions = {a: reduce_terms(t, B) for a, t in raw.items()}
    substitutions.update({a: [((), v)] for a, v in extra.items()})
    slots = {key(t): t for t in read(src / "polar.csv")}
    assert list(slots) == [(r, d, j) for r in range(1, 11) for d, j in polar(k, r)]
    home = {t["parameter"]: u for u, t in slots.items() if t["status"] == "free"}
    assert substitutions.keys() <= home.keys()
    cvars = {z: home[a] for z, a, _ in curves if z not in B}
    vars = {z: u for z, u in home.items() if z not in substitutions}
    coordinates = vars | cvars
    assert len(coordinates) == len(vars) + len(cvars)
    proof = {}
    weights = read(src / "weights.csv")
    lookup = {key(t): t for t in weights}
    witness = []
    for u, t in slots.items():
        r = u[0]
        if t["status"] != "dependent":
            continue
        col = "w" + t["equation"]
        assert Q(lookup[u][col]) == 1
        for v, g in slots.items():
            if v[0] != r or g["status"] != "dependent" or v == u:
                continue
            assert not Q(lookup[v][col] or 0)
        examples = [
            (a, -Q(lookup[v][col]))
            for a, v in vars.items()
            if v[0] == r and v in lookup and Q(lookup[v][col] or 0)
        ]
        assert examples, u
        z, res = min(examples, key=lambda y: (abs(y[1]), y[0]))
        proof[u] = (z, res)
        witness.append([model, *u, t["equation"], z, res])
    poly = []
    origin = {}
    data = []
    counts = defaultdict(Counter)
    for u, t in slots.items():
        r = u[0]
        cnt = counts[r]
        a = t["parameter"]
        status = t["status"]
        flag = t["flag"]
        if a in substitutions:
            assert status == "free" and t["multicover"] == "0"
            terms = substitutions[a]
            assert all(coordinates[y][0] <= r for w, c in terms for y in w)
            flag = (
                "cubic_two"
                if a in extra
                else "octic_four"
                if a in conics
                else "octic_three"
                if a in marked
                else "bmt"
                if k != 5
                else "curve_specialization"
            )
            if any(w for w, c in terms):
                status = "polynomial"
                poly.extend(
                    [model, *u, a, *(list(w) + [""] * (2 - len(w))), c]
                    for w, c in terms
                )
                assert all(y in cvars for args, c in terms for y in args)
            else:
                status = "additional"
                origin[u] = at(terms, {})
        elif status == "free":
            status = "input"
            assert a in vars
        elif status == "dependent":
            assert u in proof
        else:
            assert t["Omega"]
            origin[u] = int(t["Omega"])
            if status == "fixed" and origin[u] == 0:
                cnt["zeros"] += 1
        cnt[status] += 1
        cv = list(covers(k, *u))
        c = (
            sum((Q(origin[v], m * m) for v, m in cv), Q(0))
            if all(v in origin for v, m in cv)
            else None
        )
        if t["multicover"]:
            assert Q(t["multicover"]) == c
        elif c is not None:
            cnt["new_covers"] += 1
        bar = origin[u] + c if u in origin and c is not None else ""
        if t["bar_Omega"]:
            assert Q(t["bar_Omega"]) == bar
        if u in origin:
            assert bar != ""
        data.append(
            [
                model,
                *u,
                t["mu"],
                t["q_power"],
                status,
                flag,
                a,
                t["equation"],
                origin.get(u, ""),
                c if c is not None else "",
                bar,
            ]
        )
    byrank = Counter(u[0] for u in cvars.values())
    summary = []
    cumulative = 0
    for r, c in counts.items():
        physical = len(polar(k, r))
        absolute = c["fixed"] + c["conditional"] + c["modular"] + c["additional"]
        left = c["input"] + byrank[r]
        cumulative += left
        removed = c["additional"] + c["polynomial"] - byrank[r]
        assert physical == absolute + c["input"] + c["dependent"] + c["polynomial"]
        assert left + removed == sum(u[0] == r for u in home.values())
        summary.append(
            [
                model,
                r,
                physical,
                c["zeros"],
                absolute - c["additional"],
                c["additional"],
                absolute,
                c["dependent"],
                c["polynomial"],
                c["input"],
                byrank[r],
                removed,
                left,
                cumulative,
                c["new_covers"],
            ]
        )
    assert set(cvars) == {x for z, t in substitutions.items() for a, b in t for x in a}
    for i in range(2):
        # Check the simplified equations against the unspecialized simultaneous evaluation.
        vals = {
            z: (-1) ** (i + j) * (1 + (j * 11 + i * 5) % 13)
            for j, z in enumerate(sorted(cvars))
        }
        _, values = apply(src, vals, 10, prefix=prefix, implied=B)
        assert {a: at(t, vals) for a, t in substitutions.items()} == values | extra
    write(
        out / "restricted_polar.csv",
        "X r d j mu q_power status source parameter equation Omega multicover bar_Omega",
        data,
    )
    write(
        out / "restricted_terms.csv", "X r d j parameter left right coefficient", poly
    )
    write(
        out / "restricted_witness.csv",
        "X r d j equation parameter delta_Omega",
        witness,
    )
    write(
        out / "restricted_coordinates.csv",
        "X r d j coordinate kind",
        (
            [model, *u, a, "curve" if a in cvars else "index"]
            for a, u in sorted(coordinates.items(), key=lambda t: t[1])
        ),
    )
    write(
        out / "restricted_summary.csv",
        "X r polar fixed_zeros base_numeric additional_numeric numeric dependent polynomial index_inputs curve_inputs removed remaining cumulative extra_numeric_covers",
        summary,
    )
    print(
        model,
        len(data),
        "poles",
        len(origin),
        "numerical",
        len(proof),
        "witnesses",
        len(coordinates),
        "inputs",
        len(home) - len(coordinates),
        "eliminated",
        flush=True,
    )


def expand(src, inputs, r=10):
    if not 1 <= r <= 10:
        raise ValueError(r)
    required = {
        t["coordinate"]
        for t in read(src / "restricted_coordinates.csv")
        if int(t["r"]) <= r
    }
    if required != inputs.keys():
        raise ValueError(
            f"Missing {sorted(required - inputs.keys())}, unexpected {sorted(inputs.keys() - required)}"
        )
    if any(type(x) != int for x in inputs.values()):
        raise ValueError("All coordinates must be integers")
    result = {a: x for a, x in inputs.items() if a.startswith("u_")}
    for t in read(src / "restricted_polar.csv"):
        if int(t["r"]) <= r and t["status"] == "additional":
            result[t["parameter"]] = int(t["Omega"])
    for t in read(src / "restricted_terms.csv"):
        if int(t["r"]) > r:
            continue
        v = int(t["coefficient"])
        for a in [t["left"], t["right"]]:
            if a:
                v *= inputs[a]
        z = t["parameter"]
        result[z] = result.get(z, 0) + v
    assert set(result) == {
        t["parameter"]
        for t in read(src / "restricted_polar.csv")
        if t["status"] in ("input", "polynomial", "additional") and int(t["r"]) <= r
    }
    return result


def validate(k, src):
    p = folder(name(k))
    B = conditions(k, p)
    if k == 5:
        active = {
            t["parameter"]: int(t["Omega"])
            for t in read(src / "restricted_polar.csv")
            if t["status"] == "additional"
        }
        for e in read(p / "six_candidates.csv") + read(p / "ten_candidates.csv"):
            assert active[e["parameter"]] == int(e["Omega"])
    if k == 2:
        observed = {
            t["parameter"]: int(t["Omega"])
            for t in read(src / "restricted_polar.csv")
            if t["source"] in ("octic_three", "octic_four")
            and t["status"] == "additional"
        }
        assert observed == {
            t["parameter"]: int(t["Omega"])
            for file in ("octic_three_candidates.csv", "octic_four_candidates.csv")
            for t in read(p / file)
        }
    cross = "curve" if k == 5 else "bmt"
    coords = read(src / "restricted_coordinates.csv")
    for r in range(1, 11):
        x = {
            t["coordinate"]: 1 + j % 5 for j, t in enumerate(coords) if int(t["r"]) <= r
        }
        V = expand(src, x, r)
        active = {z for z, a, d in load(p, r, cross)[0]}
        _, y = apply(
            p,
            {a: v for a, v in x.items() if a in active},
            r,
            prefix=cross,
            implied={a: v for a, v in B.items() if a in active},
        )
        assert all(V[z] == v for z, v in y.items())
        if x:
            x.pop(next(iter(x)))
            try:
                expand(src, x, r)
            except ValueError:
                continue
            raise AssertionError("Missing input accepted")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--dest",
        type=Path,
        required=True,
        help="Output root for X5, X6 and X8 subfolders",
    )
    args = p.parse_args()
    for k in MODELS:
        path = args.dest / name(k)
        compile_rows(k, folder(name(k)), path)
        validate(k, path)
