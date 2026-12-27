"""Specialize the all-orders rank-four and rank-five families in the combined coordinates."""

import argparse
from collections import defaultdict
from pathlib import Path

from common import F, key, lead, name, read, write
from read_dual import coordinates, inputs, pieces, shifts
from read_six import locate, records

ONE = "constant"
MODES = ("combined", "combined_gv")


def source_files(src, X, r):
    prefix = f"{X}_r{r}_"
    return [
        src / (prefix + t + ".csv")
        for t in ({4: "first10", 5: "first7"}[r], "extended", "longer")
    ]


def substitution(src, r, mode):
    """Build the linear map, including the constant and the surviving curve factors."""
    assert r in (4, 5) and mode in MODES and not shifts(src, r, mode)
    free = coordinates(src, r, mode)
    parts = defaultdict(dict)
    for row in pieces(src, r, mode):
        a, b = row["left"], row["right"]
        assert not (a and b)
        h = a or b or ONE
        dest = parts[key(row)]
        assert h not in dest
        dest[h] = int(row["coefficient"])
    rules = {}
    origins = {}
    for row in read(src / (mode + "_polar.csv")):
        z = row["parameter"]
        if int(row["r"]) > r or not z:
            continue
        assert z not in rules
        origins[z] = int(row["r"])
        if z in free:
            h = {z: 1}
        elif row["status"] == "numeric":
            h = {ONE: int(row["Omega"])}
        else:
            assert row["status"] == "polynomial" and key(row) in parts
            h = parts[key(row)]
        assert set(h) <= (set(free) | {ONE})
        rules[z] = {a: x for a, x in h.items() if x}
    for t in (0, 1, -3):
        v = {a: t * ((i * 19 + 7) % 43 - 21) for i, a in enumerate(sorted(free))}
        expected = inputs(src, v, r, mode)
        v[ONE] = 1
        assert {
            z: sum(v[a] * x for a, x in h.items()) for z, h in rules.items()
        } == expected
    return rules, origins, list(free)


def apply(coeff, rules):
    row = defaultdict(int)
    for z, v in coeff.items():
        if v:
            for a, x in rules[z].items():
                row[a] += x * v
    return {z: y for z, y in row.items() if y}


def compile_form(src, out, X, r, mode):
    rules, origins, fields = substitution(src, r, mode)
    rules[ONE] = {ONE: 1}
    P = defaultdict(lambda: defaultdict(F))
    for t in read(src / f"modular_form_r{r}.csv"):
        i, p = int(t["column"]), int(t["J_power"])
        z = t["parameter"]
        assert z not in P[i, p]
        P[i, p][z] = F(t["coefficient"])
    # For rank five the origin already contains K14(h4^0).
    rows = [(X, r, ONE, "origin", "", "", "", 1)]
    for z, h in rules.items():
        if z == ONE or origins[z] >= r:
            continue
        for a, v in h.items():
            rows.append((X, r, a, "response", "", "", z, v))
    for (i, p), poly in P.items():
        for a, x in apply(poly, rules).items():
            rows.append((X, r, a, "polynomial", i, p, "", x))
    assert {q[2] for q in rows} == set(fields) | {ONE}
    order = {a: i for i, a in enumerate([ONE, *sorted(fields)])}
    rows.sort(key=lambda q: (order[q[2]], q[3], q[4], -q[5] if q[5] != "" else 0, q[6]))
    write(
        out / f"modular_form_r{r}_{mode}.csv",
        "X r parameter role column J_power source coefficient",
        rows,
    )
    print(X, r, mode, "directions", len(fields), "terms", len(rows), flush=True)


def series(k, r, mode):
    X = name(k)
    src = locate(X)
    rules, _, fields = substitution(src, r, mode)
    fields = sorted(fields)
    raw = source_files(src, X, r)
    head = list(next(records(raw)))
    assert set(head[9:]) == rules.keys()
    yield head[:9] + fields
    table = {key(t): t for t in read(src / (mode + "_polar.csv")) if int(t["r"]) == r}
    for t in records(raw):
        z = key(t)
        row = apply({a: int(t[a]) for a in head[9:] if t[a] != "0"}, rules)
        a = int(t["Omega_constant"]) + row.pop(ONE, 0)
        c = F(t["multicover"])
        q = lead(k, *z[:2]) + z[2]
        assert q == F(t["q_power"])
        if q < 0:
            s = table.pop(z)
            if s["status"] == "numeric":
                assert not row and int(s["Omega"]) == a and F(s["bar_Omega"]) == a + c
            elif s["parameter"]:
                assert {**row, **({ONE: a} if a else {})} == rules[s["parameter"]]
            else:
                assert row and s["status"] == "dependent"
        yield [X, r, z[1], t["mu"], z[2], q, a + c, c, a] + [
            row.get(h, 0) for h in fields
        ]
    assert not table


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("k", type=int, choices=(2, 3, 5), nargs="+")
    p.add_argument("--r", nargs="+", type=int, choices=(4, 5), default=[4, 5])
    p.add_argument("--mode", choices=MODES, nargs="+", default=MODES)
    p.add_argument("--dest", type=Path)
    p.add_argument(
        "--series",
        action="store_true",
        help="Also export the expanded affine tables in the destination",
    )
    a = p.parse_args()
    if a.series and not a.dest:
        p.error("Specify --dest for the expanded tables")
    for k in a.k:
        X = name(k)
        src = locate(X)
        out = src if a.dest is None else a.dest / X
        for r in a.r:
            for mode in a.mode:
                compile_form(src, out, X, r, mode)
                if a.series:
                    rows = series(k, r, mode)
                    write(out / f"{X}_r{r}_{mode}_series.csv", next(rows), rows)


if __name__ == "__main__":
    main()
