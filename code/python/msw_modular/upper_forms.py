"""Rank 8–10 families in independent integer inputs and raw anomaly moments.

No numerical value is imposed on the unknown periods. The files decompose the
polynomial part into the known affine column, explicit moment columns and the
universal homogeneous polar projector of UPPER.md.
"""

import argparse
from collections import defaultdict
from pathlib import Path
from time import perf_counter

from common import ROOT, F, covers, key, lead, name, polar, read, write
from interpolate import Basis, Inverse, Z, frac, late_maps, periods, physical


def folder(k, needs="r6_products.csv"):
    d = ROOT / "basis" / name(k)
    return (
        d
        if (d / needs).is_file()
        else ROOT.parents[2] / "data" / name(k) / "modular"
    )


def symbol(i, u):
    return f"M_{i}_{u}"


def coordinates(k, r, src):
    P = {key(t): t for t in read(src / "polar.csv")}
    below = {u for d, j in polar(k, r) for u, m in covers(k, r, d, j)}
    lower = {}
    for u in below:
        z = P[u]
        assert F(z["q_power"]) < 0
        if z["Omega"] != "":
            lower[u] = {"polar_constant": F(z["Omega"])}
        elif z["status"] == "free":
            lower[u] = {z["parameter"]: F(1)}
    for q, file in [(3, "j100"), (4, "first10"), (5, "first7")]:
        pending = {a for a in below if a[0] == q and a not in lower}
        if not pending:
            continue
        for t in read(src / f"{name(k)}_r{q}_{file}.csv"):
            a = key(t)
            if a not in pending:
                continue
            vals = {z: F(x) for z, x in t.items() if z.startswith("u_") and x != "0"}
            vals["polar_constant"] = F(t["Omega_constant"])
            lower[a] = vals
    assert set(lower) == below
    p = [
        (int(t["d"]), int(t["j"])) for t in read(src / "pivots.csv") if int(t["r"]) == r
    ]
    A = {}
    C = {}
    base = defaultdict(dict)
    for d, j in polar(k, r):
        v = P[r, d, j]
        if (d, j) in p:
            assert v["status"] == "dependent"
        c = defaultdict(F)
        for u, m in covers(k, r, d, j):
            for z, x in lower[u].items():
                c[z] += x / (m * m)
        C[d, j] = dict(c)
        if (d, j) in p:
            continue
        y = dict(c)
        if v["status"] == "free":
            z = v["parameter"]
            assert z not in y
            y[z] = F(1)
        else:
            assert v["Omega"] != "" and not any(
                z != "polar_constant" and x for z, x in c.items()
            )
            y["polar_constant"] = c.get("polar_constant", 0) + F(v["Omega"])
            assert y["polar_constant"] == F(v["bar_Omega"])
        A[d, j] = {z: x for z, x in y.items() if x}
    for u, row in A.items():
        for z, v in row.items():
            base[z][u] = v
    return P, p, A, C, dict(base)


def moment_action(iv):
    b = iv.b
    ps = periods(b)
    V = late_maps(b)
    active = [physical(b, *b.tail_rows[j]) for j in iv.tail]
    assert len(active) == len(b.tail_cols)
    B = Z(len(active), len(ps), [V[z].get(u, 0) for u in active for z in ps])
    H = -iv.I * B
    out = {}
    for j, v in enumerate(ps):
        out[v] = {u: frac(H[l, j]) for l, u in enumerate(b.tail_cols) if H[l, j]}
    return out


def polar_action(r, p, A, src):
    W = [{} for _ in p]
    moment = [{} for _ in p]
    for t in read(src / "weights.csv"):
        if int(t["r"]) != r:
            continue
        for j, w in enumerate(W):
            v = F(t[f"w{j + 1}"])
            if v:
                w[key(t)[1:]] = v
    for t in read(src / "moments.csv"):
        if int(t["r"]) != r:
            continue
        for j, w in enumerate(moment):
            v = F(t[f"beta{j + 1}"])
            if v:
                w[symbol(int(t["column"]), int(t["u"]))] = v
    result = {}
    for i, v in enumerate(p):
        row = defaultdict(F, moment[i])
        assert W[i][v] == 1
        for u, x in W[i].items():
            if u == v:
                continue
            for z, y in A[u].items():
                row[z] -= x * y
        result[v] = {t: x for t, x in row.items() if x}
    return A | result


def build(k, r, dest=None):
    if r not in (8, 9, 10) and dest is None:
        raise ValueError("Ranks below eight have a different published representation")
    src = folder(k)
    root = Path(dest) / name(k) if dest else src
    tic = perf_counter()
    P, p, A, C, X = coordinates(k, r, src)
    b = Basis(k, r)
    iv = Inverse(b, p)
    assert len(p) == b.h
    y = polar_action(r, p, A, src)
    assert len(y) == len(polar(k, r))
    terms = []
    # A single compact polar table includes both the free and the pivot rows.
    for d, j in sorted(y):
        a = y[d, j]
        c = C[d, j]
        sources = sorted(z for z in set(a) | set(c) if a.get(z) or c.get(z))
        for z in sources or ["polar_constant"]:
            h = a.get(z, 0)
            v = c.get(z, 0)
            terms.append(
                (r, d, j, lead(k, r, d) + j, P[r, d, j]["status"], z, h, v, h - v)
            )
    write(
        root / f"r{r}_polar_terms.csv",
        "r d j q_power status source bar_coefficient cover_coefficient Omega_coefficient",
        terms,
    )
    print(name(k), r, len(terms), "terms", round(perf_counter() - tic, 1), flush=True)
    dual = []
    for i in b.D:
        for d in b.D:
            v = F(int(iv.A[i, d]), int(iv.B))
            if v:
                dual.append(("leading", i, b.T[i] - b.cut, d, "", v))
    for i, (v, t) in enumerate(b.tail_cols):
        for j, w in enumerate(iv.tail):
            d, u = physical(b, *b.tail_rows[w])
            x = frac(iv.I[i, j])
            if x:
                dual.append(("tail", v, b.T[v] - t, d, u, x))
    write(root / f"r{r}_dual.csv", "stage column J_power d j coefficient", dual)
    anchor = iv.inverse(X["polar_constant"])
    F0 = {z: frac(x) for z, x in anchor.items() if x}
    M = moment_action(iv)
    data = [("polar_constant", i, b.T[i] - t, v) for (i, t), v in sorted(F0.items())]
    data.extend(
        (symbol(*z), i, b.T[i] - t, v) for z, g in M.items() for (i, t), v in g.items()
    )
    write(root / f"modular_form_r{r}.csv", "source column J_power coefficient", data)
    print(
        name(k),
        r,
        len(dual),
        "dual",
        len(F0),
        "known terms",
        len(data) - len(F0),
        "moment terms",
        len(M),
        "moments",
        round(perf_counter() - tic, 1),
        "seconds",
        flush=True,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--k", type=int, nargs="+", default=[2, 3, 5])
    p.add_argument("--r", type=int, nargs="+", choices=[8, 9, 10], default=[8, 9, 10])
    p.add_argument("--dest")
    args = p.parse_args()
    for k in args.k:
        for r in args.r:
            build(k, r, args.dest)
