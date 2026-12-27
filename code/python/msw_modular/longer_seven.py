"""Recompute rank-seven response tables using the saved grids and both operator choices."""

import argparse
from collections import defaultdict
from functools import cache
from math import ceil, lcm
from pathlib import Path
from time import perf_counter

from flint import arb, ctx
from flint import fmpq_poly as QP
from flint import fmpz_mat as Z

import charges
from charges import back, binary, jet, lift, load_kernel, pack_kernel
from check_period import real
from common import ROOT, F, covers, integral, key, lead, name, read, sectors, write
from fourth_op import blocks, multi, nameP, triple331
from longer_six import lower
from principal import Basis
from read_dual import shifts
from read_six import columns, locate, records
from stream import fast_adjacent
from transpose import adjoint
from unequal import lattice11
from wide3 import add

DEPTH = {2: 20, 3: 19, 5: 12}
OLD = {2: 6, 3: 7, 5: 9}


def targets(k, n, last=True):
    return [
        (d, j + ceil(-lead(k, 7, d)))
        for d in sectors(k, 7)
        for j in range(OLD[k] - int(last), n)
    ]


def store_inputs(k, n, out, lib):
    X = name(k)
    wanted = set(targets(k, n))
    samples = []
    for tag in ("middleclean" if k == 5 else "middle", "fine"):
        path = ROOT / "basis" / "extra" / f"{X}_r7_circle_{tag}.csv"
        sel = {key(z)[1:]: z for z in records([path]) if key(z)[1:] in wanted}
        assert sel.keys() == wanted
        for (d, j), v in sorted(sel.items()):
            samples.append([k, 7, d, j, tag, v["height"], v["mantissa"], v["exponent"]])
    write(out / "r7_longer_grids.csv", "k r d j grid height mantissa exponent", samples)
    for alt in True, False:
        lattice11.select_alternate(alt)
        K = [*blocks(k, 7, n, alt), *load_kernel(nameP(k, n, alt))]
        assert len(K) == 4
        pack_kernel(out / f"r7_longer_kernel_{int(alt)}.csv", K)
        tri = triple331(k, n, lib, True)
        write(
            out / f"r7_longer_331_{int(alt)}.csv",
            "state q_power coefficient",
            (
                (" ".join(map(str, z)), a, x)
                for z, t in sorted(tri.items())
                for a, x in sorted(t.items())
                if x
            ),
        )


def grid_values(k, src, archive, wanted):
    X = name(k)
    low = {key(t): int(t["Omega"]) for t in read(src / f"{X}_r1_j1000.csv")}
    grids = defaultdict(dict)
    for t in read(archive / "r7_longer_grids.csv"):
        z = key(t)[1:]
        tag = t["grid"]
        assert int(t["k"]) == k and z not in grids[tag]
        s = arb(int(t["mantissa"])) * arb(2) ** int(t["exponent"])
        q = lead(k, 7, z[0]) + z[1]
        grids[tag][z] = s * (2 * arb.pi() * real(F(t["height"]) * q)).exp()
    first = "middleclean" if k == 5 else "middle"
    assert grids.keys() == {first, "fine"} and all(
        v.keys() == set(wanted) for v in grids.values()
    )
    ref = {}
    for d, j in wanted:
        c = sum((F(low[u], m * m) for u, m in covers(k, 7, d, j)), F(0))
        f, g = [grids[t][d, j] - real(c) for t in (first, "fine")]
        n = int((g.mid() + arb(1) / 2).floor().unique_fmpz())
        e, z = [abs(w - n).upper() for w in (f, g)]
        if not (e < real(F(1, 10**10)) and z < real(F(1, 10**25))):
            raise ArithmeticError((X, d, j, e, z))
        ref[d, j] = (n, c, e.str(14), z.str(14))
    return ref


def weigh(rows, table):
    fields, data, keys, values = table
    den = lcm(*(x.denominator for t in rows for x in t.values()))
    weights = Z(len(rows), len(keys))
    pos = {z: i for i, z in enumerate(keys)}
    for j, row in enumerate(rows):
        for v, c in row.items():
            if not c:
                continue
            if v not in data:
                raise ArithmeticError(("Missing lower coefficient", v))
            if v in pos:
                weights[j, pos[v]] = integral(c * den)
    B = weights * values
    return [
        {z: F(int(B[i, j]), den) for j, z in enumerate(fields) if B[i, j]}
        for i in range(len(rows))
    ]


def sixth(src, k, keys):
    X = name(k)
    files, p, c = columns(src, X, 6, "longer")
    header = list(next(records(files)))[9:]
    col = {v: i for i, v in enumerate(header)}
    pos = {v: i for i, v in enumerate(sorted(keys))}
    L = Z(len(pos), len(col) + 1)
    seen = set()
    for t in records(files):
        z = key(t)[1:]
        if z in pos:
            assert z not in seen
            seen.add(z)
            for u, a in col.items():
                if t[u] != "0":
                    L[pos[z], a] = 4 * int(t[u])
    assert seen == keys
    for t in records(c):
        z = key(t)[1:]
        if z in pos:
            L[pos[z], col[t["parameter"]]] += integral(F(t["coefficient"]) * 4)
    if k == 5:
        changes = {u[1:]: v for u, v in shifts(src, 6).items() if u[0] == 6}
        for t in records([src / "r6_fixed_delta.csv", src / "X5_r6_longer_delta.csv"]):
            assert not t["parameter"] and key(t)[1:] not in changes
            changes[key(t)[1:]] = int(t["delta_Omega"])
        for z, v in changes.items():
            if z in pos:
                L[pos[z], len(col)] = 4 * v
    pairs = sorted(
        {
            tuple(sorted((v["left"], v["right"])))
            for v in records(p)
            if key(v)[1:] in pos
        }
    )
    labels = {v: i for i, v in enumerate(pairs)}
    products = Z(len(pos), len(pairs))
    for t in records(p):
        z = key(t)[1:]
        if z in pos:
            a = labels[tuple(sorted((t["left"], t["right"])))]
            assert not products[pos[z], a]
            products[pos[z], a] = int(t["coefficient"])
    return [
        (4, (header + ["delta"], pos, sorted(keys), L)),
        (1, (pairs, pos, sorted(keys), products)),
    ]


def response(k, src, arc, projections, T, H, alt):
    tic = perf_counter()
    lattice11.select_alternate(alt)
    A, M, N, P = load_kernel(arc / f"r7_longer_kernel_{int(alt)}.csv")
    tri = defaultdict(dict)
    for t in read(arc / f"r7_longer_331_{int(alt)}.csv"):
        tri[tuple(map(int, t["state"].split()))][F(t["q_power"])] = F(t["coefficient"])
    W = [
        {**{z: -v for z, v in row.items() if v}, u: F(1)}
        for u, row in zip(T, projections, strict=True)
    ]
    vals = [defaultdict(F) for _ in W]
    f = {
        key(t)[1:]: t["parameter"]
        for t in read(src / "polar.csv")
        if t["r"] == "7" and t["status"] == "free"
    }
    delta = {z[1:]: v for z, v in shifts(src, 7).items() if z[0] == 7}
    for g, row in zip(vals, projections, strict=True):
        for z, x in row.items():
            if z in f:
                g[f[z]] += x
            if z in delta:
                g["delta"] += x * delta[z]
    H6 = back(A, W)
    for scale, table in sixth(src, k, {u for row in H6 for u, v in row.items() if v}):
        for g, h in zip(vals, weigh(H6, table), strict=True):
            for z, v in h.items():
                g[z] += v / scale
    del table
    for r, op in ((5, M), (4, N), (3, P)):
        for g, h in zip(vals, weigh(back(op, W), H[r]), strict=True):
            for z, v in h.items():
                g[z] += v
    print(name(k), alt, len(vals), "linear", round(perf_counter() - tic, 2), flush=True)
    L = max(j for w in W for d, j in w)
    L6 = max(j for w in H6 for d, j in w)
    G13 = lift(fast_adjacent(k, 3, L))
    H1 = jet(k, 1, L)
    names, y, _, _ = H[3]
    orig = charges.kernels, charges.pair_lattice
    charges.kernels, charges.pair_lattice = map(cache, orig)
    try:
        for idx, p in enumerate(names):
            X = [QP([y[d, j][idx] for j in range(L + 1)]) for d in sectors(k, 3)]
            U4 = back(binary(k, 4, 3, X, L, False), W)
            U3 = add(
                (3, back(multi(k, (3, 3, 1), [X, H1], L, tri), W)),
                (-F(1, 2), back(binary(k, 3, 3, X, L6), H6)),
                (-1, back(G13, U4)),
            )
            for r, w in ((3, U3), (4, U4)):
                for g, h in zip(vals, weigh(w, H[r]), strict=True):
                    for z, x in h.items():
                        if z == p:
                            g[z] += x
                            g[z, z] += 2 * x
                        else:
                            g[tuple(sorted((z, p)))] += x
            if idx % 5 == 0:
                print(name(k), alt, p, round(perf_counter() - tic, 2), flush=True)
    finally:
        charges.kernels, charges.pair_lattice = orig
    return [{z: integral(v) for z, v in row.items() if v} for row in vals]


def build(k, n, src, out, arc):
    X = name(k)
    ctx.prec = 1664
    T = targets(k, n)
    b = Basis(k, 7)
    p = [key(t)[1:] for t in read(src / "pivots.csv") if t["r"] == "7"]
    projections, _ = adjoint(b, p, [{t: 1} for t in T])
    H = {r: lower(src, src, X, r) for r in (3, 4, 5)}
    grid = grid_values(k, src, arc, T)
    ticks = response(k, src, arc, projections, T, H, True)
    assert ticks == response(k, src, arc, projections, T, H, False)
    files, p, _ = columns(src, X, 7, True)
    header = list(next(records(files)))
    fields = header[9:]
    prior = {}
    for t in records(files):
        z = key(t)[1:]
        if z not in grid:
            continue
        assert z not in prior
        prior[z] = {u: int(t[u]) for u in fields if int(t[u])}
        assert grid[z][:2] == (int(t["Omega_constant"]), F(t["multicover_constant"]))
    for t in records(p):
        z = key(t)[1:]
        if z in prior:
            prior[z][tuple(sorted((t["left"], t["right"])))] = int(t["coefficient"])
    if k == 5:
        for t in read(src / "r7_fixed_delta.csv"):
            z = key(t)[1:]
            if z in prior and int(t["delta_Omega"]):
                assert not t["parameter"]
                prior[z]["delta"] = int(t["delta_Omega"])
    assert len(prior) == b.n
    rows = []
    products = []
    correction = []
    audit = []
    for z, row in zip(T, ticks, strict=True):
        d, j = z
        if z in prior:
            assert row == prior[z], (
                z,
                [
                    (a, row.get(a), prior[z].get(a))
                    for a in row.keys() | prior[z].keys()
                    if row.get(a) != prior[z].get(a)
                ][:2],
            )
            continue
        v, c, e, g = grid[z]
        q = lead(k, 7, d) + j
        extra = row.pop("delta", 0)
        if extra:
            correction.append((X, 7, d, j, q, "", extra))
        assert {a for a in row if isinstance(a, str)} <= set(fields)
        rows.append(
            [X, 7, d, (-d) % (7 * k), j, q, v + c, c, v]
            + [row.get(a, 0) for a in fields]
        )
        products.extend(
            (7, d, j, "binomial2" if a == z else "product", a, z, row[a, z])
            for a, z in sorted(t for t in row if isinstance(t, tuple))
        )
        audit.append((7, d, j, q, v, c, e, g))
    assert len(rows) == (n - OLD[k]) * b.n
    stem = X + "_r7_longer"
    write(out / (stem + ".csv"), header, rows)
    write(
        out / (stem + "_products.csv"), "r d j factor left right coefficient", products
    )
    if k == 5:
        write(
            out / (stem + "_delta.csv"),
            "X r d j q_power parameter delta_Omega",
            correction,
        )
    write(
        out / (stem + "_check.csv"),
        "r d j q_power Omega_constant multicover_constant first_distance second_distance",
        audit,
    )
    print(
        X,
        "extra",
        len(rows),
        len(products),
        len(correction),
        max(float(arb(x[-2])) for x in audit),
        max(float(arb(x[-1])) for x in audit),
        flush=True,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("k", type=int, choices=(2, 3, 5))
    p.add_argument("--dest", type=Path, required=True)
    p.add_argument(
        "--archive",
        action="store_true",
        help="Collect operators and grid samples from the working layout",
    )
    p.add_argument("--lib", default="trace8.dll")
    p.add_argument("--depth", type=int)
    a = p.parse_args()
    n = a.depth or DEPTH[a.k]
    src = locate(name(a.k))
    out = a.dest / name(a.k)
    if a.archive:
        store_inputs(a.k, n, out, a.lib)
    build(a.k, n, src, out, out if a.archive else src)
