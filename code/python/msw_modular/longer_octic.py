"""Rebuild the X8 rank-eight and rank-nine continuations from saved lattice and grid data."""

import argparse
from collections import Counter, defaultdict
from functools import cache
from math import ceil
from pathlib import Path
from shutil import copyfile

from flint import arb, ctx
from flint import fmpq_poly as QP

import charges
import read_nine
from charges import back, binary, block2, jet, lift, load_kernel, pack_kernel, tensor
from check_period import real
from common import ROOT, F, covers, integral, key, lead, read, sectors, write
from direct332 import expansion
from fourth_op import Q3, blocks, lower_edge, minimum, multi
from principal import Basis
from read_six import columns, locate, records
from stream import fast_adjacent
from transpose import adjoint
from unequal import lattice11
from wide3 import add

DEPTH = {8: 5, 9: 2}
X = "X8"
K = 2


def targets(src, r):
    pivots = [key(t)[1:] for t in read(src / "pivots.csv") if int(t["r"]) == r]
    T = pivots + [
        (d, j + ceil(-lead(K, r, d))) for d in sectors(K, r) for j in range(DEPTH[r])
    ]
    P, Z = adjoint(Basis(K, r), pivots, [{z: 1} for z in T])
    W = [
        {**{a: -v for a, v in h.items() if v}, z: F(1)}
        for h, z in zip(P, T, strict=True)
    ]
    return T, P, W, Z


def archive(out, r, L, lib, bands):
    """Only used when importing fresh lattice sums from the calculation directory."""
    ext = ROOT / "basis" / "extra"
    h = DEPTH[r]
    for a in (1, 0):
        lattice11.select_alternate(bool(a))
        B = blocks(K, r, h, a)
        pack_kernel(out / f"r{r}_longer_kernel_{a}.csv", B)
        if r == 9:
            copyfile(ext / f"X8_ninth_2_{a}.csv", out / f"r9_longer_nonlinear_{a}.csv")
            continue
        u = -minimum(K, 3)
        v = -minimum(K, 4)
        q = lead(K, 1, 0)
        H1 = jet(K, 1, L)
        S = Q3(K, max(12, ceil(h + u + 2)), block2(K, L, H1), bands)
        pack_kernel(out / f"r8_longer_Q3_{a}.csv", [S])
        A = {}
        for part, n in (
            ((4, 3, 1), h + u + v - q),
            ((3, 3, 2), h + 2 * u - lead(K, 2, 0)),
            ((3, 3, 1, 1), h + 2 * u - 2 * q),
            ((3, 3, 1), 2 * u - q + h - lower_edge(K, 8, 7, B[0])),
        ):
            A["".join(map(str, part))] = expansion(K, part, ceil(n), lib)
        write(
            out / f"r8_longer_traces_{a}.csv",
            "partition state q_power coefficient",
            (
                (p, " ".join(map(str, s)), i, x)
                for p, M in A.items()
                for s, H in sorted(M.items())
                for i, x in sorted(H.items())
                if x
            ),
        )
    for g, t in enumerate(("longer1", "longer2") if r == 8 else ("trial", "fine")):
        copyfile(ext / f"X8_r{r}_arc_{t}.csv", out / f"r{r}_longer_arc_{g}.csv")
    write(
        out / f"r{r}_longer_slopes.csv",
        "grid r d j parameter mantissa exponent radius",
        (
            (
                tag,
                *[
                    z[c]
                    for c in (
                        "r",
                        "d",
                        "j",
                        "parameter",
                        "mantissa",
                        "exponent",
                        "radius",
                    )
                ],
            )
            for tag in ("trial", "fine")
            for z in read(ext / f"X8_r{r}_slope_{h}_{tag}.csv")
        ),
    )


def free(src, r):
    return {
        key(t): t["parameter"]
        for t in read(src / "polar.csv")
        if t["status"] == "free" and int(t["r"]) <= r
    }


def variations(src, r):
    """Nonconstant coefficients of the rational series in the Newton basis."""
    f, p, c = columns(src, X, r, "longer")
    H = {}
    for t in records(f):
        z = key(t)[1:]
        assert z not in H
        H[z] = {(a,): F(v) for a, v in t.items() if a.startswith("u_") and v != "0"}
    for t in records(p):
        z = key(t)[1:]
        m = tuple(sorted((t["left"], t["right"])))
        assert m not in H[z]
        H[z][m] = F(t["coefficient"])
    for t in records(c):
        u = H[key(t)[1:]]
        m = (t["parameter"],)
        u[m] = u.get(m, 0) + F(t["coefficient"])
    return H


def nonlinear8(src, arc, alt, params, H, W, A, R):
    """Compute the quadratic terms including Newton's diagonal correction."""
    traces = defaultdict(lambda: defaultdict(dict))
    for t in read(arc / f"r8_longer_traces_{alt}.csv"):
        traces[t["partition"]][tuple(map(int, t["state"].split()))][F(t["q_power"])] = (
            F(t["coefficient"])
        )
    L = max(j for w in W for d, j in w)
    l7 = max(j for w in A[7] for d, j in w)
    l6 = max(j for w in A[6] for d, j in w)
    K3 = lift(fast_adjacent(K, 3, L))
    K4 = lift(fast_adjacent(K, 4, L))
    H1 = jet(K, 1, L)
    B2 = block2(K, L, H1)
    (S5,) = load_kernel(arc / f"r8_longer_Q3_{alt}.csv")

    def append(q, T, f):
        for g, w in zip(R, T, strict=True):
            for z, x in w.items():
                if not x:
                    continue
                for (v,), y in H[q][z].items():
                    c = x * y
                    if f == v:
                        g[v,] += c
                        g[v, v] += 2 * c
                    else:
                        g[tuple(sorted((f, v)))] += c

    restore = charges.kernels, charges.pair_lattice
    charges.kernels, charges.pair_lattice = map(cache, restore)
    try:
        for (rank, di, ji), f in params.items():
            if rank > 4:
                continue

            def get(q, p=f):
                return [
                    QP([integral(H[q][d, j].get((p,), 0)) for j in range(L + 1)])
                    for d in sectors(K, q)
                ]

            Y = get(4)
            if rank == 3:
                Z = get(3)
                Y = [y - x for y, x in zip(Y, tensor(K3, Z, len(Y), L), strict=True)]
                D5 = back(binary(K, 5, 3, Z, L, False), W)
                D4 = add(
                    (6, back(multi(K, (4, 3, 1), [Z, H1], L, traces["431"]), W)),
                    (-1, back(binary(K, 4, 3, Z, l7), A[7])),
                    (-1, back(K4, D5)),
                )
                D3 = add(
                    (3, back(multi(K, (3, 3, 2), [Z, B2], L, traces["332"]), W)),
                    (
                        6,
                        back(multi(K, (3, 3, 1, 1), [Z, H1, H1], L, traces["3311"]), W),
                    ),
                    (-3, back(multi(K, (3, 3, 1), [Z, H1], l7, traces["331"]), A[7])),
                    (-F(1, 2), back(binary(K, 3, 3, Z, l6), A[6])),
                    (-1, back(S5, D5)),
                    (-1, back(K3, D4)),
                )
                for q, D in [(5, D5), (4, D4), (3, D3)]:
                    append(q, D, f)
            U4 = add((F(1, 2), back(binary(K, 4, 4, Y, L, False), W)))
            append(4, U4, f)
            append(3, add((-1, back(K3, U4))), f)
    finally:
        charges.kernels, charges.pair_lattice = restore


def nonlinear9(arc, alt, T, R):
    table = dict(zip(T, R, strict=True))
    for t in records([arc / f"r9_longer_nonlinear_{alt}.csv"]):
        row = table[int(t["d"]), int(t["j"])]
        m = tuple(t[c] for c in ("first", "second", "third") if t[c])
        x = F(t["coefficient"])
        assert 2 <= len(m) <= 3 and m == tuple(sorted(m))
        if len(set(m)) == len(m):
            row[m] += x
        elif len(m) == 2:
            row[m] += 2 * x
            row[m[:1]] += x
        elif m[0] == m[2]:
            row[m] += 6 * x
            row[m[:2]] += 6 * x
            row[m[:1]] += x
        else:
            row[m] += 2 * x
            row[m[0], m[-1]] += x


def response(src, arc, r, alt, U, params, H):
    lattice11.select_alternate(bool(alt))
    T, P, W, _ = U
    low = {p for (s, d, j), p in params.items() if s <= r - 4}
    R = [defaultdict(F) for t in T]
    for a, w, g in zip(P, W, R, strict=True):
        for z, x in a.items():
            if (r, *z) in params:
                g[params[r, *z],] += x
        for z, x in w.items():
            for (s, d, j), m in covers(K, r, *z):
                if s >= 3:
                    assert s == (4 if r == 8 else 3)
                    for f, y in H[s][d, j].items():
                        g[f] -= x * y / (m * m)
    A = {
        s: back(op, W)
        for s, op in zip(
            range(r - 1, r - 4, -1),
            load_kernel(arc / f"r{r}_longer_kernel_{alt}.csv"),
            strict=True,
        )
    }
    for s, a in A.items():
        for row, w in zip(R, a, strict=True):
            for z, x in w.items():
                if not x:
                    continue
                for f, v in H[s][z].items():
                    if s == r - 3:
                        if len(f) == 1 and f[0] in low:
                            continue
                        if len(f) == 2 and f[0] == f[1]:
                            row[f[:1]] += x * v / 2
                    row[f] += x * v
    if r == 8:
        nonlinear8(src, arc, alt, params, H, W, A, R)
    else:
        nonlinear9(arc, alt, T, R)
    return {z: {m: v for m, v in row.items() if v} for z, row in zip(T, R, strict=True)}


def decode(t):
    return arb(int(t["mantissa"])) * arb(2) ** int(t["exponent"]) + arb(
        0, arb(t["radius"]).upper() * 2
    )


def grid(a, b, limit0, limit1):
    n = int((b.mid() + arb(1) / 2).floor().unique_fmpz())
    e, w = abs(a - n).upper(), abs(b - n).upper()
    if not (e < real(F(1, 10**limit0)) and w < real(F(1, 10**limit1))):
        raise ArithmeticError((n, e, w))
    return n, e, w


def reference(src, arc, r, U):
    T, P, W, Z = U
    low = {}
    for s in (1, 2, 3, 4):
        suffix = {1: "j1000", 2: "j1000", 3: "j100", 4: "first10"}[s]
        for t in read(src / f"X8_r{s}_{suffix}.csv"):
            low[key(t)] = int(t["Omega" if s < 3 else "Omega_constant"])

    def cover(z):
        return sum((F(low[u], m * m) for u, m in covers(K, r, *z)), F(0))

    d = {
        key(t)[1:]: F(t["bar_Omega"]) if t["status"] == "fixed" else cover(key(t)[1:])
        for t in read(src / "polar.csv")
        if int(t["r"]) == r and t["status"] != "dependent"
    }
    bar = {}
    for s in (r - 2, r - 1):
        bar.update(
            {
                key(t): F(t["bar_Omega_constant"])
                for t in records(columns(src, X, s, "longer")[0])
            }
        )
    lower = [back(op, W) for op in load_kernel(arc / f"r{r}_longer_kernel_1.csv")[:2]]
    maps = [
        {
            (int(t["column"]), int(t["u"])): decode(t)
            for t in read(arc / f"r{r}_longer_arc_{j}.csv")
        }
        for j in range(2)
    ]
    result = {}
    for i, (z, h, l) in enumerate(zip(T, P, Z, strict=True)):
        v = sum(x * d[y] for y, x in h.items() if x) - cover(z)
        v += sum(
            x * bar[s, *y]
            for s, D in zip((r - 1, r - 2), lower, strict=True)
            for y, x in D[i].items()
            if x
        )
        vals = [
            real(v) + sum((real(x) * a[y] for y, x in l.items() if x), arb(0))
            for a in maps
        ]
        n, e, w = grid(*vals, 10, 20)
        result[z] = n, cover(z), e, w
    print(
        X,
        r,
        "origins",
        len(T),
        max(float(a[2]) for a in result.values()),
        max(float(a[3]) for a in result.values()),
        flush=True,
    )
    return result


def recover(arc, r, params, A, B):
    order = {p: s for (s, d, j), p in params.items()}
    low = [p for p, s in order.items() if s <= r - 4]
    delta = {(v,) for v in low}
    assert A.keys() == B.keys()
    for z, g in A.items():
        for m in (g.keys() | B[z].keys()) - delta:
            assert g.get(m, 0) == B[z].get(m, 0) and F(g.get(m, 0)).denominator == 1, (
                r,
                z,
                m,
            )
            assert sum(order[u] for u in m) <= r
    dg = {}
    for t in read(arc / f"r{r}_longer_slopes.csv"):
        f = t["grid"], key(t)[1:], t["parameter"]
        assert key(t)[0] == r and f not in dg
        dg[f] = decode(t)
    diag = []
    for z, g in A.items():
        for v in low:
            x = g.get((v,), F(0))
            p, q = [real(x) + dg.pop((label, z, v)) for label in ("trial", "fine")]
            n, e, w = grid(p, q, 7, 14)
            g[v,] = F(n)
            diag.append([*z, v, n, x, e, w])
        A[z] = {m: integral(y) for m, y in g.items() if y}
    assert not dg
    print(
        X,
        r,
        "linear grid tests",
        len(diag),
        max(float(a[-2]) for a in diag),
        max(float(a[-1]) for a in diag),
        flush=True,
    )
    return diag


def save_eight(src, out, ref, A, H):
    files, prods, corr = columns(src, X, 8)
    cols = list(next(records(files)))
    fields = cols[9:]
    old = {}
    for t in records(files):
        z = key(t)[1:]
        if z not in A:
            continue
        old[z] = {(f,): int(t[f]) for f in fields if t[f] != "0"}
        assert ref[z][:2] == (int(t["Omega_constant"]), F(t["multicover_constant"]))
    for t in records(prods):
        z = key(t)[1:]
        if z in old:
            old[z][tuple(sorted((t["left"], t["right"])))] = int(t["coefficient"])
    assert len(old) == 21
    assert all(old[z] == A[z] for z in old)
    rows = []
    poly = []
    cov = []
    tests = []
    seen = set()
    for (d, j), g in sorted(A.items()):
        assert {a[0] for a in g if len(a) == 1} <= set(fields)
        for (s, b, l), m in covers(2, 8, d, j):
            if s != 4:
                continue
            for (p,), v in sorted(H[4][b, l].items()):
                if v:
                    a = (8, d, j, p, v / (m * m))
                    if (d, j) in old:
                        seen.add(a)
                    else:
                        cov.append(a)
        if (d, j) in old:
            continue
        v, c, e, w = ref[d, j]
        q = lead(K, 8, d) + j
        rows.append(
            [X, 8, d, (-d) % 16, j, q, v + c, c, v] + [g.get((f,), 0) for f in fields]
        )
        poly.extend(
            (8, d, j, "binomial2" if a == b else "product", a, b, g[a, b])
            for a, b in sorted(m for m in g if len(m) == 2)
        )
        tests.append((8, d, j, q, v, c, e.str(14), w.str(14)))
    assert seen == {
        (*key(t), t["parameter"], F(t["coefficient"]))
        for t in records(corr)
        if key(t)[1:] in old
    }
    assert len(rows) == 27
    write(out / "X8_r8_longer.csv", cols, rows)
    write(
        out / "X8_r8_longer_products.csv", "r d j factor left right coefficient", poly
    )
    write(out / "X8_r8_longer_covers.csv", "r d j parameter coefficient", cov)
    write(
        out / "X8_r8_longer_check.csv",
        "r d j q_power Omega_constant multicover_constant first_distance second_distance",
        tests,
    )
    print(X, 8, "added", len(rows), len(poly), len(cov), flush=True)


def save_nine(src, out, ref, A):
    fields, old = read_nine.load(src)
    known = {key(t)[1:]: t for t in read(src / "r9_origin_check.csv")}
    assert ref.keys() == known.keys()
    for z, (v, c, e, w) in ref.items():
        assert v == int(known[z]["Omega_origin"]) and c == F(
            known[z]["multicover_origin"]
        )
        A[z][()] = v
    for (s, d, j), g in old.items():
        assert A.pop((d, j)) == g
    assert len(A) == 20
    corr = read_nine.corrections(src, {(9, *z) for z in A}, fields)
    assert all(ref[z][1] == corr[9, *z].get((), 0) for z in A)
    write(
        out / "X8_r9_longer.csv",
        "r d j first second third coefficient",
        (
            (9, *z, *m, *([""] * (3 - len(m))), x)
            for z, g in sorted(A.items())
            for m, x in sorted(g.items())
        ),
    )
    print(
        X,
        9,
        "added",
        len(A),
        Counter(len(m) for g in A.values() for m in g),
        flush=True,
    )


def build(src, arc, out, r, a):
    ctx.prec = 1750 if r == 8 else 1684
    params = free(src, r)
    U = targets(src, r)
    if a.archive:
        archive(arc, r, max(j for w in U[2] for d, j in w), a.lib, a.bands)
    ref = reference(src, arc, r, U)
    H = {s: variations(src, s) for s in ((3, 4, 5, 6, 7) if r == 8 else (3, 6, 7, 8))}
    A, B = [response(src, arc, r, alt, U, params, H) for alt in (1, 0)]
    diag = recover(arc, r, params, A, B)
    if r == 8:
        save_eight(src, out, ref, A, H)
    else:
        save_nine(src, out, ref, A)
    write(
        out / f"X8_r{r}_longer_derivatives.csv",
        "d j parameter linear partial first_distance second_distance",
        ((*row[:5], *[x.str(14) for x in row[5:]]) for row in diag),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("r", type=int, choices=(8, 9), nargs="+")
    p.add_argument("--dest", type=Path, required=True)
    p.add_argument(
        "--archive",
        action="store_true",
        help="Import grid and trace inputs from the working layout",
    )
    p.add_argument("--lib", default="trace8.dll")
    p.add_argument("--bands", default="bands.dll")
    a = p.parse_args()
    src = locate(X)
    out = a.dest / X
    out.mkdir(exist_ok=True, parents=True)
    for r in a.r:
        build(src, out if a.archive else src, out, r, a)
