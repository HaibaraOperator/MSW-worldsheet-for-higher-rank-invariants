"""Complete target rows at rank seven, with sparse integer-valued terms."""

import argparse
from collections import defaultdict
from functools import cache
from math import lcm
from time import perf_counter

from charges import back, binary, lift, load_kernel
from common import ROOT, F, key, lead, name, read, sectors
from export import directory, found, label
from flint import arb, ctx
from flint import fmpq_poly as QP
from four import cover, lower
from sixth_export import free_at
from third_response import collect
from wide3 import add

from fourth_op import blocks, lattice11, multi, nameP, triple331
from higher_arc import real, reload
from stream import fast_adjacent


def jets(k, high=None):
    model = name(k)
    src = directory(k)
    H = {}
    for a, file in ((3, "j100"), (4, "first10"), (5, "first7"), (6, "first4")):
        f = read(src / f"{model}_r{a}_{file}.csv")
        if high and a in high:
            f += high[a]
        fields = [z for z in f[0] if z.startswith("u_")]
        H[a] = {}
        for t in f:
            u = key(t)[1:]
            H[a][u] = {z: F(v) for z in fields if (v := t[z]) != "0"}
            v = F(t["bar_Omega_constant"])
            if v:
                H[a][u]["base"] = v
    extra = high and 6 in high
    e = ROOT / "basis" / "extra"
    for t in read(src / "r6_covers.csv") + (
        read(e / f"{model}_r6_more_covers.csv") if extra else []
    ):
        a = H[6][key(t)[1:]]
        z = t["parameter"]
        a[z] = a.get(z, 0) + F(t["coefficient"])
    for t in read(src / "r6_products.csv") + (
        read(e / f"{model}_r6_more_products.csv") if extra else []
    ):
        a = H[6][key(t)[1:]]
        z = tuple(sorted((t["left"], t["right"])))
        a[z] = a.get(z, 0) + F(t["coefficient"])
    return H


def adj_series(mapping, jet):
    for u, p in mapping.items():
        if p:
            for z, x in jet[u].items():
                if z != "base" and x:
                    yield z, x * p


def assign(k, depth, alt, H, lib, order=4):
    t, U, W, _ = collect(k, 7, depth)
    tic = perf_counter()
    lattice11.select_alternate(alt)
    A, M, N = blocks(k, 7, order, alt)
    P = load_kernel(nameP(k, order, alt))[0]
    s = {}
    for r, w in [(6, A), (5, M), (4, N), (3, P)]:
        s[r] = back(w, W)
        missing = {a for row in s[r] for a, v in row.items() if v and a not in H[r]}
        if missing:
            raise ValueError((r, len(missing), sorted(missing)[:4]))
    known = found(k)
    rows = []
    base = []
    for i, (v, u) in enumerate(zip(t, U, strict=True)):
        vals = defaultdict(F)
        for r in range(3, 7):
            for z, c in adj_series(s[r][i], H[r]):
                vals[z] += c
        for z, x in u.items():
            if (7, *z) not in known and x:
                vals[label(7, *z)] += x
        b = sum(x * H[r][a].get("base", 0) for r in (5, 6) for a, x in s[r][i].items())
        rows.append(vals)
        base.append(b)
    print(
        name(k),
        alt,
        "linear",
        len(t),
        max(map(len, rows)),
        round(perf_counter() - tic, 2),
        flush=True,
    )
    free = free_at(k, 3, known)
    L = max(j for row in W for d, j in row)
    l6 = max(j for row in s[6] for d, j in row)
    tri = triple331(k, depth, lib, True)
    G13 = lift(fast_adjacent(k, 3, L))
    from charges import jet

    H1 = jet(k, 1, L)
    import charges

    lifted = charges.kernels
    paired = charges.pair_lattice
    charges.kernels = cache(lifted)
    charges.pair_lattice = cache(paired)
    try:
        for di, ji in free:
            p = label(3, di, ji)
            X = [
                QP([int(H[3][d, j].get(p, 0)) for j in range(L + 1)])
                for d in sectors(k, 3)
            ]
            U4 = back(binary(k, 4, 3, X, L, False), W)
            U3 = add(
                (3, back(multi(k, (3, 3, 1), [X, H1], L, tri), W)),
                (-F(1, 2), back(binary(k, 3, 3, X, l6), s[6])),
                (-1, back(G13, U4)),
            )
            for vals, a, b in zip(rows, U3, U4, strict=True):
                for w, tab in [(a, H[3]), (b, H[4])]:
                    for z, x in adj_series(w, tab):
                        if z == p:
                            vals[z] += x
                            vals[z, z] += 2 * x
                        else:
                            vals[tuple(sorted((z, p)))] += x
    finally:
        charges.kernels = lifted
        charges.pair_lattice = paired
    print(
        name(k),
        alt,
        "all",
        sum(map(len, rows)),
        lcm(*(v.denominator for row in rows for v in row.values())),
        round(perf_counter() - tic, 2),
        flush=True,
    )
    return t, U, [{a: v for a, v in row.items() if v} for row in rows], base


def evaluate(k, depth, lib, high=None):
    H = jets(k, high)
    t, U, R, B = assign(k, depth, True, H, lib)
    t1, U1, R1, _B1 = assign(k, depth, False, H, lib)
    assert t == t1 and U == U1
    if R != R1:
        diff = add((1, R), (-1, R1))
        for target, g in zip(t, diff):
            if g:
                print("different", target, len(g), list(g.items())[:3])
                break
        raise ArithmeticError("gauge failure")
    print("common", sum(map(len, R)), flush=True)
    for row in R:
        for z, v in row.items():
            if v % 1:
                print("nonintegral", z, v)
                raise ArithmeticError()
    return t, U, R, B


def points(k, depth, t, U, B, tag):
    from response import maps

    ctx.prec = 1400
    known = found(k)
    low = lower(k)
    y, _, _, Z = maps(k, 7, known, depth)
    assert y == t
    raw = reload(k, tag, 7)
    ans = []
    for a, u, pr, row in zip(t, U, B, Z, strict=True):
        g = sum(
            x * (known[7, *v][3] if (7, *v) in known else cover(k, (7, *v), low))
            for v, x in u.items()
        )
        c = cover(k, (7, *a), low)
        integral = sum((real(v) * raw[w] for w, v in row.items()), arb(0))
        v = real(g + pr - c) + integral
        n = (v.mid() + real(F(1, 2))).floor().unique_fmpz()
        assert n is not None
        err = float(abs(v - int(n)).upper())
        ans.append((int(n), err, c, g, pr))
    print(
        name(k),
        tag,
        "errors",
        [
            max(
                [z[1] for z, (d, j) in zip(ans, t) if h <= lead(k, 7, d) + j < h + 1]
                or [0]
            )
            for h in range(-1, depth)
        ],
        flush=True,
    )
    return ans


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("k", type=int)
    p.add_argument("--depth", type=int, default=0)
    p.add_argument("--lib", default="trace8.dll")
    p.add_argument("--tag", type=str, default="trial")
    a = p.parse_args()
    t, U, R, B = evaluate(a.k, a.depth, a.lib)
    if a.tag != "skip":
        points(a.k, a.depth, t, U, B, a.tag)
