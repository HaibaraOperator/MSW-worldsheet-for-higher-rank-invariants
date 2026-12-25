"""Extend the rank-six coefficients and all their multicover and quadratic terms."""

from collections import defaultdict
from time import perf_counter

from flint import arb, ctx

from charges import back
from common import ROOT, F, integral, key, lead, name, read, sectors, write
from continue4 import file4, tails
from continue5 import file5
from export import directory, found, label
from family7 import adj_series, jets
from fourth_op import blocks
from higher_arc import real, reload
from response import maps
from sixth_export import all_covers
from third_response import collect, quadratic


def file6(k, kind="extended"):
    return ROOT / "basis" / "extra" / f"{name(k)}_r6_{kind}.csv"


def cross(k, W, H, free):
    H3 = {
        u: {z: integral(x) for z, x in t.items() if z != "base"}
        for u, t in H[3].items()
    }
    Q = quadratic(k, W, H3, free)
    fields = [label(3, *u) for u in free]
    return [
        {tuple(sorted((fields[a], fields[b]))): v for (a, b), v in q.items() if v}
        for q in Q
    ]


def linear(k, U, W, H, alt, depth, known, cov):
    K = blocks(k, 6, depth, alt)
    G = [back(w, W) for w in K]
    out = []
    for u, row, m, n, l in zip(U, W, *G, strict=True):
        s = defaultdict(F)
        for i, t in [(5, m), (4, n), (3, l)]:
            for z, x in adj_series(t, H[i]):
                s[z] += x
        for v, x in u.items():
            if (6, *v) not in known:
                s[label(6, *v)] += x
        for v, x in row.items():
            for z, p in cov[v].items():
                s[z] -= x * p
        out.append({a: x for a, x in s.items() if x})
    return out, G


def recover(k, targets, U, G, H, depth, known, c):
    ctx.prec = 1360
    f = reload(k, "extra2", 6)
    l = reload(k, "extra1", 6)
    parts = [tails(k, 6, depth, tag, 4) for tag in ["fine", "middle"]]
    ans = {}
    errors = [0.0, 0.0]
    checks = [0.0, 0.0]
    missing = 0
    t, _, _, Z = maps(k, 6, known, depth)
    assert t == targets
    for v, u, a, b, w in zip(t, U, G[0], G[1], Z, strict=True):
        g = (
            sum(
                x * (known[6, *z][3] if (6, *z) in known else c[z])
                for z, x in u.items()
            )
            - c[v]
        )
        pr = sum(
            x * H[i][z].get("base", 0)
            for i, A in [(5, a), (4, b)]
            for z, x in A.items()
        )
        q = real(g + pr)
        if set(w) <= f.keys() & l.keys():
            M = [
                q + sum((real(x) * T[z] for z, x in w.items()), arb(0)) for T in (f, l)
            ]
        else:
            M = [A[v] - real(c[v]) for A in parts]
            missing += 1
        n = int((M[0].mid() + arb(1) / 2).floor().unique_fmpz())
        errs = [float(abs(m - n).upper()) for m in M]
        errors = list(map(max, errors, errs))
        assert errs[0] < 1e-20 and errs[1] < 0.05, (k, v, errs)
        if v in parts[0]:
            ee = [float(abs(A[v] - real(c[v]) - n).upper()) for A in parts]
            checks = list(map(max, checks, ee))
            assert ee[0] < 1e-30 and ee[1] < 1e-14, (v, ee)
        ans[v] = n
    print(name(k), "circle", checks, missing, flush=True)
    print(name(k), "distances", errors, flush=True)
    return ans


def extend(k, depth=9):
    tic = perf_counter()
    ctx.prec = 1270
    known = found(k)
    H = jets(k, {4: read(file4(k)), 5: read(file5(k))})
    orig = read(directory(k) / f"{name(k)}_r6_first4.csv")
    fields = list(orig[0])[9:]
    orig = {key(z)[1:]: z for z in orig}
    t, U, W, free = collect(k, 6, depth)
    c, cov = all_covers(k, set(orig) | set(t))
    d, G = linear(k, U, W, H, True, depth, known, cov)
    assert d == linear(k, U, W, H, False, depth, known, cov)[0]
    print(name(k), "linear", len(t), round(perf_counter() - tic, 2), flush=True)
    Q = cross(k, W, H, free)
    print(
        name(k),
        "quadratic",
        sum(map(len, Q)),
        round(perf_counter() - tic, 2),
        flush=True,
    )
    O = recover(k, t, U, G, H, depth, known, c)
    out = []
    over = []
    prod = []
    for u, a, q in zip(t, d, Q, strict=True):
        p = {}
        for (x, y), v in q.items():
            if x == y:
                a[x] = a.get(x, 0) + v
                v *= 2
            p[x, y] = integral(v)
        assert not set(a) - set(fields)
        b = {x: integral(y) for x, y in a.items() if y}
        row = [
            name(k),
            6,
            u[0],
            (-u[0]) % (6 * k),
            u[1],
            lead(k, 6, u[0]) + u[1],
            O[u] + c[u],
            c[u],
            O[u],
        ] + [b.get(z, 0) for z in fields]
        if u in orig:
            assert list(map(str, row)) == list(orig[u].values()), u
            h = H[6][u]
            assert p == {z: v for z, v in h.items() if isinstance(z, tuple) and v}
            assert {
                z: v for z, v in h.items() if isinstance(z, str) and z != "base" and v
            } == {
                z: b.get(z, 0) + cov[u].get(z, 0)
                for z in fields
                if b.get(z, 0) + cov[u].get(z, 0)
            }
            continue
        out.append(row)
        over.extend([6, *u, z, x] for z, x in sorted(cov[u].items()) if x)
        prod.extend(
            [6, *u, "binomial2" if x == y else "product", x, y, v]
            for (x, y), v in sorted(p.items())
            if v
        )
    assert len(out) == (depth - 4) * len(sectors(k, 6))
    write(file6(k), list(next(iter(orig.values()))), out)
    write(file6(k, "more_covers"), "r d j parameter coefficient", over)
    write(file6(k, "more_products"), "r d j factor left right coefficient", prod)
    print(
        name(k),
        len(out),
        len(over),
        len(prod),
        "time",
        round(perf_counter() - tic, 1),
        flush=True,
    )


if __name__ == "__main__":
    import sys

    for k in map(int, sys.argv[1:]):
        extend(k, 15 if k == 5 else 11)
