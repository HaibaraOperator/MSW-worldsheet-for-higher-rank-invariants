"""Two consecutive projections and one final restriction for the r-3 response."""

from collections import defaultdict
from functools import cache
from math import ceil, lcm
from time import perf_counter

from flint import fmpq_poly as QP

from charges import back, binary, lift, load_kernel
from common import ROOT, F, integral, key, lead, name, polar, read, sectors, write
from export import data, found, label
from reduce_two import span
from response import coupling
from third_response import coeffs, collect
from transpose import adjoint


def add(*terms):
    out = []
    for a, t in terms:
        if not out:
            out = [defaultdict(F) for row in t]
        for h, g in zip(t, out, strict=True):
            for u, v in h.items():
                g[u] += v * a
    return [{u: v for u, v in row.items() if v} for row in out]


def restrict(b, p, x):
    return adjoint(b, p, x)[0]


def residual(b, p, x):
    return add((1, x), (-1, restrict(b, p, x)))


def adj(k, r, n, lib, alt, forms, known, depth=0):
    file = ROOT / "basis" / "extra" / f"{name(k)}_block_{r}_{n}_{int(alt)}.csv"
    A, B, C = load_kernel(file)
    b5, p5, *_ = data(k, r - 1, known)
    b4, p4, *_ = data(k, r - 2, known)
    b3, p3, *_ = data(k, r - 3, known)
    H5 = residual(b5, p5, back(A, forms))
    m5 = max(j for x in H5 for d, j in x)
    K14 = lift(coupling(k, r - 1, m5))
    H4 = residual(b4, p4, add((1, back(B, forms)), (1, back(K14, H5))))
    m4 = max(j for x in H4 for d, j in x)
    K13 = lift(coupling(k, r - 2, m4))
    M5 = lift(span(k, r - 3, m5, lib, True))
    H3 = add((1, back(C, forms)), (1, back(K13, H4)), (1, back(M5, H5)))
    Y = restrict(b3, p3, H3)
    return [
        {u: v for u, v in row.items() if (r - 3, *u) not in known and v} for row in Y
    ]


def mixed(k, r, forms, known):
    s = r - 3
    assert r > 6
    b, p, *_ = data(k, s, known)
    H = coeffs(k, 3, "j100")
    fields = [
        v for v in polar(k, 3) if (3, *v) not in known and v not in data(k, 3, known)[1]
    ]
    x0 = min(lead(k, s, d) + j for d, j in polar(k, s) if (s, d, j) not in known)
    top = max(lead(k, r, d) + j for row in forms for d, j in row)
    nx = ceil(top - x0 + 1 - lead(k, 3, 0))
    assert nx <= 100
    L = max(j for row in forms for d, j in row)
    import charges

    old = charges.kernels
    charges.kernels = cache(old)
    try:
        for v in fields:
            f = label(3, *v)
            X = [QP([H[d, j].get(f, 0) for j in range(nx + 1)]) for d in sectors(k, 3)]
            matrix = binary(k, s, 3, X, L, False)
            out = restrict(b, p, back(matrix, forms))
            yield (
                v,
                [
                    {u: t for u, t in row.items() if (s, *u) not in known and t}
                    for row in out
                ],
            )
    finally:
        charges.kernels = old


def run(k, r, lib, n=0, depth=0, check=True):
    known = found(k)
    t, _U, W, free = collect(k, r, depth)
    if not W:
        return
    tic = perf_counter()
    Y = adj(k, r, n, lib, True, W, known)
    if check:
        Z = adj(k, r, n, lib, False, W, known)
        if Y != Z:
            g = add((1, Y), (-1, Z))
            print(
                "mismatch", sum(map(len, g)), [list(h.items())[:1] for h in g if h][:1]
            )
        assert Y == Z
    print(
        name(k),
        r,
        "linear",
        sum(map(len, Y)),
        "den",
        lcm(*(v.denominator for q in Y for v in q.values())),
        round(perf_counter() - tic, 2),
        flush=True,
    )
    if r == 6:
        from common import covers

        H = coeffs(k, 3, "j100")
        val = {
            (key(t)[1:], (int(t["d1"]), int(t["j1"]))): F(t["coefficient"])
            for t in read(ROOT / "basis" / "extra" / f"{name(k)}_r6third_{depth}.csv")
            if not t["d2"]
        }
        for v, row, F0 in zip(t, Y, W):
            cmp = defaultdict(F)
            for u, x in F0.items():
                for (a, d, j), q in covers(k, 6, *u):
                    if a == 3:
                        for z, f in H[d, j].items():
                            cmp[z] += x * F(f, q * q)
            for u in free:
                assert row.get(u, 0) - cmp[label(3, *u)] == val.get((v, u), 0), (
                    k,
                    v,
                    u,
                )
        print(name(k), r, "adjoint check passed")
        return
    rows = [
        (r, *v, r - 3, *u, "", "", integral(z))
        for v, row in zip(t, Y)
        for u, z in sorted(row.items())
    ]
    for a, Z in mixed(k, r, W, known):
        rows.extend(
            (r, *v, r - 3, *u, *a, integral(z))
            for v, row in zip(t, Z)
            for u, z in sorted(row.items())
        )
    file = ROOT / "basis" / "extra" / f"{name(k)}_response3_{r}.csv"
    write(file, "r d j input_r input_d input_j rank3_d rank3_j coefficient", rows)
    print(name(k), r, len(rows), "entries", round(perf_counter() - tic, 2), flush=True)


if __name__ == "__main__":
    import sys

    k, r = map(int, sys.argv[1:3])
    if r == 6:
        run(k, 6, sys.argv[3], 4, 4)
    else:
        run(k, r, sys.argv[3])
