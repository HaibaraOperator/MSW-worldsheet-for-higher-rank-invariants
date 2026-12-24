"""Verified rank-six linear and quadratic responses in integer-index coordinates."""

from math import lcm
from time import perf_counter

from flint import fmpq_poly as QP

from charges import back, binary, load_kernel
from common import (
    ROOT,
    F,
    covers,
    key,
    name,
    polar,
    read,
    sectors,
    write,
)
from export import data, directory, found, label
from extend_four import fourth
from response import maps


def coeffs(k, r, file, sub=None):
    rows = fourth(k) if r == 4 else read(directory(k) / f"{name(k)}_r{r}_{file}.csv")
    keys = [t for t in rows[0] if t.startswith("u_")]
    if sub:
        keys = [t for t in keys if t in sub]
    return {key(t)[1:]: {j: int(t[j]) for j in keys if int(t[j])} for t in rows}


def collect(k, r=6, ngrade=4):
    known = found(k)
    t, U, _D, _M = maps(k, r, known, ngrade)
    rows = [{**{u: -x for u, x in row.items()}, v: F(1)} for v, row in zip(t, U)]
    s = r - 3
    p = data(k, s, known)[1]
    free = [u for u in polar(k, s) if u not in p and (s, *u) not in known]
    return t, U, rows, free


def product_derivative(forms, tables, fields, kernel):
    result = [[F(0) for _ in fields] for _ in forms]
    pos = {z: i for i, z in enumerate(fields)}
    for H, op in zip(tables, kernel):
        rows = back(op, forms)
        for i, g in enumerate(rows):
            for t, x in g.items():
                for z, v in H[t].items():
                    if z in pos:
                        result[i][pos[z]] += x * v
    return result


def linear(k, t, U, forms, free, depth, block_depth=4):
    keys = [label(3, *u) for u in free]
    H = [
        coeffs(k, r, file, keys)
        for r, file in ((5, "first7"), (4, "first10"), (3, "j100"))
    ]
    values = []
    for alt in [1, 0]:
        file = ROOT / "basis" / "extra" / f"{name(k)}_block_6_{block_depth}_{alt}.csv"
        K = load_kernel(file)
        A = product_derivative(forms, H, keys, K)
        values.append(A)
    if values[0] != values[1]:
        bad = [
            (v, z, x - y)
            for v, a, b in zip(t, *values)
            for z, x, y in zip(keys, a, b)
            if x != y
        ]
        print("mismatch", len(bad), bad[:2], flush=True)
        raise ArithmeticError("differing gauges")
    print(name(k), "gauges equal", flush=True)
    vals = values[0]
    for i, g in enumerate(forms):
        # Integer-index version of the row: subtract W applied to covers.
        for u, x in g.items():
            for (r, d, j), a in covers(k, 6, *u):
                if r == 3:
                    assert a == 2
                    for z, v in H[2][d, j].items():
                        vals[i][keys.index(z)] -= F(v, a * a) * x
    return vals, H


def quadratic(k, forms, H, free):
    # G(3,3), single ordering. Collect squares on diagonal and mixed terms above.
    keys = [label(3, *u) for u in free]
    n = max(j for row in forms for d, j in row)
    out = [{} for _ in forms]
    for i, z in enumerate(keys):
        X = [QP([H[d, j].get(z, 0) for j in range(n + 1)]) for d in sectors(k, 3)]
        cross = binary(k, 3, 3, X, n, False)
        rows = back(cross, forms)
        for idx, g in enumerate(rows):
            for u, x in g.items():
                for y, c in H[u].items():
                    j = keys.index(y)
                    if j >= i:
                        a = (i, j)
                        out[idx][a] = out[idx].get(a, 0) + x * c / (1 + (j == i))
    return out


def run(k, depth=4):
    tic = perf_counter()
    t, U, W, free = collect(k, 6, depth)
    lin, H = linear(k, t, U, W, free, depth)
    print(
        name(k),
        "linear denominator",
        lcm(*(v.denominator for q in lin for v in q)),
        flush=True,
    )
    Q = quadratic(k, W, H[2], free)
    print(
        name(k),
        "quadratic denominator",
        lcm(*(v.denominator for q in Q for v in q.values())),
        flush=True,
    )
    result = []
    for row, a, g in zip(t, lin, Q):
        for j, x in enumerate(a):
            diag = g.get((j, j), 0)
            if (x + diag) % 1:
                print(k, row, free[j], x, diag)
                raise ArithmeticError("noninteger sensitivity")
            if x:
                result.append((6, *row, *free[j], "", "", x))
        for (i, j), v in sorted(g.items()):
            assert v.denominator == 1 or i == j and v.denominator == 2
            if v:
                result.append((6, *row, *free[i], *free[j], v))
    write(
        ROOT / "basis" / "extra" / f"{name(k)}_r6third_{depth}.csv",
        "r d j d1 j1 d2 j2 coefficient",
        result,
    )
    print(name(k), len(result), round(perf_counter() - tic, 2), flush=True)
    return len(result)


if __name__ == "__main__":
    import sys

    for k in map(int, sys.argv[1:]):
        run(k, 4)
