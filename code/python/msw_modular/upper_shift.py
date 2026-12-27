"""Evaluate the rank-seven through rank-ten change with lower ranks held fixed."""

import argparse
from math import ceil
from pathlib import Path
from time import perf_counter

from flint import fmpq_poly as QP

from charges import binary, combine, lift, load_kernel, pack_kernel, tensor
from common import F, integral, key, lead, name, polar, read, sectors, write
from cusp_series import Cusp
from fourth_op import blocks
from principal import frac
from read_combined import assignment
from read_dual import coordinates, inputs
from read_six import columns, locate, records
from reduce_two import span
from response import coupling
from unequal import lattice11

LIMIT = 10
EXTERNAL = {5: 48, 3: 58, 2: 68}


def floor_indices(src):
    rows = read(src / "polar.csv")
    return {
        r: min(
            int(t["j"])
            for t in rows
            if int(t["r"]) == r and t["status"] in ("free", "dependent")
        )
        for r in range(7, 11)
    }


def cutoff(k, r, orders=LIMIT):
    return max(j for d, j in polar(k, r)) + orders


def first(op):
    return min(next(i for i in range(len(g)) if g[i]) for g in op.values() if g)


def archive(src, k, out, lib):
    """Store the higher blocks in their active grade ranges."""
    low = floor_indices(src)
    n = cutoff(k, 10)
    lattice11.select_alternate(True)
    A, M, N = blocks(k, 10, EXTERNAL[k], True)

    def restrict(H, b):
        return {z: h.truncate(b + 1) for z, h in H.items() if h.truncate(b + 1)}

    assert restrict(A, n - low[9]) == restrict(lift(coupling(k, 10, n)), n - low[9])
    m = max(cutoff(k, 9), n - first(A))
    print(name(k), "top", n, "through", m, "source starts", low, flush=True)
    pack_kernel(
        out / "r10_shift_blocks.csv", [restrict(M, n - low[8]), restrict(N, n - low[7])]
    )
    T = lift(span(k, 7, m, lib, True))
    pack_kernel(out / "r9_shift_blocks.csv", [restrict(T, m - low[7])])
    print(name(k), "last", first(M), first(N), first(T), flush=True)


def cubic(src, k, x):
    """Change of h3 from the original constant reference. Divisors stay fixed."""
    V = {
        key(t)[1:]: sum(
            int(w) * x[z] for z, w in t.items() if z.startswith("u_") and w != "0"
        )
        for t in records(columns(src, name(k), 3, "longer")[0])
    }
    return [QP([V[d, j] for j in range(201)]) for d in sectors(k, 3)]


def operators(src, k, arc, x):
    lattice11.select_alternate(True)
    m10, w10 = load_kernel(arc / "r10_shift_blocks.csv")
    (m9,) = load_kernel(arc / "r9_shift_blocks.csv")
    limit = {i: cutoff(k, i) for i in range(7, 11)}
    ops = {}
    X = cubic(src, k, x)
    L = limit[10]
    # The bare Jacobi kernel starts at exponents >= -1.
    assert (
        L
        + max(lead(k, 10, d) for d in sectors(k, 10))
        - lead(k, 7, 0)
        - lead(k, 3, 0)
        + 1
        < 201
    )
    v = binary(k, 7, 3, X, L, False)
    ops[10, 7] = combine((1, w10), (1, v))
    ops[10, 8] = m10
    ops[9, 7] = m9
    for r in (10, 9, 8):
        n = limit[r]
        ops[r, r - 1] = lift(coupling(k, r, n))
        for (s, a), op in ops.items():
            if s == r:
                limit[a] = max(limit[a], n - first(op))
    return limit, ops


def run(src, k, arc, x, y):
    """Both assignments use the original polar coordinates."""
    X = name(k)
    fields = {
        key(t): t["parameter"] for t in read(src / "polar.csv") if t["status"] == "free"
    }
    if x.keys() != y.keys() or x.keys() != set(fields.values()):
        raise ValueError("Incomplete polar coordinate lists")
    if any(x[v] != y[v] for (r, d, j), v in fields.items() if r < 7):
        raise ValueError("The input assignments must agree through rank six")
    clock = perf_counter()
    limit, ops = operators(src, k, arc, x)
    print(X, "grade requirements", limit, round(perf_counter() - clock, 2), flush=True)
    low = floor_indices(src)
    series = {}
    deltas = {}
    for r in range(7, 11):
        n = limit[r]
        particular = [QP([]) for d in sectors(k, r)]
        for s in range(7, r):
            E = ops[r, s]
            assert limit[s] >= n - first(E)
            part = tensor(E, series[s], len(particular), n)
            particular = [p + z for p, z in zip(particular, part, strict=True)]
        # Independent bar changes equal the primitive changes at fixed proper divisors.
        depth = n - min(ceil(-lead(k, r, d)) - 1 for d in sectors(k, r))
        U = Cusp(k, r, depth, src)
        data = {}
        for d, j in U.indep:
            v = fields.get((r, d, j))
            g = y[v] - x[v] if v else 0
            data[d, j] = g - frac(particular[d][j])
        P, _ = U.transform(data, True)
        main = U.expand(P, dict.fromkeys(U.moments, F(0)))
        assert all(main[a] == v for a, v in data.items())
        H = {
            (d, j): integral(frac(particular[d][j]) + main[d, j])
            for d in sectors(k, r)
            for j in range(n + 1)
        }
        assert all(not H[d, j] for d in sectors(k, r) for j in range(low[r]))
        series[r] = [QP([H[d, j] for j in range(n + 1)]) for d in sectors(k, r)]
        for (d, j), v in sorted(H.items()):
            if j + lead(k, r, d) < LIMIT:
                deltas[r, d, j] = v
        print(
            X,
            r,
            "depth",
            depth,
            "P",
            len(P),
            round(perf_counter() - clock, 2),
            flush=True,
        )
        del U
    return deltas


def sample(src, mode):
    vals = coordinates(src, 10, mode)
    a = {z: ((i * 13 + 9) % 29) - 14 for i, z in enumerate(sorted(vals))}
    free = {
        t["coordinate"]
        for t in read(src / (mode + "_coordinates.csv"))
        if t["kind"] == "index" and int(t["r"]) >= 7
    }
    b = {
        z: t + (1 + i % 7) * (-1) ** i if z in free else t
        for i, (z, t) in enumerate(a.items())
    }
    return a, b


def examples(src, k, arc, mode, out, grade):
    X = name(k)
    a, b = sample(src, mode)
    x, y = [inputs(src, t, 10, mode) for t in (a, b)]
    delta = run(src, k, arc, x, y)

    def select(V):
        return {
            (r, d, j): (s, bar)
            for _, r, d, j, q, flag, s, c, bar in assignment(
                src, X, 10, V, mode == "combined_gv", grade
            )
            if r >= 7 and q < LIMIT
        }

    T = select(a)
    Y = select(b)
    assert T.keys() == Y.keys() <= delta.keys()
    for z, (v, c) in T.items():
        assert delta[z] == Y[z][0] - v == Y[z][1] - c, (z, delta[z], Y[z][0] - v)
    print(X, mode, "matched", len(Y), "new", len(delta) - len(Y), flush=True)
    write(
        out / ("upper_shift_" + mode + ".csv"),
        "X r d j q_power delta_Omega checked_against_family",
        (
            (X, r, d, j, lead(k, r, d) + j, s, int((r, d, j) in T))
            for (r, d, j), s in sorted(delta.items())
            if lead(k, r, d) + j >= 0
        ),
    )
    return [
        [
            X,
            r,
            mode,
            len(sectors(k, r)),
            LIMIT,
            len(polar(k, r)),
            sum(z[0] == r for z in T),
            sum(z[0] == r for z in delta if z not in T),
        ]
        for r in range(7, 11)
    ]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("k", type=int, nargs="+", choices=[2, 3, 5])
    p.add_argument("--dest", type=Path, required=True)
    p.add_argument("--archive", action="store_true")
    p.add_argument("--from-folder", type=Path)
    p.add_argument("--bands", default="bands.dll")
    p.add_argument("--test-all", action="store_true")
    p.add_argument("--before", type=Path)
    p.add_argument("--after", type=Path)
    p.add_argument("--gv", action="store_true")
    p.add_argument("--short", action="store_true")
    a = p.parse_args()
    if (
        not a.test_all
        and not a.archive
        and (not a.before or not a.after or len(a.k) != 1)
    ):
        p.error("Supply a single model and two assignments, or use --test-all")
    for k in a.k:
        X = name(k)
        src = locate(X)
        out = a.dest / X
        out.mkdir(parents=True, exist_ok=True)
        arc = a.from_folder / X if a.from_folder else src
        if a.archive:
            archive(src, k, out, a.bands)
            arc = out
        if a.test_all:
            checks = []
            for mode in ("combined", "combined_gv"):
                checks.extend(
                    examples(src, k, arc, mode, out, True if a.short else "longer")
                )
            write(
                out / "upper_shift_check.csv",
                "X r mode sectors orders polar checked extra",
                checks,
            )
        elif a.before and a.after:
            mode = "combined_gv" if a.gv else "combined"

            def read_values(f, src=src, mode=mode):
                terms = read(f)
                v = {z["coordinate"]: int(z["value"]) for z in terms}
                if len(v) != len(terms):
                    p.error("Duplicate coordinates")
                return inputs(src, v, 10, mode)

            D = run(src, k, arc, read_values(a.before), read_values(a.after))
            target = out / "upper_changes.csv"
            if target.exists():
                p.error("Choose a destination without upper_changes.csv")
            write(
                target,
                "X r d j q_power delta_Omega",
                ((X, *z, lead(k, z[0], z[1]) + z[2], v) for z, v in sorted(D.items())),
            )


if __name__ == "__main__":
    main()
