"""All-order rank-six inputs, additional reduced moments and direct series checks."""

import argparse
from collections import defaultdict
from math import prod
from pathlib import Path

from common import F, covers, key, lead, name, read, write
from read_dual import coordinates, inputs, pieces
from read_six import evaluate, locate, records

BRANCHES = ("combined", "combined_gv")


def compile_form(k, src, out, mode):
    """Translate the original lower parameters and change of independent rational poles."""
    X = name(k)
    free = coordinates(src, 6, mode)
    table = {key(t): t for t in read(src / f"{mode}_polar.csv") if int(t["r"]) <= 6}
    raw = defaultdict(lambda: defaultdict(F))
    for t in pieces(src, 6, mode):
        v = key(t)
        if table[v]["parameter"] in free:
            continue
        mon = tuple(sorted(z for z in [t["left"], t["right"]] if z))
        assert set(mon) <= free.keys()
        raw[v][mon] += int(t["coefficient"])
    lower = {}

    def terms(z):
        t = table[z]
        if t["status"] == "numeric":
            return {(): F(t["Omega"])}
        if t["parameter"] in free:
            return {(t["parameter"],): F(1)}
        assert t["status"] == "polynomial" and z in raw
        return raw[z]

    for z, t in table.items():
        if z[0] < 6 and t["parameter"]:
            lower[t["parameter"]] = z, terms(z)
    H = {key(t): t for t in read(src / f"{X}_r3_j100.csv")}
    old = {key(t): t for t in read(src / f"{X}_r6_first4.csv") if F(t["q_power"]) < 0}
    result = []

    def add(kind, z, source, expr):
        vals = {m: v for m, v in expr.items() if v} or {(): F(0)}
        for mon, v in sorted(vals.items()):
            result.append([X, 6, kind, *z, source, *mon, *([""] * (2 - len(mon))), v])

    for u, (z, h) in lower.items():
        add("lower", z, u, h)
    for z, t in old.items():
        if table[z]["status"] == "dependent":
            continue
        q = defaultdict(F, terms(z))
        q[()] -= int(t["Omega_constant"])
        # At rank six only a rank-three cover has a varying coefficient.
        for y, n in covers(k, *z):
            if y[0] != 3:
                continue
            for u, a in H[y].items():
                if u.startswith("u_") and int(a):
                    for f, m in lower[u][1].items():
                        q[f] += F(a) * m / (n * n)
        add("delta_bar", z, "", q)
    write(
        out / f"modular_form_r6_{mode}.csv",
        "X r role source_r d j source_parameter left right coefficient",
        result,
    )
    print(X, mode, len(free), "variables", len(result), "terms", flush=True)


def values(path, assign):
    lower = defaultdict(F)
    delta = defaultdict(F)
    for t in read(path):
        val = F(t["coefficient"]) * prod(
            assign[t[z]] for z in ("left", "right") if t[z]
        )
        if t["role"] == "lower":
            lower[t["source_parameter"]] += val
        else:
            assert t["role"] == "delta_bar" and t["source_r"] == "6"
            delta[int(t["d"]), int(t["j"])] += val
    return dict(lower), dict(delta)


def raw_jets(src, X, r, values):
    first = next(
        records(
            [
                src
                / f"{X}_r{r}_{ {3: 'j100', 4: 'first10', 5: 'first7', 6: 'first4'}[r] }.csv"
            ]
        )
    )
    chosen = {u: values[u] for u in first if u.startswith("u_") and u in values}
    return {(t[2], t[3]): t[8] for t in evaluate(src, X, chosen, r, "longer")}


def verify(k, src, out):
    from charges import load_kernel
    from interpolate import Inverse, decompose
    from principal import Basis, frac
    from read_combined import assignment
    from sixth_export import product_part

    X = name(k)
    K = load_kernel(src / "r6_longer_operators.csv")
    b = Basis(k, 6)
    pivots = {
        key(t)[1:]
        for t in read(src / "combined_polar.csv")
        if t["r"] == "6" and t["status"] == "dependent"
    }
    p = sorted(pivots)
    assert len(p) == b.h
    H = {r: raw_jets(src, X, r, {}) for r in (3, 4, 5, 6)}
    L = max(j for d, j in H[6])
    last = {
        r: [max(j for d, j in H[r] if d == u) for u in range(1 + k * r // 2)] for r in H
    }
    for a, kernel in zip((5, 4, 3), K, strict=True):
        for (d, u), p0 in kernel.items():
            if p0:
                shift = next(i for i, x in enumerate(p0.coeffs()) if x)
                assert last[6][d] - shift <= last[a][u]
    common = min(j - o for j, o in zip(last[6], b.off, strict=True))
    top = max(j - o for j, o in zip(last[6], b.off, strict=True))
    origin = product_part(k, K, H, L, b.n)
    reduced = {u: t - frac(origin[u[0]][u[1]]) for u, t in H[6].items()}
    small = Inverse(b, p, common)
    P, M = decompose(small, reduced)
    savedP = {
        (int(t["column"]), b.T[int(t["column"])] - int(t["J_power"])): F(
            t["coefficient"]
        )
        for t in read(src / "modular_form_r6.csv")
    }
    assert savedP == {u: t for u, t in P.items() if t}
    savedM = read(src / "r6_reduced_moments.csv")
    for t in savedM:
        assert M[int(t["column"]), int(t["u"])] == F(t["value"])
    write(
        out / "r6_longer_moments.csv",
        "column u value",
        [(i, j, t) for (i, j), t in sorted(M.items())],
    )
    inv = Inverse(b, p, top)
    baseline = inv.expand(savedP, M)
    assert all(
        baseline[d, j] == t for (d, j), t in reduced.items() if j <= b.off[d] + common
    )
    checks = []
    for mode in BRANCHES:
        source = out / f"modular_form_r6_{mode}.csv"
        dirs = coordinates(src, 6, mode)
        for a in (0, 1, -2):
            choice = {
                u: a * ((i * 43 + a * i * i + 3) % 31 - 15)
                for i, u in enumerate(sorted(dirs))
            }
            lower, D = values(source, choice)
            ref = inputs(src, choice, 6, mode)
            assert lower == {
                u: v
                for u, v in ref.items()
                if not (u.startswith("u_6_") and u.count("_") == 3)
            }
            result = {r: {} for r in H}
            for _, r, d, j, q, state, n, c, B in assignment(
                src, X, 6, choice, mode == "combined_gv", "longer"
            ):
                if r in result:
                    result[r][d, j] = B
            var = {r: {u: v - H[r][u] for u, v in result[r].items()} for r in H}
            assert all(set(var[r]) == set(H[r]) for r in H)
            independent = {
                u: t
                for u, t in var[6].items()
                if u not in pivots and lead(k, 6, u[0]) + u[1] < 0
            }
            assert D == independent
            shift = product_part(k, K, var, L, b.n, var[3])
            adjust = {u: v - frac(shift[u[0]][u[1]]) for u, v in D.items()}
            change = inv.expand(inv.inverse(adjust))
            assert all(
                change[d, j] + frac(shift[d][j]) == y for (d, j), y in var[6].items()
            )
            assert not any(v for (d, j), v in change.items() if j < 0)
            count = sum(j - b.off[d] <= common for d, j in var[6])
            checks.append(
                [
                    X,
                    6,
                    mode,
                    a,
                    len(dirs),
                    len(D),
                    len(H[6]),
                    count,
                    len(M),
                    len(savedM),
                ]
            )
            print(
                X, mode, "assignment", a, "all", len(H[6]), "coefficients", flush=True
            )
    write(
        out / "r6_longer_reexpansion.csv",
        "X r mode test parameters independent_poles rows common_origin moments old_moments",
        checks,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("k", type=int, nargs="+", choices=(2, 3, 5))
    p.add_argument("--dest", type=Path)
    p.add_argument("--check", action="store_true")
    a = p.parse_args()
    for k in a.k:
        src = locate(name(k))
        out = src if a.dest is None else a.dest / name(k)
        for mode in BRANCHES:
            compile_form(k, src, out, mode)
        if a.check:
            verify(k, src, out)
