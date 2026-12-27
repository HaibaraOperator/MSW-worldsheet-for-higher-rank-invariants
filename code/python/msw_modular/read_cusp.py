"""Specialize the normalized all-order family, or compute its polynomial alone."""

import argparse
import csv
from pathlib import Path

from common import F, covers, key, name, read, write
from cusp_forms import MODES, depth, specialize
from cusp_series import Cusp
from read_combined import K, assignment, section
from read_dual import coordinates, inputs
from read_six import locate


def independent(src, k, top, values, mode):
    """Use primitive indices and divisors without evaluating any pivot above rank five."""
    X = name(k)
    x = inputs(src, values, top, mode)
    table = {key(t): t for t in read(src / f"{mode}_polar.csv") if int(t["r"]) <= top}
    level = {
        t["parameter"]: int(t["r"])
        for t in read(src / "polar.csv")
        if t["status"] == "free" and int(t["r"]) <= top
    }
    assert x.keys() == level.keys()
    lower = {}

    def integer(z):
        t = table[z]
        if t["Omega"]:
            return int(t["Omega"])
        if t["parameter"]:
            return x[t["parameter"]]
        r = z[0]
        assert t["status"] == "dependent" and 3 <= r <= 5
        if r not in lower:
            chosen = {a: b for a, b in x.items() if level[a] <= r}
            lower[r] = {u: v for u, v, w in section(src, X, r, chosen, False)}
        return lower[r][z]

    def get(u):
        out = {}
        for d, j in u.indep:
            v = (u.b.r, d, j)
            c = sum((F(integer(z), m * m) for z, m in covers(k, *v)), F(0))
            out[d, j] = integer(v) + c
            if table[v]["bar_Omega"]:
                assert F(table[v]["bar_Omega"]) == out[d, j]
        return out

    return get


def sample(fields):
    return {z: (-1) ** i * (1 + i % 7) for i, z in enumerate(sorted(fields))}


def use(
    src, path, k, top, values, mode, *, all_ranks=False, polynomial=False, check=False
):
    X = name(k)
    get = independent(src, k, top, values, mode)
    if not polynomial:
        answers = {
            (r, d, j): v
            for _, r, d, j, _, _, _, _, v in assignment(
                src, X, top, values, mode == "combined_gv", "longer"
            )
        }
    for r in range(1 if all_ranks else top, top + 1):
        u = Cusp(k, r, 0 if polynomial else depth(k, r, src), src)
        data = get(u)
        P, _ = specialize(u, path, mode, data, True)
        if polynomial:
            M = {}
            if check:
                assert u.transform(data, True) == (P, {})
        else:
            assert all(answers[r, d, j] == v for (d, j), v in data.items())
            data = {z: answers[(r, *z)] for z in u.indices}
            p, M = specialize(u, path, mode, data)
            assert p == P
            if check:
                assert u.transform(data) == (P, M)
                u.cross_check(data, P, M)
            else:
                assert u.expand(P, M) == data
        summary = [X, r, mode, top, len(values), len(P), len(M), len(data)]
        print(*summary, flush=True)
        yield summary, P, M


def tests(src, path, k, dest):
    rows = []
    for mode in MODES:
        values = sample(coordinates(src, 10, mode))
        for summary, _, _ in use(
            src, path, k, 10, values, mode, all_ranks=True, check=True
        ):
            rows.append(summary)
    write(
        dest / "cusp_assignment_check.csv",
        "X r mode through parameters polynomial_terms moments checked_coefficients",
        rows,
    )


def save(path, rows):
    with path.open("x", newline="", encoding="utf-8") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(
            ["X", "r", "mode", "through", "kind", "column", "J_power", "coefficient"]
        )
        for summary, P, M in rows:
            for (i, p), x in sorted(P.items()):
                w.writerow(summary[:4] + ["polynomial", i, p, x])
            for (i, u), x in sorted(M.items()):
                w.writerow(summary[:4] + ["moment", i, -u, x])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("model", choices=K)
    p.add_argument("rank", type=int, choices=range(1, 11))
    p.add_argument("--gv", action="store_true")
    p.add_argument(
        "--through",
        action="store_true",
        help="Include every lower rank using the same terminal assignment",
    )
    p.add_argument(
        "--poly-only",
        action="store_true",
        help="Recover polynomials without upper-rank period data",
    )
    p.add_argument(
        "--check",
        action="store_true",
        help="Compare with the original interpolation and its pivot equations",
    )
    p.add_argument(
        "--folder",
        type=Path,
        help="Read the normalized form CSVs from this parent of model folders",
    )
    p.add_argument("--output", type=Path)
    g = p.add_mutually_exclusive_group(required=True)
    g.add_argument(
        "--sample", action="store_true", help="Nonphysical signed test values"
    )
    g.add_argument(
        "--values", type=Path, help="Full coordinate,value CSV for the terminal rank"
    )
    g.add_argument(
        "--test-all",
        type=Path,
        metavar="DEST",
        help="Recheck both branches through ten on test data",
    )
    a = p.parse_args()
    k = K[a.model]
    src = locate(a.model)
    path = src if a.folder is None else a.folder / a.model
    mode = MODES[int(a.gv)]
    if a.test_all:
        if a.rank != 10 or a.gv or a.output or a.poly_only:
            p.error(
                "Use rank ten without --gv, --poly-only or --output with --test-all"
            )
        tests(src, path, k, a.test_all / a.model)
    else:
        keys = coordinates(src, a.rank, mode)
        if a.values:
            tab = read(a.values)
            values = {z["coordinate"]: int(z["value"]) for z in tab}
            if len(tab) != len(values) or values.keys() != keys.keys():
                p.error("Supply each coordinate exactly once")
        else:
            values = sample(keys)
            print("Test values only")
        result = list(
            use(
                src,
                path,
                k,
                a.rank,
                values,
                mode,
                all_ranks=a.through,
                polynomial=a.poly_only,
                check=a.check,
            )
        )
        if a.output:
            save(a.output, result)
