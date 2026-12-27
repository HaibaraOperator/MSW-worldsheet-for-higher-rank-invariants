"""Recompute the longer Cauchy jets and re-expand both combined affine formulas."""

import argparse
from collections import defaultdict
from pathlib import Path
from time import perf_counter

from flint import fmpq_poly as Poly

from affine_reduction import MODES, ONE, series, source_files
from common import F, key, name, read, write
from fifth_export import col, contract
from interpolate import Inverse, decompose, rat
from next_two import assemble
from principal import Basis, frac
from read_six import locate, records
from response import coupling
from stream import fast_adjacent
from unequal import lattice11


def preload(k, r, src, bands, L):
    """Return the origin subtraction and complete lower-rank response polynomials."""
    X = name(k)
    A = {key(t)[1:]: t for t in read(src / f"{X}_r3_j100.csv")}
    n = 1 + k * r // 2
    responses = {}
    lattice11.select_alternate(False)
    K = coupling(k, r, L)
    if r == 4:
        zero = [Poly([]) for d in range(n)]
        for z in A[0, 0]:
            if z.startswith("u_"):
                responses[z] = contract(K, col(k, 3, A, z), n, L)
        return zero, responses
    B = {key(t)[1:]: t for t in records(source_files(src, X, 4))}
    C = assemble(k, 3, L, library=bands)
    L4 = max(j for d, j in B)
    K13 = fast_adjacent(k, 3, L4)
    base = contract(K, col(k, 4, B, "bar_Omega_constant"), n, L)
    for z in B[0, 0]:
        if not z.startswith("u_"):
            continue
        h = col(k, 4, B, z)
        part = [Poly([]) for d in range(n)]
        if z in A[0, 0]:
            g = col(k, 3, A, z)
            lat = contract(K13, g, len(h), L4)
            h = [v - w for v, w in zip(h, lat, strict=True)]
            part = contract(C, g, n, L)
        responses[z] = [a + b for a, b in zip(part, contract(K, h, n, L), strict=True)]
    return base, responses


def moment_data(k, r, src, out, b, p, rows, base, limit):
    b0 = {z: F(t) - frac(base[z[0]][z[1]]) for z, t in rows.items()}
    P, M = decompose(Inverse(b, p, limit), b0)
    previous = {
        (int(z["column"]), b.T[int(z["column"])] - int(z["J_power"])): F(
            z["coefficient"]
        )
        for z in read(src / f"modular_form_r{r}.csv")
        if z["parameter"] == ONE
    }
    assert previous == {ij: v for ij, v in P.items() if v}
    path = "r4_moments.csv" if r == 4 else "r5_reduced_moments.csv"
    saved = read(src / path)
    for t in saved:
        assert M[int(t["column"]), int(t["u"])] == F(t["value"])
    write(
        out / f"r{r}_longer_moments.csv",
        "column u value",
        [(i, u, x) for (i, u), x in sorted(M.items())],
    )
    print(name(k), r, "moments", len(M), "old", len(saved), "limit", limit, flush=True)
    return M, b0, len(saved), previous


def verify(k, r, source, dest, bands):
    t0 = perf_counter()
    X = name(k)
    src = locate(X)
    out = src if dest is None else dest / X
    forms = src if source is None else source / X
    b = Basis(k, r)
    pivots = [
        key(t)[1:]
        for t in read(src / "combined_polar.csv")
        if int(t["r"]) == r and t["status"] == "dependent"
    ]
    assert len(pivots) == b.h
    origin = {
        key(t)[1:]: t["bar_Omega_constant"] for t in records(source_files(src, X, r))
    }
    last = [max(j for d, j in origin if d == u) for u in b.D]
    assert len(origin) == sum(v + 1 for v in last)
    full = [j - b.off[d] for d, j in enumerate(last)]
    lo, hi = min(full), max(full)
    if r == 5:
        last4 = {
            d: max(
                int(t["j"])
                for t in records(source_files(src, X, 4))
                if int(t["d"]) == d
            )
            for d in range(1 + 2 * k)
        }
        for (d, u), a in coupling(k, r, max(last))[1].items():
            if a:
                shift = next(i for i, c in enumerate(a.coeffs()) if c)
                assert last[d] - shift <= last4[u]
    base, responses = preload(k, r, src, bands, max(last))
    print(
        X, r, "lower terms", len(responses), round(perf_counter() - t0, 2), flush=True
    )
    M, b0, nold, baseline = moment_data(k, r, src, out, b, pivots, origin, base, lo)
    inv = Inverse(b, pivots, hi)
    oldP = inv.expand(baseline, M)
    checks = []
    for mode in MODES:
        it = series(k, r, mode)
        header = next(it)
        expected = {(v[2], v[4]): v for v in it}
        assert expected.keys() == origin.keys()
        P = defaultdict(dict)
        K = defaultdict(dict)
        has_origin = False
        for t in read(forms / f"modular_form_r{r}_{mode}.csv"):
            assert t["X"] == X and int(t["r"]) == r
            z = t["parameter"]
            u = t["source"]
            c = F(t["coefficient"])
            assert c and (z == ONE or z in header[9:])
            if t["role"] == "polynomial":
                i = int(t["column"])
                v = i, b.T[i] - int(t["J_power"])
                assert v not in P[z] and 0 <= v[1] <= b.T[i] and not u
                P[z][v] = c
            elif t["role"] == "response":
                assert u in responses and u not in K[z]
                K[z][u] = c
            else:
                assert t["role"] == "origin" and z == ONE and c == 1 and not has_origin
                has_origin = True
        assert has_origin
        n = 0
        common = 0
        for index, z in enumerate([ONE, *header[9:]]):
            const = z == ONE
            part = base.copy() if const else [Poly([]) for d in b.D]
            for u, t in K[z].items():
                for d in b.D:
                    part[d] = part[d] + responses[u][d] * rat(t)
            f = inv.expand(P[z], M if const else None)
            for (d, j), value in f.items():
                if j < 0:
                    assert not value
                    continue
                if (d, j) not in expected:
                    continue
                if const:
                    if j - b.off[d] > lo:
                        # Beyond the common jet test the change from the supplied origin.
                        value = b0[d, j] + value - oldP[d, j]
                    else:
                        common += 1
                v = expected[d, j][6 if const else 8 + index]
                assert value + frac(part[d][j]) == v, (k, r, mode, z, d, j)
                n += 1
        assert n == len(expected) * (len(header) - 8)
        checks.append(
            [
                X,
                r,
                mode,
                len(expected),
                len(header) - 9,
                common,
                len(expected) - common,
                len(M),
                nold,
                n,
            ]
        )
        print(
            X,
            r,
            mode,
            "checked",
            n,
            "entries",
            round(perf_counter() - t0, 2),
            flush=True,
        )
    write(
        out / f"r{r}_longer_reexpansion.csv",
        "X r mode rows parameters common_origin beyond_common moments old_moments terms_checked",
        checks,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("k", type=int, nargs="+", choices=[2, 3, 5])
    p.add_argument("--r", type=int, nargs="+", choices=[4, 5], default=[4, 5])
    p.add_argument("--form-source", type=Path)
    p.add_argument("--dest", type=Path)
    p.add_argument(
        "--bands", help="Path to the compiled three-charge summation library"
    )
    a = p.parse_args()
    for k in a.k:
        for r in a.r:
            verify(k, r, a.form_source, a.dest, a.bands)
