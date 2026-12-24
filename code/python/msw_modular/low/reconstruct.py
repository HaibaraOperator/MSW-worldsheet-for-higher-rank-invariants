"""Build and verify the X5, X6, X8 interpolation tables with exact arithmetic.

Python >= 3.10. No network or external data. Optionally use python-flint.
"""

import argparse
import csv
from fractions import Fraction as Q
from functools import cache
from math import gcd
from pathlib import Path

import primitive as p
import rank_three as three
import rank_two as two
from geometry import MODELS

from basis import (
    delta,
    evaluate,
    exact,
    interpolate,
    limit,
    linear_combination,
    matrix,
    orders,
    setup,
    theta,
)

ROOT = Path(__file__).resolve().parent


def read(k, r):
    name = MODELS[k][0]
    rows = {}
    with (ROOT / "direct_inputs.csv").open(encoding="utf-8-sig") as f:
        for t in csv.DictReader(f):
            if t["X"] == name and int(t["r"]) == r:
                d, j = int(t["d"]), int(t["j"])
                assert Q(t["q_power"]) == j + delta(k, r, d) - limit(k, r) < 0
                assert Q(t["bar_Omega"]) == int(t["Omega"]) + Q(t["multicover"])
                assert (d, j) not in rows
                rows[d, j] = Q(t["bar_Omega"])
    return rows


def save(path, header, rows):
    with path.open("w", encoding="utf8", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def fast_products():
    from flint import fmpz_poly

    old = p.mul

    def mul(a, b):
        n = min(len(a), len(b))
        if n < 80:
            return old(a, b)
        poly = fmpz_poly(a) * fmpz_poly(b)
        return [int(poly[j]) for j in range(n)]

    p.mul = two.mul = mul


def dot(a, b):
    return sum((x * y for x, y in zip(a, b, strict=True) if x and y), Q(0))


def normalized(check, dependent):
    f = gcd(*(x for (_, j), x in check.items() if j >= 0))
    if check[dependent] < 0:
        f = -f
    return {key: Q(v, f) for key, v in check.items()}


def data(k, r):
    known = read(k, r)
    M = matrix(k, r)
    assert known.keys() <= M.keys()
    if r == 2:
        assert M == two.matrix(k)
    inv, checks = interpolate(
        M,
        known,
        (1, {5: 11, 3: 8, 2: 7}[k])
        if r == 3
        else (4, 5)
        if k == 5 and r == 2
        else None,
    )
    free = [key for key in inv if key[1] >= 0 and key not in known]
    dep = list(M.keys() - inv.keys())
    assert len(dep) == len(checks) == int(r > 1)
    assert not set(known).intersection(dep)
    C = normalized(checks[0], dep[0]) if dep else {}
    for col in zip(*[M[t] for t in C]):
        assert dot(col, C.values()) == 0
    return M, inv, known, free, dep, C


def fit(k, r, h, info):
    """Fit ordinary forms at rank one and affine holomorphic mock forms at two."""
    M, inv, known, free, dep, C = info
    A = {key: Q(0) for key in M}
    if r == 2:
        n = max(j for _, j in M)
        parts = [two.particular(k, d, n, h) for d in range(k + 1)]
        A.update({(d, j): parts[d][j] for d, j in M if j >= 0})
    params = {}
    if free:
        assert k == 5 and r == 2 and free == [(0, 5), (1, 5), (5, 5)]
        params = dict(zip(free, "xyz"))
    origin = {t: known.get(t, 0) - A[t] for t in inv}
    for d, j in free:
        origin[d, j] += two.cover(k, d, j, h)
    sol = {"constant": linear_combination(inv, origin)}
    sol.update({label: inv[t] for t, label in params.items()})
    if r == 1:
        assert orders(k, 1) == list(p.orders(k)) and sol["constant"] == p.fit(k)
    for t in inv:
        assert dot(M[t], sol["constant"]) == origin[t]
        for u, label in params.items():
            assert dot(M[t], sol[label]) == int(t == u)
    if dep:
        t = dep[0]
        val = A[t] + dot(M[t], sol["constant"])
        assert (
            sum(C.get(u, 0) * v for u, v in origin.items()) + C[t] * (val - A[t]) == 0
        )
        if k == 5:
            assert val == 679119302250
            assert [dot(M[t], sol[a]) for a in "xyz"] == [25, -34, 10]
        else:
            assert val == {3: 743628513, 2: -2697505724}[k]
    return sol, A


def rank3(k, info):
    """Compute all homogeneous directions. The base mock series is left open."""
    M, inv, known, free, dep, C = info
    assert len(free) == {5: 39, 3: 16, 2: 12}[k]
    dirs = {}
    for t in free:
        vec = inv[t]
        assert all(dot(M[u], vec) == int(t == u) for u in inv)
        assert dot(M[dep[0]], vec) == -C.get(t, 0) / C[dep[0]]
        dirs[f"u_{t[0]}_{t[1]}"] = vec
    # A single integral deformation, with a closed expression in the guide.
    L, a, b = {5: (11, 6, 1), 3: (8, 3, 1), 2: (7, 4, 0)}[k]
    N, w = setup(k, 3)
    assert 12 * L + 4 * a + 6 * b + w == Q(N - 3, 2)
    assert all(j < theta(k, 3, d, 0)[0] + L for d, j in known)
    return dirs


def formula_rows(k, r, sol):
    N, _ = setup(k, r)
    if r > 1:
        yield (MODELS[k][0], r, f"A{r}", "", "", "", "", "", 1)
    for label, v in sol.items():
        for (ell, a, b), c in zip(orders(k, r), v, strict=True):
            if c:
                yield (
                    MODELS[k][0],
                    r,
                    "homogeneous",
                    N,
                    label,
                    ell,
                    a,
                    b,
                    c,
                )


def polar_rows(k, r, info, A):
    M, _inv, known, free, _dep, C = info
    for d, j in sorted(M):
        t = (d, j)
        if j < 0:
            state = "auxiliary_zero"
        elif t in known:
            state = "direct"
        elif t in free:
            state = "free"
        else:
            state = "dependent"
        if r < 3:
            parts = [A[t], 0, 0, 0]
        elif j >= 0:
            parts = [
                A[d][z][j] if z in A[d] else 0 for z in ("constant", "x", "y", "z")
            ]
        else:
            parts = [0, 0, 0, 0]
        label = ""
        if state == "free":
            label = "xyz"[free.index(t)] if r == 2 else f"u_{d}_{j}"
        yield (
            MODELS[k][0],
            r,
            d,
            j,
            j + delta(k, r, d) - limit(k, r),
            state,
            0 if j < 0 else known.get(t, ""),
            label,
            C.get(t, 0) if C else "",
            *parts,
        )


def series(k, r, sol, n, h):
    name = MODELS[k][0]
    known = read(k, r)
    for d in range(k * r // 2 + 1):
        if r == 2:
            A = two.particular(k, d, n, h)
            terms = dict(zip(sol, evaluate(k, r, d, n, sol.values()), strict=True))
        for j in range(n + 1):
            if r == 1:
                bar = h[d][j]
                cover = 0
            else:
                bar = terms["constant"][j] + A[j]
                cover = two.cover(k, d, j, h)
            if (d, j) in known:
                assert bar == known[d, j]
            coeff = [exact(terms[z][j]) if z in sol else 0 for z in "xyz"]
            if (d, j) in known:
                assert not any(coeff)
            value = exact(bar - cover)
            yield (
                name,
                r,
                d,
                (-d) % (k * r),
                j,
                j + delta(k, r, d) - limit(k, r),
                bar,
                cover,
                value,
                *coeff,
            )


def build(k, out, n, n3):
    name = MODELS[k][0]
    directory = out / name
    directory.mkdir(parents=True, exist_ok=True)
    h = p.expand(k, max(n3, n))
    forms = []
    slots = []
    for r in (1, 2, 3):
        info = data(k, r)
        _M, _inv, known, free, dep, _C = info
        if r < 3:
            sol, A = fit(k, r, h, info)
            if r == 2:
                sol2 = sol
            save(
                directory / f"{name}_r{r}_j{n}.csv",
                "X r d mu j q_power bar_Omega_constant multicover Omega_constant x y z",
                series(k, r, sol, n, h),
            )
        else:
            A, sol, vals = three.affine(k, n3, h, sol2, info, rank3(k, info))
            save(
                directory / f"{name}_r3_j{n3}.csv",
                "X r d mu j q_power bar_Omega_constant multicover Omega_constant "
                + " ".join(list(sol)[1:]),
                vals,
            )
        forms.extend(formula_rows(k, r, sol))
        slots.extend(polar_rows(k, r, info, A))
        print(
            name,
            "rank",
            r,
            "known",
            len(known),
            "free",
            len(free),
            "dependent",
            dep,
            flush=True,
        )
    save(directory / f"modular_form_{name}.csv", FORM_HEADER, forms)
    save(
        directory / f"{name}_polar_map.csv",
        "X r d j q_power status direct_bar_Omega parameter obstruction_weight particular_constant particular_x particular_y particular_z",
        slots,
    )


FORM_HEADER = "X r role eta_denominator parameter ell E4 E6 coefficient"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--grade", type=int, default=1000)
    parser.add_argument("--rank3-grade", type=int, default=32)
    parser.add_argument("--output", type=Path, default=ROOT / "data")
    parser.add_argument(
        "--flint",
        action="store_true",
        help="use optional python-flint for polynomial products",
    )
    args = parser.parse_args()
    if args.grade < 0:
        parser.error("grade must be nonnegative")
    if args.rank3_grade < 11:
        parser.error("grade 11 is needed for the last X5 polar row at rank 3")
    if not __debug__:
        parser.error("Run without -O to keep exact arithmetic checks enabled")
    if args.flint:
        fast_products()
    two.hurwitz12 = cache(two.hurwitz12)
    two.hecke24 = cache(two.hecke24)
    for k in MODELS:
        build(k, args.output, args.grade, args.rank3_grade)


if __name__ == "__main__":
    main()
