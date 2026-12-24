"""Round-trip the formula CSVs and stress-test both mock completions.

Run after reconstruct.py. Verification defaults to packaged precisions.
"""

import argparse
import csv
from fractions import Fraction as Q
from pathlib import Path

import hecke
import lattice11
import primitive
import rank_three
import triple
from geometry import MODELS, delta, limit
from reconstruct import ROOT, data, fast_products, fit, rank3, series

from basis import orders, setup


def read(path):
    with path.open(encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


def expressions(path, k, r):
    index = {v: i for i, v in enumerate(orders(k, r))}
    forms = {}
    anomalies = []
    for row in read(path):
        if int(row["r"]) != r:
            continue
        assert row["X"] == MODELS[k][0]
        if row["role"] != "homogeneous":
            anomalies.append((row["role"], Q(row["coefficient"])))
            continue
        assert int(row["eta_denominator"]) == setup(k, r)[0]
        col = index[tuple(int(row[x]) for x in ("ell", "E4", "E6"))]
        terms = forms.setdefault(row["parameter"], [Q(0)] * len(index))
        assert terms[col] == 0
        terms[col] = Q(row["coefficient"])
    assert anomalies == ([] if r == 1 else [(f"A{r}", 1)])
    return forms


def validate(k, out, n, n3, previous):
    name = MODELS[k][0]
    folder = out / name
    form = folder / f"modular_form_{name}.csv"
    h = primitive.expand(k, max(n, n3))
    for r in (1, 2):
        sol = expressions(form, k, r)
        assert sol == fit(k, r, h, data(k, r))[0]
        saved = read(folder / f"{name}_r{r}_j{n}.csv")
        for rec, actual in zip(saved, series(k, r, sol, n, h), strict=True):
            assert list(rec.values()) == list(map(str, actual))
        if r == 1 and previous:
            prev = read(previous / name / f"{name}_primitive_j1000.csv")
            for rec in prev:
                j, d = int(rec["j"]), int(rec["d"])
                if j <= n:
                    assert h[d][j] == Q(rec["bar_Omega"])
                    assert j + delta(k, 1, d) - limit(k, 1) == Q(rec["q_power"])
    sol2 = sol
    info = data(k, 3)
    directions = rank3(k, info)
    saved = read(folder / f"{name}_r3_j{n3}.csv")
    A, sol3, vals = rank_three.affine(k, n3, h, sol2, info, directions)
    assert sol3 == expressions(form, k, 3)
    for rec, actual in zip(saved, vals, strict=True):
        assert list(rec.values()) == list(map(str, actual))
    # Replace only the G21 representative with a Hecke/Jacobi solution.
    # G11 must remain matched with G111.
    assert rank_three.affine(k, n3, h, sol2, info, directions, hecke.hecke)[2] == vals
    # Change the auxiliary vector consistently in all three lattice kernels.
    lattice11.select_alternate(True)
    triple.triple.cache_clear()
    alt, alt_sol, alt_vals = rank_three.affine(k, n3, h, sol2, info, directions)
    assert alt != A and alt_sol != sol3 and alt_vals == vals
    lattice11.select_alternate(False)
    triple.triple.cache_clear()
    print(name, "all round trips and changes of representative passed", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / "data")
    parser.add_argument(
        "--previous",
        type=Path,
        help="optional prior data directory for primitive cross-check",
    )
    parser.add_argument("--grade", type=int, default=1000)
    parser.add_argument("--rank3-grade", type=int, default=32)
    parser.add_argument("--flint", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Do not use -O, which disables assertions")
    if args.flint:
        fast_products()
    hecke._test()
    for k in MODELS:
        validate(k, args.output, args.grade, args.rank3_grade, args.previous)


if __name__ == "__main__":
    main()
