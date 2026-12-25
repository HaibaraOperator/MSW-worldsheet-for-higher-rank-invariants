"""Additional coefficients of the affine origin for checks of higher-rank periods."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import cache

import reconstruct as a
from readback import low_family

import verify as v


def make(job):
    k, n = job
    a.fast_products()
    a.two.hurwitz12 = cache(a.two.hurwitz12)
    a.two.hecke24 = cache(a.two.hecke24)
    root = a.ROOT.parent / "basis"
    name = v.MODELS[k][0]
    folder = root / name
    h = v.primitive.expand(k, n)
    f = folder / f"modular_form_{name}.csv"
    sol = v.expressions(f, k, 2)
    info, dirs = low_family(k, folder)
    _, c, vals = v.rank_three.affine(k, n, h, sol, info, dirs)
    assert c == v.expressions(f, k, 3)
    known = v.read(folder / f"{name}_r3_j100.csv")
    for line, actual in zip(known, [t for t in vals if t[4] <= 100], strict=True):
        assert list(line.values()) == list(map(str, actual))
    a.save(
        root / "extra" / f"{name}_r3_j{n}.csv",
        "X r d mu j q_power bar_Omega multicover Omega",
        (t[:9] for t in vals),
    )
    if n > 100:
        a.save(
            folder / f"{name}_r3_extended.csv",
            " ".join(known[0]),
            (t for t in vals if 100 < t[4] <= n),
        )
    return name, len(vals)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--n", type=int, default=200)
    p.add_argument("--k", type=int, nargs="+", choices=(2, 3, 5), default=[2, 3, 5])
    args = p.parse_args()
    n = args.n
    assert n >= 100
    (a.ROOT.parent / "basis" / "extra").mkdir(parents=True, exist_ok=True)
    with ProcessPoolExecutor(len(args.k)) as pool:
        for res in pool.map(make, [(k, n) for k in args.k]):
            print(res, flush=True)
