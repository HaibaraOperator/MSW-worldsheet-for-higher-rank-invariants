"""Read specialized expressions and expand them again at the published precision."""

import sys
from concurrent.futures import ProcessPoolExecutor
from functools import cache
from pathlib import Path

import reconstruct as a

import verify as v


def low_family(k, folder):
    info = v.data(k, 3)
    directions = v.rank3(k, info)
    M, inv, known, free, dep, C = info
    known = dict(known)
    free = list(free)
    for path in (folder / "low_pencils.csv", folder / "marked_cubic.csv"):
        if not path.exists():
            continue
        for rec in v.read(path):
            if rec["r"] == "3":
                d, j = int(rec["d"]), int(rec["j"])
                free.remove((d, j))
                known[d, j] = v.Q(rec["bar_Omega"])
                del directions[f"u_{d}_{j}"]
    return (M, inv, known, free, dep, C), directions


def check(job):
    k, base = job
    a.fast_products()
    a.two.hurwitz12 = cache(a.two.hurwitz12)
    a.two.hecke24 = cache(a.two.hecke24)
    name = v.MODELS[k][0]
    folder = base / name
    form = folder / f"modular_form_{name}.csv"
    h = v.primitive.expand(k, 1000)
    for r in (1, 2, 3):
        sol = v.expressions(form, k, r)
        n = 100 if r == 3 else 1000
        if r <= 2:
            assert set(sol) == {"constant"}
            vals = a.series(k, r, sol, n, h)
            if r == 1:
                assert sol["constant"] == v.primitive.fit(k)
            sol2 = sol
        else:
            info, directions = low_family(k, folder)
            _, expected, vals = v.rank_three.affine(k, n, h, sol2, info, directions)
            assert expected == sol
        for rec, actual in zip(
            v.read(folder / f"{name}_r{r}_j{n}.csv"), vals, strict=True
        ):
            if r < 3:
                assert actual[-3:] == (0, 0, 0)
                actual = actual[:-3]
            assert list(rec.values()) == list(map(str, actual)), (
                name,
                r,
                rec["d"],
                rec["j"],
            )
    return name


if __name__ == "__main__":
    base = Path(sys.argv[1]) if len(sys.argv) > 1 else a.ROOT.parent / "basis"
    with ProcessPoolExecutor(3) as pool:
        for x in pool.map(check, [(k, base) for k in (5, 3, 2)]):
            print(x, "specialized files verified")
