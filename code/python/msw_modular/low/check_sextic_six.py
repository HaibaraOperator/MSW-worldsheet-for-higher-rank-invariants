"""Recompute the conditional sextic series without editing the old basis."""

import sys
from functools import cache
from pathlib import Path

import reconstruct as a
from readback import low_family

import verify as v


def check(src):
    k, n = 3, 200
    a.fast_products()
    a.two.hurwitz12 = cache(a.two.hurwitz12)
    a.two.hecke24 = cache(a.two.hecke24)
    h = v.primitive.expand(k, n)
    low = v.expressions(src / "modular_form_X6.csv", k, 2)
    (M, inv, known, free, dep, C), dirs = low_family(k, src)
    for f in ("cubic_two.csv", "sextic_six.csv"):
        for rec in v.read(src / f):
            if rec["r"] != "3":
                continue
            u = int(rec["d"]), int(rec["j"])
            free.remove(u)
            known[u] = v.Q(rec["bar_Omega"])
            del dirs[rec["parameter"]]
    info = (M, inv, known, free, dep, C)
    _, sol, vals = v.rank_three.affine(k, n, h, low, info, dirs)
    assert sol == v.expressions(src / "modular_form_r3_sextic_six.csv", k, 3)
    actual = v.read(src / "X6_r3_sextic_six.csv")
    assert len(actual) == len(vals) == 1005
    for t, w in zip(actual, vals, strict=True):
        assert list(t.values()) == list(map(str, w)), (t["d"], t["j"])
    print("X6 rank 3", len(vals), "matched including", len(free), "free directions")


if __name__ == "__main__":
    base = a.ROOT.parent / "basis" / "X6"
    if not (base / "sextic_six.csv").exists():
        base = a.ROOT.parents[3] / "data" / "X6" / "modular"
    check(Path(sys.argv[1]) if len(sys.argv) > 1 else base)
