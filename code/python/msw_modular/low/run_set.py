"""Reconstruct or verify all three cases in separate Python processes."""

import argparse
from functools import cache
from multiprocessing import get_context
from pathlib import Path

import reconstruct as a

import verify as v


def run(job):
    k, n, t, out, previous, check = job
    a.fast_products()
    a.two.hurwitz12 = cache(a.two.hurwitz12)
    a.two.hecke24 = cache(a.two.hecke24)
    if check:
        v.hecke._test()
        v.validate(k, out, n, t, previous)
    else:
        a.build(k, out, n, t)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output", type=Path, default=a.ROOT / "data")
    p.add_argument("--previous", type=Path)
    p.add_argument("--check", action="store_true")
    p.add_argument("--grade", type=int, default=1000)
    p.add_argument("--rank3-grade", type=int, default=100)
    args = p.parse_args()
    assert __debug__ and args.grade >= 0 and args.rank3_grade >= 11
    with get_context("spawn").Pool(3) as pool:
        pool.map(
            run,
            [
                (
                    k,
                    args.grade,
                    args.rank3_grade,
                    args.output,
                    args.previous,
                    args.check,
                )
                for k in (5, 3, 2)
            ],
        )
