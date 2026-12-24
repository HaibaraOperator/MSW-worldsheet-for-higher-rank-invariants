import argparse
from time import perf_counter

from charges import load_kernel, pack_kernel, third
from common import ROOT, name


def generate(k, lib, shared, alt, r, depth):
    t0 = perf_counter()
    matrices = third(k, r, depth, lib, shared, alt, True)
    loc = ROOT / "basis" / "extra" / f"{name(k)}_block_{r}_{depth}_{int(alt)}.csv"
    pack_kernel(loc, matrices)
    assert tuple(load_kernel(loc)) == matrices
    print(
        name(k),
        r,
        alt,
        "written",
        loc.name,
        [len(t) for t in matrices],
        round(perf_counter() - t0, 2),
        flush=True,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--k", nargs="+", type=int, default=[2, 3, 5])
    p.add_argument("--lib", default="trace4.dll")
    p.add_argument("--bands", default="bands.dll")
    p.add_argument("--r", type=int, default=6)
    p.add_argument("--depth", type=int, default=4)
    p.add_argument("--vers", type=int, nargs="+", default=[1, 0])
    opts = p.parse_args()
    for k in opts.k:
        for a in opts.vers:
            generate(k, opts.lib, opts.bands, bool(a), opts.r, opts.depth)
