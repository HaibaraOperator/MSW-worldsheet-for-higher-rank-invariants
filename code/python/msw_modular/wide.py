"""Two-step response to changes in homogeneous rank r-2 data."""

from time import perf_counter

from common import ROOT, integral, name, write
from export import directory, found
from next_two import compute
from unequal import lattice11


def one(k, r, library, depth=0, alt=True, check=False):
    tic = perf_counter()
    lattice11.select_alternate(alt)
    targets, U, D, E, _K = compute(k, depth, True, r, library)
    if not targets:
        return []
    if check:
        v = compute(k, depth, False, r)
        assert v[:4] == (targets, U, D, E)
        print("two engines agree", k, r, flush=True)
    dest = ROOT / "basis" / "extra" / f"{name(k)}_response2_{r}_{depth}.csv"
    known = found(k)
    rows = []
    for t, row in zip(targets, E, strict=True):
        for u, val in sorted(row.items()):
            if (r - 2, *u) not in known and val:
                rows.append((r, *t, r - 2, *u, integral(val)))
    write(dest, "r d j input_r input_d input_j coefficient", rows)
    print("saved", k, r, len(rows), round(perf_counter() - tic, 2), flush=True)
    return rows


def batch(job):
    k, ranks, lib, depth, check = job
    total = 0
    merged = []
    for r in ranks:
        n = {5: 7, 6: 4}.get(r, 0) if depth is None else depth
        rows = one(k, r, lib, n, True, check and r == 5)
        merged.extend(rows)
        total += len(rows)
    if ranks == list(range(5, 11)) and depth is None:
        write(
            directory(k) / "response_two.csv",
            "r d j input_r input_d input_j coefficient",
            merged,
        )
    return total


if __name__ == "__main__":
    import argparse
    from concurrent.futures import ProcessPoolExecutor

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--k", type=int, nargs="+", default=[2, 3, 5], choices=(2, 3, 5))
    p.add_argument(
        "--rank", type=int, nargs="+", default=list(range(5, 11)), choices=range(5, 11)
    )
    p.add_argument("--depth", type=int)
    p.add_argument(
        "--lib", required=True, help="Path to the compiled bands.c shared library"
    )
    p.add_argument(
        "--check",
        action="store_true",
        help="Test rank five against the independent pure Python sum",
    )
    opt = p.parse_args()
    assert len(set(opt.k)) == len(opt.k) and (opt.depth is None or opt.depth >= 0)
    with ProcessPoolExecutor(3) as pool:
        print(
            sum(
                pool.map(
                    batch, [(k, opt.rank, opt.lib, opt.depth, opt.check) for k in opt.k]
                )
            )
        )
