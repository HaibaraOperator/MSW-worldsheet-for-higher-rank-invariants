"""Finish after the last ordinary term. See SPLIT_AXES.md."""

import argparse
from pathlib import Path

from common import name, read, write
from dual_tests import limit
from filtered_axes import projected
from incidence import P
from paired_axes import run as build
from restricted import folder
from split_axes import frontier as earlier
from surface_flags import reverse


def frontier(k, src):
    prior = {
        (int(t["r"]), int(t["d"])): (int(t["first_untested_loss"]), int(t["layers"]))
        for t in read(src / "split_axes_sectors.csv")
    }
    for r, d, j, i, h in earlier(k, src):
        yield r, d, j, *prior.get((r, d), (i, h))


def selected(k, src):
    for t in frontier(k, src):
        if t[0] == 9 and t[1] in {2: (7,), 5: (18, 19)}[k]:
            yield t


def run(k, dest=None, gv=False):
    src = folder(name(k))
    out = src if dest is None else dest / name(k)
    build(
        k,
        dest,
        gv,
        tag="terminal_axes",
        source=selected,
        more=("paired_axes", "endpoint_axes", "split_axes"),
        endpoint=True,
        terminal=True,
    )
    old = {(r, d): (j, i, h) for r, d, j, i, h in selected(k, src)}
    checks = []
    for z in read(out / "terminal_axes_sectors.csv"):
        r, d, layers = map(int, (z["r"], z["d"], z["layers"]))
        j, i, h = old.pop((r, d))
        assert layers == h and j + i == int(z["first_j"])
        n = k * r - d + h
        cut = limit(k, r, d) + h
        cost = r * h + P(k, k * r - d) - P(k, n) - P(k, h)
        # Before the change of endpoint the omitted term vanishes
        # coefficient by coefficient, including degrees below the former endpoint.
        u, target, cap, width = projected(k, n, i - 1 - cost, cut)
        assert cap < target and 0 <= u <= cut and 2 * u < n - k and width > 0
        assert all(reverse(k, n, jj, u, ideal=True) for jj in range(i - cost))
        checks.append(
            (
                name(k),
                r,
                d,
                j + i - 1,
                i - 1,
                h,
                cut,
                n,
                cost,
                i - 1 - cost,
                u,
                target,
                cap,
                width,
            )
        )
    assert not old
    write(
        out / "terminal_axes_previous.csv",
        "X r d j loss layer cut degree cost budget unique_cut target upper min_flag_width",
        checks,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--dest", type=Path)
    p.add_argument("--k", type=int, nargs="+", choices=(2, 5), default=(2, 5))
    p.add_argument("--gv", action="store_true")
    args = p.parse_args()
    for k in args.k:
        run(k, args.dest, args.gv)
