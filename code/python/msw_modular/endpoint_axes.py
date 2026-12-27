"""Endpoint twists of a hyperplane restriction. See ENDPOINT_AXES.md."""

import argparse
from pathlib import Path

from common import read
from paired_axes import frontier as earlier
from paired_axes import run as build


def frontier(k, src):
    prev = {
        (int(t["r"]), int(t["d"])): (int(t["first_untested_loss"]), int(t["layers"]))
        for t in read(src / "paired_axes_sectors.csv")
    }
    for r, d, j, i, h in earlier(k, src):
        yield r, d, j, *prev.get((r, d), (i, h))


def run(k, dest=None, gv=False):
    build(
        k,
        dest,
        gv,
        tag="endpoint_axes",
        source=frontier,
        more=("paired_axes",),
        endpoint=True,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--dest", type=Path)
    p.add_argument("--k", type=int, nargs="+", choices=(2, 3, 5), default=(2, 3, 5))
    p.add_argument("--gv", action="store_true")
    a = p.parse_args()
    for k in a.k:
        run(k, a.dest, a.gv)
