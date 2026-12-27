"""Check the degree-four contributions and the X8 polar substitution."""

import argparse
from pathlib import Path

from common import read
from octic_fourth import STEM, checks, data
from pencil_check import check


def audit(k, src):
    assert k == 2
    values = data()
    assert len(checks(src, values)) == len(read(src / f"{STEM}_marks.csv"))
    total = 0
    for r in read(src / f"{STEM}_pieces.csv"):
        x, h = values.pop(r["locus"])
        assert (
            x == int(r["base"])
            and h == int(r["weight"])
            and x * h == int(r["contribution"])
        )
        total += x * h
    assert not values
    (t,) = read(src / f"{STEM}_terms.csv")
    assert (t["degree"], t["loss"], t["factor"]) == ("4", "4", "")
    assert int(t["coefficient"]) == total
    (a,) = read(src / f"{STEM}_checks.csv")
    assert total == int(a["geometry"]) == int(a["series"]) and int(a["difference"]) == 0
    print("X8", total, "verified", flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--before", type=Path)
    p.add_argument("--after", type=Path)
    p.add_argument("--dest", type=Path)
    a = p.parse_args()
    check(2, a.before, a.after, a.dest, STEM, audit)
