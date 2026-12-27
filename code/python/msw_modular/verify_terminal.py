"""Check the ordinary and complementary cutoffs separately."""

import argparse
from collections import defaultdict
from math import ceil
from pathlib import Path

from common import F, key, name, read
from incidence import P
from restricted import folder
from surface_flags import reverse
from verify_paired import inspect
from verify_sections import certify, data

TOTAL = {2: (1, 1, 32, 42), 5: (2, 3, 80, 175)}


def previous(k, src, tag):
    rows = read(src / f"{tag}_previous.csv")
    for t in rows:
        r, d, _ = key(t)
        h = ceil(F((r - 1) * (k * r - 2 * d), 2 * r)) - 1
        dep = int(t["layer"])
        if t.get("side", "complement") == "complement":
            q, x, v = k * r - d, dep, h + dep
        else:
            q, x, v = d, h + dep, dep - 1
        n = q + x
        assert int(t["degree"]) == n and int(t["cut"]) == v
        cost = r * x + P(k, q) - P(k, n) - P(k, x)
        b = int(t["loss"]) - cost
        u = int(t["unique_cut"])
        assert b == int(t["budget"]) and 0 <= u <= v and 2 * u < n - k
        assert (
            int(t["upper"]) < int(t["target"]) == P(k, n) - b
            and int(t["min_flag_width"]) > 0
        )
        assert all(reverse(k, n, i, u, ideal=True) for i in range(b + 1))
    return len(rows)


def run(k, src):
    tag = "terminal_axes"
    inspect(k, src, tag, TOTAL)
    if k == 2:
        assert previous(k, src, "split_axes") == 4
    assert previous(k, src, tag) == TOTAL[k][0]
    expected = set()
    levels = {}
    for t in read(src / "terminal_axes_polar.csv"):
        r, d, j = key(t)
        h = ceil(F((r - 1) * (k * r - 2 * d), 2 * r)) - 1
        n = int(t["layers"])
        assert n >= 2 and int(t["first_layers"]) == n
        levels[r, d, j] = n
        for level in range(1, n + 1):
            expected.add((r, d, j, level, "ordinary", h + level, level - 1))
            if level < n:
                expected.add((r, d, j, level, "complement", level, h + level))
    for t in read(src / "terminal_axes_pairs.csv"):
        expected.remove(
            (*key(t), int(t["layer"]), t["side"], int(t["x"]), int(t["cut"]))
        )
    assert not expected
    required = set()
    for t in read(src / "terminal_axes_tests.csv"):
        n = levels[key(t)]
        tag = t["test"]
        if tag.endswith("_restriction"):
            required.add(data(t))
        if tag in ("proper_lift", "kernel_lift"):
            raise ValueError("Check lift depths separately")
        if tag in ("line_complement", "extra_complement"):
            assert int(t["y"]) < n
        if tag == "full_high":
            assert int(t["residual"]) == n - 1

    def level(z):
        return levels[z[:3]] - int(z[4] == "proper_restriction")

    proved = set()
    for t in read(src / "terminal_axes_choices.csv"):
        z = data(t)
        proved.add(z)
        r, d, _ = key(t)
        h = ceil(F((r - 1) * (k * r - 2 * d), 2 * r)) - 1
        stop = level(z) + (h if z[4] == "kernel_restriction" else 0)
        assert int(t["degree"]) <= int(t["cutoff"]) == stop
    sections = defaultdict(list)
    for t in read(src / "terminal_axes_sections.csv"):
        sections[data(t)].append(t)
    for z, rows in sections.items():
        assert z not in proved
        certify(k, z, rows, level(z), True)
        proved.add(z)
    assert proved == required
    print(
        name(k),
        len(proved),
        "restriction tests",
        len(levels),
        "positions including checks",
        flush=True,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--dest", type=Path)
    p.add_argument("--k", type=int, nargs="+", choices=(2, 5), default=(2, 5))
    args = p.parse_args()
    for k in args.k:
        run(k, folder(name(k)) if args.dest is None else args.dest / name(k))
