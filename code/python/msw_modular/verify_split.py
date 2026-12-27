"""Re-enumerate the two-piece restriction test in the curve convention."""

import argparse
from collections import Counter, defaultdict
from math import ceil
from pathlib import Path

# isort: off
from incidence import P, support
from bounds import primitive_bound
from geometry import m

from common import F, key, name, read
from hyperplane_rank2 import upper
from restricted import folder
from verify_paired import inspect
from verify_sections import certify, data, surface_bound, curve_bound

TOTAL = {2: (4, 6, 116, 162), 3: (1, 1, 12, 31), 5: (1, 1, 12, 46)}


def verify(k, block, rows, depth):
    r, d, _j, i, tag, x, y = block
    assert tag == "kernel_restriction"
    D = k * r - d + y
    target = support(k, r, d) - i - m(k, r - 1) - P(k, y) + (r - 1) * y
    H = F((k * r - 2 * d) * (r - 1), 2 * r)
    slope = F(d, r) - F(k * r, 2)
    assert slope < -k and x <= H + y
    remain = {b for b in range(x + 1) if b > D + 2 * slope}
    for t in rows:
        b = int(t["b"])
        remain.remove(b)
        v = D - b - k
        low = target - P(k, b) - b + m(k, 1)
        stop = ceil(H) - 1 + depth
        assert x <= v and D <= 13 * k
        assert (v, target, low, stop) == tuple(
            int(t[w]) for w in ("v", "M", "chi", "cutoff")
        )
        slack = m(k, 1) + P(k, b) + b + upper(k, D - b) - target
        assert int(t["semistable_slack"]) == slack
        possible = []
        for w in range(x + 1):
            if (x - D + k > w - v) or 2 * w + k >= -2 * slope:
                continue
            cap = 2 * m(k, 1) + P(k, w) + P(k, v - w)
            assert cap == primitive_bound(k, -w) + primitive_bound(k, w - v)
            if cap >= low:
                possible.append(w)
        assert len(possible) == int(t["candidates"])
        if not possible:
            assert t["method"] == "empty" and not t["max_w"] and int(t["feasible"]) == 0
            continue
        w = max(possible)
        assert int(t["max_w"]) == w
        if t["method"] == "unstable":
            assert slack < 0 and all(2 * e <= v for e in possible)
            cap = ceil(F(v, 2)) - 1
        elif t["method"] == "pencil":
            assert k == 2 and v == 8 and low >= 20
            assert int(t["twist"]) == 2 and int(t["euler"]) == low - 12
            cap = 4
            direct = int(t["direct"])
            dual = int(t["dual"])
            assert low - 12 > direct + dual
            for c in possible:
                assert surface_bound(k, c - cap) <= direct
                assert surface_bound(k, c - k) + curve_bound(k, 6 - c) <= dual
        else:
            assert t["method"] == "section"
            l = int(t["twist"])
            cap = max(l * k, v + k - l * k)
            e = low + l * (k * l - D + b)
            s = surface_bound(k, l * k - v + w)
            z = surface_bound(k, (1 - l) * k + w)
            assert e > s + z
            assert (e, s, z) == tuple(int(t[f]) for f in ("euler", "direct", "dual"))
            for c in possible:
                assert e > surface_bound(k, l * k - v + c) + surface_bound(
                    k, (1 - l) * k + c
                )
        start = min(a for a in range(x, D + 1) if a > H + y) - b
        assert (start, cap) == (int(t["min_z"]), int(t["max_z"]))
        found = []
        for a in range(x, D + 1):
            z = a - b
            if a <= H + y or z > cap:
                continue
            char = primitive_bound(k, k - D + a)
            gap = min(P(k, a), P(k, b) + b + P(k, z)) + char - target
            if gap < 0:
                continue
            assert a <= stop and a > x and y <= depth
            assert 2 * (x + y) + 1 < 2 * (a + y) <= 2 * (ceil(H) - 1 + 2 * depth) + 1
            found.append((a, gap))
        assert len(found) == int(t["feasible"])
        assert (t["max_degree"], t["slack"]) == (
            tuple(map(str, max(found))) if found else ("", "")
        )
    assert not remain


def run(k, src, tag="split_axes", totals=TOTAL):
    inspect(k, src, tag, totals)
    required = {
        data(t)
        for t in read(src / f"{tag}_tests.csv")
        if t["test"].endswith("_restriction")
    }
    old = {data(t) for t in read(src / f"{tag}_choices.csv")}
    levels = {
        (int(t["r"]), int(t["d"])): int(t["layers"])
        for t in read(src / f"{tag}_sectors.csv")
    }
    for suffix, fn in (("sections", certify), ("bounds", verify)):
        rows = defaultdict(list)
        for t in read(src / f"{tag}_{suffix}.csv"):
            rows[data(t)].append(t)
        for z, L in rows.items():
            assert z not in old
            old.add(z)
            if suffix == "sections":
                fn(k, z, L, levels[z[:2]], True)
            else:
                fn(k, z, L, levels[z[:2]])
    assert old == required
    vals = {key(t) for t in read(src / f"{tag}_polar.csv") if t["status"] != "check"}
    assert vals == {t[:3] for t in rows}
    print(
        name(k),
        len(required),
        len(rows),
        Counter(t["method"] for seq in rows.values() for t in seq),
        flush=True,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--dest", type=Path)
    p.add_argument("--k", type=int, nargs="+", choices=(2, 3, 5), default=(2, 3, 5))
    args = p.parse_args()
    for k in args.k:
        run(k, folder(name(k)) if args.dest is None else args.dest / name(k))
