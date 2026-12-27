"""Check the auxiliary map and section ledgers without the depth search."""

import argparse
from collections import Counter
from functools import cache
from math import floor
from pathlib import Path

# isort: off
from common import F, key, lead, name, read
from incidence import P, support
from geometry import m
from lift import raw_maps
from restricted import folder
from verify_sections import main as sections
from surface_test import torsion
from hyperplane_rank2 import bound
from twist_ideal import certificate

TOTAL = {2: (14, 44, 685, 723), 3: (21, 69, 1062, 1392), 5: (26, 66, 1014, 2002)}


def record(t):
    return (*key(t), int(t["loss"]), int(t["a"]), int(t["t"]), int(t["v"]))


def table(src, tag, suffix, detail=False):
    data = {}
    for t in read(src / f"{tag}_{suffix}.csv"):
        u = record(t)
        if detail:
            u = (*u, int(t["x"]), int(t["y"]))
        assert u not in data
        data[u] = t
    return data


@cache
def cap(k, s, be, p, strict):
    """Use the unshifted extension and all ideal degrees."""
    if not s:
        assert p.denominator == 1
        return P(k, int(p))
    bounds = []
    for x in range(floor(p) + 1):
        T = torsion(k, s, be, p - x)
        if T is None:
            continue
        v = T + P(k, x)
        if s == 1 and be < -1:
            v = min(v, bound(k, be, x, p, strict))
        bounds.append(v)
    return max(bounds)


def inspect(k, src, tag="paired_axes", totals=TOTAL):
    tests = table(src, tag, "maps")
    details = table(src, tag, "tilt", True)
    base = read(src / f"{tag}_polar.csv")
    old = sum(t["status"] == "check" for t in base)
    assert (old, len(base) - old, len(tests), len(details)) == totals[k]
    tally = Counter()
    for t in base:
        r, d, j = key(t)
        i = int(t["loss"])
        assert F(t["q_power"]) == lead(k, r, d) + j < 0
        maps = raw_maps(k, r, d, i, F(0))
        assert maps
        for degree, a, s, top, L, R in maps:
            v = r - top
            assert degree == 1
            if (a, s, v) in ((0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)):
                continue
            u = r, d, j, i, a, s, v
            z = tests.pop(u)
            assert (F(z["L"]), F(z["R"])) == (L, R)
            c = top - s
            be = F(d, k * r) - F(r, 2) - a
            dual = -c - be
            assert c > 0 and s + v <= 3 and R - L == k * c * (be + F(c, 2))
            ell = a + s
            assert int(z["ell"]) == ell and int(z["e"]) == d - k * r * ell
            assert F(z["h_positive"]) == s - be and F(z["h_reflected"]) == v - dual
            frac = (k * s * (be + F(s, 2))) % 1
            target = (
                support(k, r, d) - i - a * (d - F(k * r * r, 2)) + F(k * r * a * a, 2)
            )
            nums = Counter()
            gaps = []
            seen = []
            for p0 in range(floor(L - frac) + 1):
                p = p0 + frac
                q = R - L + p
                if q < 0:
                    continue
                assert q <= R
                x = p - k * s * (be - F(s, 2))
                y = q - k * v * (dual - F(v, 2))
                assert y - x == d - k * r * ell and x.denominator == 1
                x, y = int(x), int(y)
                assert 0 <= min(x, y) <= max(x, y) <= 18 * k
                seen.append(x)
                A = cap(k, s, be, p, True)
                B = cap(k, v, dual, q, False)
                gap = (
                    target
                    - A
                    - B
                    - m(k, c)
                    - c * (k * dual * v - q)
                    - F(k * c * c * v, 2)
                )
                assert gap.denominator == 1
                if gap > 0:
                    nums["ordinary"] += 1
                    gaps.append(gap)
                    continue
                line = details.pop((*u, x, y))
                a0 = A + s * x - (m(k, s) if s else 0)
                b0 = B + v * y - (m(k, v) if v else 0)
                assert [a0, b0, a0 + b0 + gap] == [
                    int(line[w]) for w in ("A", "B", "total")
                ]
                if line["side"] == "positive":
                    h, tau, n, M = s - be, s, x, a0 + gap
                else:
                    assert line["side"] == "reflected"
                    h, tau, n, M = v - dual, v, y, b0 + gap
                assert [h, tau, n, M] == [F(line[w]) for w in ("h", "s", "n", "M")]
                b, Q, first, second, reason = certificate(k, n, h, M, tau)
                assert (
                    b > tau and b < h and Q > (b % 1) * (-b % 1) and 2 * b * n < 3 * M
                )
                assert b == F(line["u"]) and Q == F(line["Q"])
                assert (
                    reason == line["result"] == "excluded" and line["sections"] == "0"
                )
                for w, rows in (("one", first), ("two", second)):
                    assert int(line["rank_" + w]) == len(rows)
                    assert all(row[-1] < M for row in rows)
                    assert line["max_" + w] == str(
                        max((t[-1] for t in rows), default="")
                    )
                nums[line["side"]] += 1
            assert seen == list(range(int(z["min_x"]), int(z["max_x"]) + 1))
            for w in ("ordinary", "empty", "positive", "reflected", "cut"):
                assert nums[w] == int(z[w])
            assert z["min_direct_gap"] == str(min(gaps, default=""))
            tally.update(nums)
    assert not tests and not details
    print(name(k), totals[k], tally, flush=True)


def run(k, src):
    inspect(k, src)
    sections(k, src, "paired_axes")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--dest", type=Path)
    p.add_argument("--k", nargs="+", type=int, choices=(2, 3, 5), default=(2, 3, 5))
    a = p.parse_args()
    for k in a.k:
        run(k, folder(name(k)) if a.dest is None else a.dest / name(k))
