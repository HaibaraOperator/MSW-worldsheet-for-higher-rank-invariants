"""Check marked counts, specializations and both polar tables in QUADRIC_INTERVAL.md."""

import argparse
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path

# isort: off
from common import F, read, name
from lift import P, m
from geometry import MODELS
from neutral_frames import factors
from pencil_check import check

STEM = "quadric_interval"


def hilbert(euler):
    # Expand the Euler product directly, truncating after the third coefficient.
    p = [1, 0, 0, 0]
    for a in range(1, 4):
        for j in range(-a * euler):
            for k in range(3, a - 1, -1):
                p[k] -= p[k - a]
    return p


def audit(k, src):
    X = name(k)
    marks = Counter()
    pieces = defaultdict(set)
    old = factors(k, src)
    p = hilbert(MODELS[k][2])
    rows = {(int(t["degree"]), int(t["loss"])): t for t in read(src / f"{STEM}.csv")}
    extra = {(n, i) for (n, i), t in rows.items() if t["status"] == "new"}
    for t in read(src / f"{STEM}_marks.csv"):
        n, i, u, j, r, b, l, h, C, space, G, w = map(int, list(t.values())[1:])
        assert n + u == 4 * k and j == i + 2 * k - n and r + l == j
        assert h == p[l] and b == old[u, r]
        assert C == m(k, 2) + (P(k, u) - r) - 2 * u - l
        assert space == len(list(combinations(range(C), 2)))
        assert G == (-1) ** n and w == G * space * b * h
        assert r not in pieces[n, i]
        pieces[n, i].add(r)
        marks[n, i] += w
    for (n, i), I in pieces.items():
        assert I == set(range(i + 2 * k - n + 1))
    for z, row in rows.items():
        assert int(row["additional"]) == marks[z]
        if row["B"]:
            assert sum(
                int(row[c])
                for c in (
                    "plane_constant",
                    "quadric_constant",
                    "nested_constant",
                    "additional",
                )
            ) == int(row["B"])
    remaining = Counter()
    for t in read(src / f"{STEM}_weights.csv"):
        n, i, l, x, f, c, d, _grade, r = map(int, list(t.values())[1:10])
        assert f + c + l == i
        assert min((n - x) % (2 * k), (x - n) % (2 * k)) == d
        assert int(t["coefficient"]) == F(t["projective"]) + F(t["pairs"])
        assert abs(F(t["index"]) * r) == abs(F(t["projective"]))
        remaining[n, i] += int(t["coefficient"]) * old[x, l]
    for z, row in rows.items():
        assert remaining[z] == int(row["quadric_constant"])
    comparisons = set()
    for t in read(src / f"{STEM}_checks.csv"):
        n, i, v, b, d = map(int, list(t.values())[1:])
        assert n > 0 and v == b and d == 0
        comparisons.add((n, i))
    assert extra <= comparisons
    assert not list(read(src / f"{STEM}_gv_terms.csv"))
    print(
        X,
        len(rows),
        "equations",
        len(extra),
        "new",
        len(marks),
        "marked",
        len(comparisons),
        "series checks",
        flush=True,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--before", type=Path)
    p.add_argument("--after", type=Path)
    p.add_argument("--dest", type=Path)
    a = p.parse_args()
    for k in (2, 3, 5):
        check(k, a.before, a.after, a.dest, STEM, audit)
