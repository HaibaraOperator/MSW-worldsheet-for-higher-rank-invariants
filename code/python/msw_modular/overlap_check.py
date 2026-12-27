"""Independent fibre counts, mark enumeration, and polar transitions for QUADRIC_OVERLAP.md."""

import argparse
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path

# isort: off
from common import F, read, name
from incidence import MODELS
from lift import P, m
from neutral_frames import factors
from pencil_check import check

STEM = "quadric_overlap"


def audit(k, src):
    old = factors(k, src, False)
    p = [1, 0, 0, 0, 0]
    for a in range(1, 5):
        for _ in range(-a * MODELS[k][2]):
            for r in range(4, a - 1, -1):
                p[r] -= p[r - a]
    marks = Counter()
    terms = defaultdict(set)
    for row in read(src / f"{STEM}_marks.csv"):
        n, i, t, j, r, v, l, h, z = map(int, list(row.values())[1:])
        assert n + t == 4 * k and i - j == n - 2 * k and r + l == j
        assert v == old[t, r] and h == p[l] and v * h == z
        assert r not in terms[n, i]
        terms[n, i].add(r)
        marks[n, i] += z
    weight = {}
    for row in read(src / f"{STEM}_weights.csv"):
        n, i, l, x, f, c, d, g, h = map(int, list(row.values())[1:10])
        assert f == n - 2 * k and f + c == i and l == x == 0 and d == 4 * k - n
        assert h == m(k, 2) + P(k, n) - i - 2 * n
        u = (-1) ** (f + h + c - 1) * F(row["index"]) * h
        assert u == F(row["projective"])
        weight[n, i] = u + F(row["pairs"])
        assert weight[n, i] == int(row["coefficient"])
    results = {}
    for row in read(src / f"{STEM}_balance.csv"):
        n, i, t, j, h, w, s, b, T, a, d = map(int, list(row.values())[1:-1])
        assert t == 4 * k - n and j == i + 2 * k - n and s == marks[n, i]
        assert terms[n, i] == set(range(j + 1))
        assert h == m(k, 2) - 2 * t + P(k, t) - j
        for rank in (h, h + 1):
            flags = sum(1 for r in range(rank) for x in range(h))
            pencils = sum(1 for _ in combinations(range(rank), 2))
            assert (-1) ** n * s * (flags - pencils) == b
            if rank == h:
                assert a == (-1) ** n * s * pencils
        assert T == w - b and d == T - a
        if row["status"] == "control":
            assert d == 0 and (n, i) not in weight
        else:
            assert w == weight[n, i]
            results[n, i] = T
    assert set(weight) == set(results)
    values = {}
    for row in read(src / f"{STEM}.csv"):
        n, i, H, Q, D, C, g, B = map(int, list(row.values())[1:-1])
        assert not g and not D and row["status"] == "new"
        assert Q == weight[n, i] and B == H + Q + C == H + results[n, i]
        values[n, i] = B
    assert values == {
        (int(t["degree"]), int(t["loss"])): int(t["coefficient"])
        for t in read(src / f"{STEM}_terms.csv")
        if not t["factor"]
    }
    assert set(values) == set(results)
    assert not list(read(src / f"{STEM}_gv_terms.csv"))
    checked = set()
    for row in read(src / f"{STEM}_checks.csv"):
        n, i, v, b, d = map(int, list(row.values())[1:])
        assert v == values[n, i] == b and d == 0
        checked.add((n, i))
    assert checked == set(values)
    print(
        name(k),
        len(values),
        "new,",
        len(marks) - len(values),
        "earlier pencil tests",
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
