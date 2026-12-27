"""Verify both the ordinary and tilted bounds from the recorded rank-two trials."""

import argparse
from collections import Counter, defaultdict
from math import floor
from pathlib import Path

# isort: off
from common import F, key, read, name
from incidence import support, P
from geometry import m, start
from restricted import folder
from verify_filtered import verify_side
from bounds import refined_ch2


def char(k, r):
    return k * refined_ch2(k, r, 1)


def verify_even(k, t):
    value = P(k, t)
    assert all(P(k, a) + P(k, t - a) <= value for a in range(t + 1))
    assert P(k, t + k) == value + t + k
    n = 1 + value + 2 * m(k, 1) - t
    assert n > 0
    assert k * refined_ch2(k, n + 2, 2) < k - t
    for a in range(2, n + 1):
        if a <= n + 2 - a:
            assert char(k, a) + char(k, n + 2 - a) < k - t
    return value


def verify(k, src):
    rows = read(src / "ordinary_axes_chern.csv")
    counts = Counter()
    tried = defaultdict(set)
    expected = {}
    for row in rows:
        r, d, j = key(row)
        assert row["a"] == "-2"
        x, y, i = map(int, (row["x"], row["y"], row["loss"]))
        b = F(d, k * r) - F(r, 2)
        q = F(r * r, 4) - 6 * (start(k, r, d) + i) / (k * r)
        c = (k + 1) // 2
        a0 = k
        c0 = 9 * k if r == 4 else F(25 * k, 2) - c
        L = a0 + k * (2 * b + b * b - q)
        R = c0 + k * ((r + 2) * b + b * b - q)
        assert L == F(row["L"]) and R == F(row["R"]) and L - x == R - y
        assert q > 0
        assert b >= -2 or q > (-2 - b) ** 2
        assert b <= 2 - r or q > (2 - r - b) ** 2
        p = (L - x) / k
        expected[r, d, j] = {u for u in range(floor(L) + 1) if u >= L - R}
        assert x not in tried[r, d, j]
        tried[r, d, j].add(x)
        A = verify_side(k, r, d, i, 1, 2, -2, p)[0]
        B = verify_side(k, r, d, i, -1, -2, r + 2, p)[0]
        assert row["tilt_positive"] == ("" if A is None else str(A))
        assert row["tilt_negative"] == ("" if B is None else str(B))
        reason = row["reason"]
        goal = support(k, r, d) - i
        counts[reason] += 1
        assert int(row["target"]) == goal
        if reason != "tilt":
            assert A + B >= goal
            if A != int(row["positive"]):
                A = verify_even(k, x) + x - 2 * m(k, 1)
            assert int(row["positive"]) == A
            if r == 4:
                assert reason == "even"
                B = min(B, 2 * m(k, 3) + verify_even(k, y) - 3 * y)
            else:
                assert F(k, 2) - char(k, 2) == c and F(k, 2) - char(k, 3) > c
                assert 2 * P(k, c) < c < 2 * m(k, 1)
                if y == 0:
                    assert reason == "odd_genus" and row["negative"] == row["gap"] == ""
                    continue
                assert reason == "odd" and y == 1
                assert F(k, 2) - char(k, 4) > c + 1 and c + 1 < 2 * (m(k, 1) - 1)
                B = min(B, m(k, 3) + m(k, 4) + P(k, c + 1) - 4 * (c + 1))
        if None not in (A, B):
            assert B == int(row["negative"])
            assert goal - A - B == int(row["gap"]) > 0
    assert tried == expected
    for row in read(src / "ordinary_axes_polar.csv"):
        if row["status"] != "check":
            assert key(row) in tried
    print(name(k), len(tried), counts, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--dest", type=Path)
    a = p.parse_args()
    for k in (2, 3, 5):
        verify(k, folder(name(k)) if a.dest is None else a.dest / name(k))
