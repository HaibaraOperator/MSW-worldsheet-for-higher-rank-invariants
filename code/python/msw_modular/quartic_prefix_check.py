"""Check the two rank-four calculations and the exact changes to both polar tables."""

import argparse
from collections import defaultdict
from functools import cache
from itertools import pairwise, product
from math import comb
from pathlib import Path

# isort: off
from common import F, name, key, read, write
from restricted import folder
from quartic_prefix import STEM, CASES, curves
from index_check import changes
from geometry import points, lines, MODELS, P, m


def cubic_euler(mark):
    """Recover the second Taylor coefficient at 1 by integer differences."""

    def numerator(q):
        @cache
        def G(n, j):
            if not 0 <= j <= n:
                return 0
            if not j:
                return 1
            return G(n - 1, j - 1) + q**j * G(n - 1, j)

        def p(n):
            return G(n, 1)

        total = 0
        for b in range(1, 4):
            for v in range(mark + 1):
                base = G(3, b) - G(2, b) if v else G(3 - mark, b)
                z = 4 * b - v
                bad = p(b - v) * p(4) + (p(b) - p(b - v)) * p(3)
                total += (
                    base
                    * (G(z, 2) - bad * p(z - 1))
                    * q ** comb(3 - b, 2)
                    * (-1) ** (3 - b)
                )
        return total * p(3) ** mark

    # degree <=25. Divide by (q-1)^2, then extrapolate to q=1.
    # PGL3/(q-1)^2 at 1 equals 3!.
    assert numerator(1) == 0
    row = []
    for x in range(1, 29):
        n, v = divmod(numerator(x + 1), x * x)
        assert v == 0
        row.append(n)
    first = 0
    for t in range(25):
        first += (-1) ** t * row[0]
        row = [b - a for a, b in pairwise(row)]
    assert not any(row) and first % 6 == 0
    return first // 6


@cache
def vectors(s, g):
    """Direct convolution of full cyclic lists on the triple cover."""
    N = 3 * s
    B = [sum(0 <= j - 2 * a < s for a in range(3)) for j in range(s + 4)]
    C = [sum(0 <= j - a < s for a in range(6)) for j in range(s + 5)]
    assert sum(B) == N and sum(C) == 2 * N
    A = []
    for v in product(*[range(b + 1) for b in B]):
        if v[0] != 1:
            continue
        L = [a + b for a, b in zip((0, *v), (*v, 0), strict=True)]
        if all(L[j] * C[j + 1] >= L[j + 1] * C[j] for j in range(len(C) - 1)):
            A.append(v)
    W = {(0,) * len(B)}
    for t in range(g):
        W = {
            tuple(a + b for a, b in zip(U, V, strict=True))
            for U in W
            for V in A
            if sum(U) + sum(V) <= N - g + t + 1
        }
    return {v for v in W if sum(v) == N}


def inspect(src):
    Q = read(src / (STEM + "_prefix.csv"))
    data = defaultdict(set)
    for t in read(src / (STEM + "_growth.csv")):
        v = tuple(map(int, t["weighted"].split()))
        L = tuple(map(int, t["unweighted"].split()))
        assert L == tuple(a + b for a, b in zip((0, *v), (*v, 0), strict=True))
        assert L[2:4] == (3, 4) and int(t["step"]) == 2
        assert sum(L[:2]) - 3 == int(t["invariant_rank"]) in (2, 4)
        data[t["trial"]].add(v)
    assert len(data) == len(Q) == 5
    for q in Q:
        h = tuple(tuple(map(int, y.split("/"))) for y in q["rank_degree"].split())
        if q["direction"] == "dual":
            h = tuple((r, -7 * r - p) for r, p in reversed(h))
        g, z = h[0]
        assert int(q["blocks"]) == 1 and int(q["prefix_rank"]) == g
        target = F(sum(p for r, p in h), 12)
        a = F(z, g)
        trial = set()
        for s in range(1, 5):
            for v in vectors(s, g):
                if any(
                    sum(v[: j + 1]) > sum(r for r, p in h if p >= (a - j) * r)
                    for j in range(len(v))
                ):
                    continue
                if -sum(((j - a) * x) // 1 for j, x in enumerate(v)) <= 3 * s * target:
                    trial.add(v)
        assert trial == data[q["trial"]] and len(trial) == int(q["admissible"])


def verify(k, src, out):
    d, i = CASES[k]
    if k == 3:
        inspect(src)
    B = curves(k, src, False)
    n = MODELS[k][2]
    v = m(k, 4) - 4 * d + P(k, d)
    rows = []
    for row in read(src / (STEM + "_checks.csv")):
        l = int(row["loss"])
        ordinary = 0
        for x in range(3):
            f = 4 * x + P(k, d) - P(k, x) - P(k, d + x)
            if f > l:
                continue
            poly = sum(
                B[x, b] * B[x + d, c] * points(n, l - f - b - c)
                for b in range(l - f + 1)
                for c in range(l - f - b + 1)
            )
            ordinary += (-1) ** (v - f - 1) * (v - l - 4 * x) * poly
        assert ordinary == int(row["ordinary"])
        if l < 3:
            high = alt = 0
        elif k == 2:
            all_pairs = comb(7, 2)
            deleted = 2 * comb(4, 2) + 2
            high = 19 * lines(k) * all_pairs
            alt = 19 * lines(k) * (all_pairs - deleted)
            assert int(row["residual"]) == -lines(k) * all_pairs
        elif l == 3:
            high = alt = 25 * cubic_euler(0)
        else:
            high = alt = 24 * n * cubic_euler(1)
            assert int(row["residual"]) == -n * (cubic_euler(1) - cubic_euler(0))
        assert high == int(row["opposite"]) and ordinary + high == int(row["Omega"])
        if l == i:
            rows.append(
                (
                    name(k),
                    *key(row),
                    ordinary,
                    alt,
                    high - alt,
                    ordinary + alt,
                    ordinary + high,
                )
            )
    assert len(rows) == 1
    (t,) = read(src / (STEM + ".csv"))
    assert int(t["Omega"]) == rows[0][-1]
    write(
        out / (STEM + "_alternatives.csv"),
        "X r d j ordinary opposite_without_octic_boundary octic_boundary subtotal Omega",
        rows,
    )
    print("Independent checks", rows[0])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--before", required=True, type=Path)
    p.add_argument("--after", type=Path)
    p.add_argument("--dest", type=Path)
    a = p.parse_args()
    for k in CASES:
        X = name(k)
        src = folder(X)
        out = src if a.dest is None else a.dest / X
        out.mkdir(parents=True, exist_ok=True)
        verify(k, src, out)
        changes(
            k, src, STEM, a.before / X, src if a.after is None else a.after / X, out
        )
