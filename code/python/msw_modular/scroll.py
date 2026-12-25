"""Fixed-polynomial calculation at the degree-15 threshold on X5.

This is conditional on the local identifications in SCROLL.md. The two
smaller-degree comparisons are read only after evaluating the formula.
"""

import sys
from collections import Counter
from itertools import combinations, combinations_with_replacement
from math import ceil, comb, floor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "fixed_msw"))
from bounds import tail
from coefficients import planar, prim
from geometry import P, lines, m, sign, start, support

from common import ROOT, F, covers, inputs, lead, name, read, write
from incidence import evaluate, seed, signatures
from read_shared import at, load


def nets(s):
    # A fixed triple of quadrics is monomial. The rank of multiplication
    # by the variables is the number of distinct cubic multiples.
    result = Counter()
    for t in combinations(combinations_with_replacement(range(s), 2), 3):
        if set.intersection(*map(set, t)):
            continue
        cubic = {tuple(sorted((*h, i))) for h in t for i in range(s)}
        if 3 * s - len(cubic) == 2:
            result[len(set.union(*map(set, t))), sum(x == y for x, y in t)] += 1
    assert result == {
        (2, 2): comb(s, 2),
        (3, 0): comb(s, 3),
        (3, 1): 6 * comb(s, 3),
        (4, 0): 12 * comb(s, 4),
    }
    flags = s * comb(s - 1, 2)
    return sum(result.values()), flags


def thresholds(k):
    d = 3 * k
    i = k
    A = d - k
    e = lambda x: start(k, 1, x % k)
    target = P(k, d) - i
    minimum = start(k, 2, k)
    assert F(2 * d, 2) + F(d * d, 4 * k) - target == minimum
    assert e(A) + i + F(k, 4) - F(A * A, 4 * k) == minimum
    slopes = [
        e(x) + e(A - x) + F(x * (A - x), k) - e(A) for x in range(1, ceil(F(A, 2)))
    ]
    assert [x for x, a in enumerate(slopes, 1) if a <= i] == ([1] if k == 5 else [])
    if k == 5:
        assert max(P(k, x) + P(k, d - x) for x in range(1, d)) == 24 < target
        assert [
            (j - 1) * d - m(k, j - 1) + tail(k, d, j, d - 1) for j in range(3, 7)
        ] == [23, 13, -9, -50]
        assert [P(k, x) + x + P(k, d - x) for x in range(1, k)] == [25, 22, 21, 22]
        assert slopes == [5, 8, 9, 8] and target == 25
    s = m(k, 1)
    a, b = nets(s)
    dim = 6 * s - (9 + 4 - 1)
    assert dim % 2 == 0
    pair = 0
    if k == 5:
        chi = m(k, 1) + k * 2 * 3 // 2 + 1 - 5
        pair = (chi - 1) * (s - 2) * lines(k) ** 2
    ordinary = planar(k, d, i)[i]
    result = ordinary + sign(i) * (a + b + pair)
    return (name(k), d, i, ordinary, a, b, pair, sign(i), result)


def main():
    src = ROOT / "basis" / "X5"
    t = [thresholds(k) for k in (5, 3, 2)]
    for k, row in zip((3, 2), t[1:], strict=True):
        [ref] = [
            z
            for z in read(src.parent / name(k) / "bmt_seeds.csv")
            if int(z["d"]) == 3 * k and int(z["loss"]) == k
        ]
        assert row[-1] == int(ref["B"])
    k, r, d, i = 5, 10, 15, 5
    j = floor(start(k, r, d)) + i
    known = inputs(k)
    B, _, _ = seed(k, d, known)
    L = m(k, 1) + P(k, d) - d
    assert [B[d, c] for c in range(i)] == planar(k, d, i - 1)
    assert L == 20 and t[0][3] == -(L - i) * prim(k)[0][i]
    assert (r, d, j) not in known and (d, i) not in B
    B[d, i] = t[0][-1]
    sig = signatures(k, r, d, i)
    assert sig == (("full", 0, d, 0, 0),)
    omega, parts = evaluate(k, r, d, i, sig, B)
    assert not list(covers(k, r, d, j)) and parts[0][-2] == support(k, r, d) - i
    p = f"u_{r}_{d}_{j}"
    z = f"b_{d}_{i}"
    pivots, rows = load(src)
    assert (z, p, support(k, r, d) - i) in pivots
    assert at(rows[p], {z: B[d, i]}) == omega
    assert [a for a, w in rows.items() if all(b == z for key, c in w for b in key)] == [
        p
    ]
    print(t, parts, flush=True)
    write(
        src / "scroll_checks.csv",
        "X d loss ordinary nets boundary line_pairs sign B",
        t,
    )
    write(
        src / "scroll.csv",
        "X r d j loss q_power curve B parameter width bar_Omega multicover Omega flag",
        [
            (
                name(k),
                r,
                d,
                j,
                i,
                lead(k, r, d) + j,
                z,
                B[d, i],
                p,
                support(k, r, d) - i,
                omega,
                0,
                omega,
                "SC",
            )
        ],
    )


if __name__ == "__main__":
    main()
