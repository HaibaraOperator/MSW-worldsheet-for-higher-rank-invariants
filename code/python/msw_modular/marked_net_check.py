"""Independent cell sums, vertical flags and changes in the polar tables."""

import argparse
from collections import Counter
from itertools import combinations, pairwise, product
from pathlib import Path

# isort: off
from common import name, read
from incidence import P
from geometry import MODELS, m
from pencil_check import check
from neutral_frames import factors

STEM = "marked_nets"
VERT = "vertical_nets"


def cell(n, r, q):
    return sum(
        q ** sum(j - i for i, j in enumerate(I)) for I in combinations(range(n), r)
    )


def weight(n, spaces, mode):
    # Compute the residue by exact polynomial differences at positive integers.
    def numerator(q):
        result = cell(n, 3, q)
        for z, poly in spaces:
            mult = {"all": q + 1, "other": q, "unit": 1, "pair": 2, "rest": q - 1}[poly]
            result -= mult * (
                cell(z, 3, q) + cell(z, 2, q) * cell(n - z, 1, q) * q ** (z - 2)
            )
        return result

    if mode == "jet":
        return numerator(1)
    denominator = (
        (lambda q: q**3 - q)
        if mode == "free"
        else ((lambda q: q - 1) if mode == "pair" else (lambda q: q * (q - 1)))
    )
    vals = []
    assert numerator(1) == 0
    for q in range(2, 3 * n + 4):
        u, v = divmod(numerator(q), denominator(q))
        assert not v
        vals.append(u)
    # The degree of the quotient is at most 3n. Extrapolate one step back.
    ans = 0
    for j in range(len(vals)):
        ans += (-1) ** j * vals[0]
        vals = [b - a for a, b in pairwise(vals)]
    assert not vals
    return ans


def numerical(s):
    n = 2 * s - 2
    return (
        weight(n + 2, [(s, "all")], "free"),
        weight(n + 1, [(s, "unit"), (s - 1, "other")], "one"),
        weight(n, [(s, "unit"), (s - 2, "other")], "one"),
        weight(n, [(s - 1, "pair"), (s - 2, "rest")], "pair"),
        weight(n, [(s - 1, "unit"), (s - 2, "other")], "jet"),
        weight(n, [(s - 1, "all")], "free"),
    )


def binary():
    """All three-spaces of the seven-dimensional vertical kernel over F2."""
    total = ordinary = extra = 0
    for piv in combinations(range(7), 3):
        free = [
            (i, j) for i, c in enumerate(piv) for j in range(c + 1, 7) if j not in piv
        ]
        for values in product((0, 1), repeat=len(free)):
            x = [1 << c for c in piv]
            for val, (i, j) in zip(values, free):
                x[i] |= val << j
            space = [u ^ v ^ w for u in (0, x[0]) for v in (0, x[1]) for w in (0, x[2])]
            # First row has three coordinates. The second has four, the last evaluating at p.
            z = [u for u in space if (u & 7) == 0]
            total += 1
            if len(z) > 2:
                continue
            q0 = sum((u >> 3) == 0 for u in space)
            q1 = sum((u >> 3) == (u & 7) for u in space)
            if max(q0, q1) <= 2:
                ordinary += 1
            if len(z) == 2 and max(z) < 64:
                # The reverse map sends each of the other two row lines into z.
                assert all((u >> 3) != 0 and (u >> 3) != (u & 7) for u in z if u)
                extra += 1
    q = 2
    assert total == cell(7, 3, q)
    assert extra == cell(3, 1, q) * cell(3, 2, q) * q**6
    assert ordinary == total - sum(
        c * (cell(a, 3, q) + cell(a, 2, q) * cell(7 - a, 1, q) * q ** (a - 2))
        for c, a in ((1, 4), (q, 3))
    )
    print("Vertical F2 spaces, ordinary, dual", total, ordinary, extra, flush=True)


def audit(k, src):
    X = name(k)
    s = m(k, 1)
    e = MODELS[k][2]
    a, b, c, f, g, h = numerical(s)
    (r,) = read(src / (STEM + "_weights.csv"))
    assert list(map(int, list(r.values())[2:])) == [a, b, c, f, g, h, b - c - g]
    assert b - c - g == b + 2 * h - c - f
    vertical = 4 if k == 2 else e if k == 3 else 0
    u = cell(s - 1, 1, 1) * cell(s - 1, 2, 1)
    expected = [
        a,
        b * e,
        (c + f) * e * (e - 1) // 2
        + (3 * (c + g) + h) * e
        + vertical * (b + 2 * h - c - f + u),
    ]
    delta = Counter()
    for t in read(src / (STEM + "_pieces.csv")):
        x, y, o, p = list(map(int, list(t.values())[4:]))
        assert o == (-1) ** k and x * y * o == p
        delta[int(t["loss"])] += p
    A = factors(k, src, False)
    plane = Counter()
    for t in read(src / (STEM + "_plane.csv")):
        n, i, x, f, c, j, w, h, B, value = list(map(int, list(t.values())[1:]))
        assert n == 3 * k and x < k and f == P(k, n) - P(k, x) - P(k, n - x) - x
        assert (
            w == s + P(k, n - x) - n - c and w > 0 and i == f + c + j and A[x, j] == B
        )
        assert value == (-1) ** (i - j + w - 1) * w * h * B
        plane[i] += value
    new = {}
    for t in read(src / (STEM + ".csv")):
        d, i, r, x, B = list(map(int, list(t.values())[1:-1]))
        assert r == plane.pop(i) and x == delta.pop(i, 0) and B == r + x
        if i >= k:
            assert x == (-1) ** k * expected[i - k]
        if i <= k:
            assert B == A[d, i]
        else:
            new[i] = B
    assert not plane and not delta
    for stem in [STEM, VERT] if k != 5 else [STEM]:
        for t in read(src / (stem + "_terms.csv")):
            assert not t["factor"] and int(t["coefficient"]) == new.pop(int(t["loss"]))
    assert not new
    print(X, "net contributions", [(-1) ** k * u for u in expected], flush=True)


def control(k, src):
    assert k in (2, 3)
    (t,) = read(src / (VERT + "_terms.csv"))
    assert int(t["loss"]) == k + 2


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--before", type=Path)
    p.add_argument("--middle", type=Path)
    p.add_argument("--after", type=Path)
    p.add_argument("--dest", type=Path)
    args = p.parse_args()
    if args.before and not args.middle:
        p.error("--before requires --middle")
    binary()
    for k in (2, 3, 5):
        check(k, args.before, args.middle, args.dest, STEM, audit)
        if k != 5:
            check(k, args.middle, args.after, args.dest, VERT, control)
