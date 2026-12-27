"""Check the compact net counts independently and verify their action on every polar entry."""

import argparse
from collections import Counter
from itertools import combinations
from pathlib import Path

# isort: off
from common import name, read
from incidence import P
from geometry import conics, lines, m
from neutral_frames import factors
from pencil_check import check

STEM = "residual_nets"


def cells(n, d):
    """Number of affine cells and sum of dimensions in Gr(d,n)."""
    a = b = 0
    for I in combinations(range(n), d):
        a += 1
        b += sum(j - i for i, j in enumerate(I))
    return a, b


def diagonal(z):
    # At q=1 use the first derivative, since PGL(2) has a simple zero.
    def prod(*factors):
        a, b = 1, 0
        for c, d in factors:
            a, b = a * c, b * c + a * d
        return a, b

    a, b = cells(2 * z, 3)
    c, d = cells(z, 3)
    g, h = prod(cells(z, 2), cells(z, 1), (1, z - 2))
    e, f = prod((2, 1), (c + g, d + h))
    assert a == e and (b - f) % 2 == 0
    return (b - f) // 2


def distinct(z):
    # The two intersections have dimension <=1. The common part has
    # projective linear group Euler number zero above rank one.
    return sum(
        1
        for a in range(z)
        for b in range(z)
        if b != a
        for c in range(z)
        for d in range(z)
        if d != c
    )


def audit(k, src):
    s = m(k, 1)
    N = lines(k)
    z = s - 2
    A = factors(k, src, False)
    expected = {"graph_line": (N, cells(2 * z + 1, 3)[0], 1)}
    if k != 2:
        expected.update(
            {
                "conic": (
                    conics((3, 7, 31, 103, 127)) if k == 5 else -A[2, 1],
                    cells(2 * s - 4, 3)[0],
                    -1,
                ),
                "distinct": (N * (N - 1) // 2, distinct(z), 1),
                "diagonal": (N, diagonal(z), 1),
            }
        )
        if k == 5:
            del expected["graph_line"]
            expected["twisted_cubic"] = (-A[3, 1], cells(5, 3)[0], 1)
            expected["quartic_mark"] = (-A[4, 1], cells(5, 3)[0], 1)
        else:
            expected["elliptic_regular"] = (-N, cells(4, 3)[0], 1)
            expected["elliptic_special"] = (N, cells(5, 3)[0], 1)
    extra = Counter()
    for r in read(src / f"{STEM}_pieces.csv"):
        n, i, t, c = map(int, list(r.values())[1:5])
        assert t + n == 3 * k and c + 3 * t + P(k, n) - i == 2 * m(k, 3) - 3 * m(k, 2)
        b, h, sign, w = map(int, list(r.values())[-4:])
        assert expected.pop(r["locus"]) == (b, h, sign)
        assert w == (-1) ** i * b * h * sign
        extra[n, i] += w
    assert not expected
    base = Counter()
    for r in read(src / f"{STEM}_plane.csv"):
        n, i, x, f, c, j, h, U, B, value = map(int, list(r.values())[1:])
        assert x * 2 < n - k and f == P(k, n) - P(k, x) - x - P(k, n - x)
        assert i == f + c + j and A[x, j] == B
        assert h == m(k, 1) + P(k, n - x) - n - c
        assert value == (-1) ** (i - j + h - 1) * B * h * U
        base[n, i] += value
    new = {}
    for r in read(src / f"{STEM}.csv"):
        n, i, H, E, value = map(int, list(r.values())[1:-1])
        assert H == base.pop((n, i)) and E == extra.pop((n, i), 0) and value == H + E
        if r["status"] == "new":
            new[n, i] = value
        else:
            assert value == A[n, i]
    assert not base and not extra
    for tag in ("terms", "checks"):
        rows = read(src / f"{STEM}_{tag}.csv")
        assert len(rows) == len(new)
        for r in rows:
            y = new[int(r["degree"]), int(r["loss"])]
            if tag == "checks":
                assert (
                    y == int(r["series"]) == int(r["geometry"])
                    and int(r["difference"]) == 0
                )
            else:
                assert not r["factor"] and y == int(r["coefficient"])
    print(name(k), len(new), "new geometric coefficients verified", flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--before", type=Path)
    p.add_argument("--after", type=Path)
    p.add_argument("--dest", type=Path)
    args = p.parse_args()
    for k in (2, 3, 5):
        check(k, args.before, args.after, args.dest, STEM, audit)
