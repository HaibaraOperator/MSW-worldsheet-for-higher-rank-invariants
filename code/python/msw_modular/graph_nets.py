"""Three linear relations at a graph line on X6 or X8. See GRAPH_NETS.md."""

from itertools import combinations, combinations_with_replacement, product
from math import ceil, comb

# isort: off
from common import F, name, write
from incidence import P, sign
from geometry import lines, m
from hyperplane_rank2 import thinprof, upper
from lift import energy, tail
from minimal_surface import avoid, surplus
from projection import profiles, reverse
from surface_flags import cap2, parts, threshold


def rank(p, rows):
    piv = {}
    for row in rows:
        for j, h in enumerate(row):
            if not h % p:
                continue
            if j not in piv:
                piv[j] = [x * pow(h, -1, p) % p for x in row]
                break
            for l, c in enumerate(piv[j]):
                row[l] = (row[l] - c * h) % p
    return len(piv)


def subspaces(p):
    for cols in combinations(range(5), 3):
        free = [
            (i, j) for i, c in enumerate(cols) for j in range(c + 1, 5) if j not in cols
        ]
        for vals in product(range(p), repeat=len(free)):
            rows = [[int(j == c) for j in range(5)] for c in cols]
            for (i, j), x in zip(free, vals):
                rows[i][j] = x
            yield rows


def enumerate_nets(p):
    """Independent minor and linear-syzygy test on the full small Grassmannian."""
    labels = {v: j for j, v in enumerate(combinations_with_replacement(range(4), 3))}
    counts = [0, 0, 0]
    for rows in subspaces(p):
        cols = [((a, b, c, 0), (x, y, 0, -c)) for a, b, x, y, c in rows]
        cubics = []
        for (u, v), (s, t) in combinations(cols, 2):
            for b in range(4):
                out = [0] * 20
                for i, j in product(range(4), repeat=2):
                    out[labels[tuple(sorted((i, j, b)))]] += u[i] * t[j] - v[i] * s[j]
                cubics.append(out)
        # The rank is ten for a perfect minors ideal and nine or seven
        # on the common-factor strata with three or two linears left.
        counts[{10: 0, 9: 1, 7: 2}[rank(p, cubics)]] += 1
    total = (p**5 - 1) * (p**4 - 1) // ((p - 1) * (p * p - 1))
    A = p * p * (p + 1)
    B = (p + 1) ** 2 + A
    assert counts == [total - A - B, A, B]
    return counts


def check(k):
    assert k in (2, 3)
    n = 3 * k - 1
    assert m(k, 1) == 4
    assert 2 * m(k, 3) - 3 * m(k, 2) - 5 == P(k, n) - k
    v = P(k, n) - k
    assert (
        max(
            [avoid(k, n, a, k - 1) for a in range(3, 11)]
            + [10 * n - m(k, 10) + tail(k, n, 11, n)]
        )
        < v
    )
    assert n + cap2(k, n) == v + 1
    assert all(2 * P(k, x) < x for x in range(1, k))
    # Full quadric orientation avoiding a large plane and its opposite.
    lists = []
    for t, h in profiles(k, 2, k - 1, energy(k, 2, n) + 1, True):
        alt = reverse(h, 5)
        if alt[0] != (1, 0) and surplus(alt, 0) <= t:
            lists.append((t, h))
    assert len(lists) == 1 and lists[0][0] == 0
    possible = []
    for x in range(k):
        if threshold(k, n, x) > k:
            continue
        for b in range(x + 1):
            e = P(k, n) - n - k - b - P(k, b)
            if e <= upper(k, n - b):
                possible.append((x, b))
            for y in range(max(k - b, x - b), ceil(F(n - k - b, 2))):
                assert e > P(k, y) + P(k, n - b - y) - n + b + y
    assert {b for x, b in possible} == {0, k - 1}
    assert all(
        len(thinprof(k, n - b, P(k, n) - n - k - b - P(k, b))) == 1 for b in (0, k - 1)
    )
    return lists[0][1], possible


def coefficient(k, B, out=None):
    """Extra signed weight of the three loci is a geometric hypothesis."""
    check(k)
    n = 3 * k - 1
    N = lines(k)
    values = []
    for i in range(k + 1):
        base = sum(t[-1] for t in parts(k, n, i, k - 1, B))
        extra = sign(i) * N if i == k else 0
        e0 = 2
        e1 = 2 + 2 * 2
        good = comb(5, 3) - e0 - e1
        assert good == 2
        value = base + extra * (good + e0 + e1)
        if (n, i) in B:
            assert value == B[n, i]
        values.append(
            (name(k), n, i, base, good * extra, e0 * extra, e1 * extra, value)
        )
    if out is not None:
        write(
            out / "dual_graph_nets.csv",
            "X degree loss ordinary open fibre residual B",
            values,
        )
    return values[-1][-1]


if __name__ == "__main__":
    for p in (2, 3):
        print(p, enumerate_nets(p))
    for k in (2, 3):
        print(name(k), check(k))
