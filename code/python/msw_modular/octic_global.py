"""Global torus calculations for the residual octic bundles. See OCTIC_GLOBAL.md."""

from collections import Counter
from itertools import combinations, product
from math import comb, prod

from common import F, write
from framed_three import nonzero, strata


def squares():
    out = {}
    for a in combinations(range(8), 3):
        out[a] = int(nonzero([[int(i == j) for i in range(8)] for j in a], 0))
    assert sum(out.values()) == strata(1)[0] == 30
    from framed_three import columns

    for p, v in out.items():
        cols = []
        for j in p:
            rows = columns([int(j == u) for u in range(8)])
            cols.append(
                [
                    (i, a, (b,))
                    for i, row in enumerate(rows)
                    for b, a in enumerate(row)
                    if a
                ]
            )
        f = determinant(cols)
        assert int(bool(f)) == v and len(f) <= 1
    return out


def line_bundle():
    return comb(4, 2) * sum(squares().values())


def marked_bundle():
    V = squares()
    base = []
    for excluded in ((0, 2, 4), (6, 7, 0, 1)):
        base.append(sum(t for p, t in V.items() for j in p if j not in excluded))
    assert base == [59, 40]
    above = sum(V.values())
    # Three coordinate lines through the marked base point and three away.
    n = 3 * base[0] + 3 * (base[1] + above)
    assert 4 * n == comb(4, 2) * (2 * sum(base) + 2 * above)
    return n


def mono(*args):
    return tuple(sorted(args))


def determinant(columns):
    """Columns as lists of (row, coefficient, monomial) triples."""
    d = Counter()
    for picks in product(*columns):
        rows = [i for i, _, _ in picks]
        if len(set(rows)) != len(rows):
            continue
        sign = (-1) ** sum(b < a for j, a in enumerate(rows) for b in rows[j + 1 :])
        powers = mono(*(i for _, _, m in picks for i in m))
        d[powers] += sign * prod(c for _, c, _ in picks)
    return {m: v for m, v in d.items() if v}


def unique(n, eq):
    """A torus-fixed top row either fails compatibility or is uniquely determined."""
    piv = {}
    for row in eq.values():
        v = list(map(F, row))
        for j, w in sorted(piv.items()):
            a = v[j]
            if a:
                v = [x - a * y for x, y in zip(v, w)]
        k = next((j for j in range(n) if v[j]), n)
        if k == n:
            if v[n]:
                return None
        else:
            piv[k] = [x / v[k] for x in v]
    assert len(piv) == n
    x = [F(0)] * n
    for k, w in sorted(piv.items(), reverse=True):
        x[k] = w[n] - sum(w[j] * x[j] for j in range(k + 1, n))
    assert all(sum(v[j] * x[j] for j in range(n)) == v[-1] for v in eq.values())
    return x


def top(p, r):
    # The privileged relation is multiplied by x_p^2 in the syzygy.
    weights = {mono(i, *m, p, p) for i, _, m in r}
    assert len(weights) == 1
    g = weights.pop()
    allowed = []
    for j in range(4):
        if j == p:
            continue
        for i in (0, 1):
            exp = Counter(g)
            exp.subtract([j, i])
            if min(exp.values()) >= 0:
                allowed.append((j, i, mono(*exp.elements())))
    n = len(allowed)
    eq = {}

    def row(label):
        return eq.setdefault(label, [0] * (n + 1))

    for i, c, m in r:
        row(("compose", i, mono(*m, p, p)))[-1] -= c
    for k, (j, i, m) in enumerate(allowed):
        row(("compose", i, mono(*m, j)))[k] += 1
        if max(m) < 2:
            row(("line", j, mono(*m, i)))[k] += 1
    x = unique(n, eq)
    if x is None:
        return None
    return {
        j: [(i, w, m) for (a, i, m), w in zip(allowed, x) if j == a and w]
        for j in range(4)
        if j != p
    }


def framed_rows():
    # Coordinates 0,1 on the fixed line, 2,3 normal.
    relations = [[(i, 1, (v,))] for i in (0, 1) for v in (2, 3)]
    relations.append([(0, 1, (1,)), (1, -1, (0,))])
    for p in range(4):
        axes = [j for j in range(4) if j != p]
        for i, r in enumerate(relations):
            if any(m == (p,) for _, _, m in r):
                continue
            Q = top(p, r)
            if Q is None:
                continue
            for other in [None, *range(5)]:
                adding = [] if other is None else [relations[other]]
                if adding and not determinant([r, *adding]):
                    continue
                h = len(adding) + 1
                for edges in combinations(list(combinations(axes, 2)), h):
                    columns = {j: list(q) for j, q in Q.items()}
                    for u, (a, b) in enumerate(edges, 2):
                        columns[a].append((u, 1, (b,)))
                        columns[b].append((u, -1, (a,)))
                    # The omitted minor of the privileged relation is the
                    # support polynomial times the distinguished quadratic.
                    d = determinant([*adding, *columns.values()])
                    assert len(d) <= 1
                    support = ""
                    if d:
                        f = Counter(next(iter(d)))
                        f.subtract([p, p])
                        assert min(f.values()) >= 0 and sum(f.values()) == 3
                        support = "".join(map(str, sorted(f.elements())))
                    yield (
                        h,
                        p,
                        i,
                        "" if other is None else other,
                        " ".join(str(a) + str(b) for a, b in edges),
                        int(bool(d)),
                        support,
                    )


def framed(out):
    data = list(framed_rows())
    write(
        out / "graph_mark_complexes.csv",
        "h P privileged other bottom proper support",
        data,
    )
    counts = Counter((h, p < 2) for h, p, _, _, _, ok, _ in data if ok)
    assert counts == {(1, True): 8, (1, False): 4, (2, True): 36, (2, False): 60}, (
        counts
    )
    # Proper square case agrees with the ordered choice of a privileged
    # row, a second row and a pair of independent Koszul relations.
    assert counts[2, True] == 2 * 2 * 3 * 3
    assert counts[2, False] == 2 * (2 * 3 + 4) * 3
    return sum(counts.values())
