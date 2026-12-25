"""Conditional marked degree-three incidence for the octic. See OCTIC_THREE.md."""

import argparse
import sys
from functools import cache
from pathlib import Path

from ambient import WEIGHTS, tree_sum, whole
from common import read, write
from factors import combine, graph_counts, prim, staircase
from read_shared import at, folder, load

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "fixed_msw"))
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, prod

from branch_lines import (
    chern,
    curve_marks,
    incidence_series,
    partitions,
    punctual,
    splits,
)
from geometry import MODELS


def incidence(pat, weights):
    """Integrate over a plane through a fixed line, a line inside, and binary factors."""
    freq = sorted(Counter(pat).items())
    dim = len(pat) - 5
    if dim < 0:
        return 0
    total = Q(0)
    for c in weights[2:]:
        S = weights[:2] + (c,)
        tangent0 = [c - v for v in weights if v not in S]
        for a, b in combinations(S, 2):
            tangent = tangent0 + [w - v for w in (a, b) for v in S if v not in (a, b)]
            for indices in product(*(range(n + 1) for j, n in freq)):
                e = sum(j * u for (j, n), u in zip(freq, indices))
                T = tangent + [
                    (v - u) * (b - a)
                    for (_, n), u in zip(freq, indices)
                    for v in range(n + 1)
                    if v != u
                ]
                E = [(8 - l) * a + l * b for l in range(9) if l != e]
                total += Q(prod(E) * chern(T, E, dim), prod(T))
    assert total.denominator == 1
    return int(total)


def correction(pat):
    """Specialization to a four-contact line under the local models of OCTIC_THREE.md."""
    c = 0
    for order, a in [(2, (1,) * 6), (2, (2, 1, 1, 1, 1)), (3, (1,) * 5)]:
        e = {6: -48, 5: 47}[len(a)] if order == 2 else 2
        for z, w in [((2,), 1)] if order == 2 else [((3,), 2), ((2, 1), -1)]:
            if not Counter(z) <= Counter(pat):
                continue
            h = tuple(sorted((Counter(pat) - Counter(z)).elements(), reverse=True))
            c += 4 * e * w * splits(h, a)
    if max(pat) <= 2:
        m = pat.count(2)
        c += comb(4, m) * [0, 1, 2, 0, 2][m]
    return c


def counts(w):
    v = {}
    g = {}
    adj = {}
    for pat in sorted((p for p in partitions(8, 8) if len(p) >= 4), key=len):
        a = incidence(pat, w)
        b = correction(pat)
        v[pat] = a + b - sum(splits(pat, p) * x for p, x in v.items())
        g[pat] = a - sum(splits(pat, p) * x for p, x in g.items())
        adj[pat] = b

    def sums(D, n=4):
        return [
            sum(x * curve_marks(p, n)[i] for p, x in D.items()) for i in range(n + 1)
        ]

    return v, sums(v), g, sums(g), adj


M = 20
one = [1] + [0] * M


def plus(*terms):
    return [sum(x * f[i] for x, f in terms) for i in range(M + 1)]


def times(a, b):
    return [sum(a[j] * b[i - j] for j in range(i + 1)) for i in range(M + 1)]


def reciprocal(a):
    assert a[0] == 1
    c = [1]
    for i in range(1, M + 1):
        c.append(-sum(a[j] * c[i - j] for j in range(1, i + 1)))
    return c


def shift(a, j):
    return ([0] * j + list(a))[: M + 1]


def power(a, m):
    x = one
    for i in range(abs(m)):
        x = times(x, a if m > 0 else reciprocal(a))
    return x


def vector(a):
    return (list(a) + [0] * M)[: M + 1]


def relative(contact):
    """Correction to the product of marked series at the attaching point."""
    if contact == 1:
        return vector([1, -1, 1])
    q = [punctual(contact, n) for n in range(M + 1)]
    s = [1, 1] + [2] * (M - 1) if contact == 2 else vector([1, 1, 1])
    return plus(
        (1, shift(one, 1)), (1, times(vector([1, -1]), times(s, reciprocal(q))))
    )


@cache
def rat(j, m):
    """Euler integral of coprime pairs satisfying m special values."""
    if j == 0:
        return [2, 1, 0, 0, 0][m]
    ans = max(0, 2 * j + 2 - m)
    for i in range(1, j + 1):
        for z in range(min(i, m) + 1):
            # divisors of degree i containing exactly z of m points
            n = sum(
                (-1) ** a * comb(m - z, a) * (1 + i - z - a)
                for a in range(min(i - z, m - z) + 1)
            )
            ans -= comb(m, z) * n * rat(j - i, m - z)
    return ans


def cluster():
    D = counts((2, 7, 13, 23))[0]
    g = plus(*[(a, curve_marks(p, M)) for p, a in D.items()])
    A = incidence_series(M)
    S = curve_marks((2,) * 4, M)
    R = power([1] * (M + 1), 2)
    U = shift(times(plus((1, A), (-1, g), (1, S)), R), 1)
    V = times(plus((1, g), (-2, S)), relative(1))
    for x, contact, p in [
        (-48, 2, (2, 1, 1, 1, 1, 1, 1)),
        (47, 2, (2, 2, 1, 1, 1, 1)),
        (2, 3, (3, 1, 1, 1, 1, 1)),
    ]:
        V = plus(
            (1, V),
            (
                4 * x,
                times(
                    curve_marks(p, M), plus((1, relative(contact)), (-1, relative(1)))
                ),
            ),
        )
    V = times(V, R)
    doubleline = [1 + j // 2 for j in range(M + 1)]
    other = [1] * (M + 1)
    contact = [
        sum(
            (a == 0 and n == 0) or (a == 1) or (a >= 2 and (1 + (n - a) // 2))
            for a in range(n + 1)
        )
        for n in range(M + 1)
    ]
    critical = [
        sum(
            1
            for a in range(n + 1)
            for b in range(n - a + 1)
            if n - a - b <= a and (b or n == a)
        )
        for n in range(M + 1)
    ]
    assert plus((1, critical), (-1, contact)) == shift(doubleline, 1)
    H = times(power(doubleline, -2), power(other, -2))
    L = times(H, times(power(contact, 3), plus((-2, contact), (4, critical))))
    dense = []
    for j in range(1, M + 1):
        w = plus(
            *[
                (
                    comb(4, m) * rat(j, m),
                    times(power(contact, 4 - m), power(shift(doubleline, 1), m)),
                )
                for m in range(5)
            ]
        )
        C = shift(times(H, w), j)
        if any(C):
            dense.append((j, C))
    return V, L, U, dense


def isolated(w, incident):
    """Euler integral for isolated graphs under the stated support and excess hypotheses."""
    n, c = graph_counts(2, w)
    h = prim(2)[1]
    e = MODELS[2][2]
    smooth = 2 * 3 - (3 * 8 - 8 * 8)
    singular = smooth - 1
    nodal = 2 * smooth - e
    two = comb(smooth + 1, 2) + smooth
    defect = comb(singular + 1, 2) + singular + 1
    assert h[2] == -n * (e + 4)
    elliptic = h[3] + n * (2 * two + nodal * (defect - two) + 4 * (singular - 1))
    simple = whole(tree_sum(3, w[:4], 2) - n * tree_sum(3, w[:2]))
    twisted = simple - n * (incident + comb(4, 2))
    return n, c, elliptic, simple, twisted


def factors(dest, src):
    strata, marks, generic, plain, cor = counts((2, 7, 13, 23))
    assert (strata, marks, generic, plain, cor) == counts((1, 11, 31, 101))
    assert marks[:2] == [6, 2 * MODELS[2][2]]
    assert strata[(2, 2, 2, 2)] == 2
    assert not any(e for p, e in strata.items() if len(p) == 4 and p != (2, 2, 2, 2))
    incident = strata[(2, 2, 2, 1, 1)]
    z = isolated(WEIGHTS[0], incident)
    assert z == isolated(WEIGHTS[1], incident)
    n, c, elliptic, simple, twisted = z
    V, L, U, dense = cluster()
    for j in range(1, M + 1):
        assert [rat(j, m) for m in range(5)] == [0, 0, 0, 1, 2 - 2 * j]
    assert all(next(i for i, x in enumerate(t) if x) == j + 3 for j, t in dense)
    W = plus(*[(1, a) for j, a in dense])
    T = plus((1, V), (1, L), (1, U), (1, W))
    a = combine([n, c, twisted], {3: elliptic}, 3, M)
    line, pair = staircase(1, M), staircase(2, M)
    O = shift(
        plus((1, a[3]), (-n // 2 * (n - 2), power(line, 3)), (-n, times(line, pair))), 2
    )
    Y = plus((1, O), (-n, T))
    # Check an internal symmetry of the *computed* incidence, with no input from it.
    u = plus((-1, line))
    D = plus(
        (1, T),
        (-1, times(u, incidence_series(M))),
        (1, shift(plus((1, power(u, 3)), (-1, times(u, pair))), 2)),
    )
    assert all(
        D[i] - (D[4 - i] if i <= 4 else 0) == (i - 2) * (incident + 6)
        for i in range(3, M + 1)
    )
    for file in ["curve_constants.csv", "bmt_seeds.csv"]:
        seeds = {
            int(r["loss"]): int(r["B"]) for r in read(src / file) if int(r["d"]) == 3
        }
        assert seeds == dict(enumerate(Y[:3]))
    write(
        dest / "octic_three_strata.csv",
        "partition generic correction_on_incidence specialized",
        (["+".join(map(str, p)), generic[p], cor[p], x] for p, x in strata.items()),
    )
    write(
        dest / "octic_three_counts.csv",
        "lines conics elliptic_cubics simple_maps incident_tritangents twisted_cubics",
        [[n, c, elliptic, simple, incident, twisted]],
    )
    write(
        dest / "octic_three.csv",
        "curve loss tier isolated intersecting coincident_constant skew coincident_moving per_line B",
        (
            [
                f"b_3_{i}",
                i,
                "check"
                if i < 3
                else "three"
                if i == 3
                else "four_five"
                if i <= 5
                else "higher",
                O[i],
                V[i],
                L[i],
                U[i],
                W[i],
                T[i],
                Y[i],
            ]
            for i in range(13)
        ),
    )
    return {f"b_3_{i}": Y[i] for i in range(3, 13)}


def candidates(dest, src, B):
    result = {}
    for prefix in ("curve", "bmt"):
        _, rows = load(src, 10, prefix)
        for t in read(src / (prefix + "_substitutions.csv")):
            p = t["parameter"]
            variables = {q for args, v in rows[p] for q in args}
            if not variables or not variables <= B.keys():
                continue
            need = max(int(x.split("_")[-1]) for x in variables)
            val = at(rows[p], B)
            rec = [t[x] for x in ("r", "d", "j", "q_power", "parameter")] + [need, val]
            if p in result:
                assert result[p][:-1] == rec and prefix == "bmt"
                continue
            result[p] = rec + [prefix]
    assert len(result) == 29
    assert Counter(r[-1] for r in result.values()) == {"curve": 4, "bmt": 25}
    assert result["u_10_3_16"][-2] == 2140316724080256
    write(
        dest / "octic_three_candidates.csv",
        "r d j q_power parameter max_loss Omega support",
        sorted(result.values(), key=lambda r: tuple(map(int, r[:3]))),
    )
    print(
        "X8", len(B), "degree-three factors and", len(result), "new conditional values"
    )
    print("by rank", sorted(Counter(int(r[0]) for r in result.values()).items()))
    print("by loss", sorted(Counter(r[-3] for r in result.values()).items()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--dest", type=Path, required=True, help="Output X8 modular directory"
    )
    dest = parser.parse_args().dest
    src = folder("X8")
    candidates(dest, src, factors(dest, src))
