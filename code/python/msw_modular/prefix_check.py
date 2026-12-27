"""Verify the recorded prefix exclusions and differences of polar polynomials."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from itertools import product
from pathlib import Path

from common import key, name, read, write
from restricted import folder


@cache
def possibilities(s, g):
    """Enumerate a single X5 generator by a Cartesian product, then convolve."""
    C = tuple(sum(i + j == a for i in range(s) for j in range(5)) for a in range(s + 4))
    target = 5 * s
    assert sum(C) == target
    singles = []
    for L in product(*[range(v + 1) for v in C]):
        if L[0] and all(L[j] * C[j + 1] >= L[j + 1] * C[j] for j in range(len(C) - 1)):
            singles.append(L)
    choices = {(0,) * len(C)}
    for step in range(g):
        slack = target - g + step + 1
        choices = {
            tuple(x + y for x, y in zip(t, u, strict=True))
            for t in choices
            for u in singles
            if sum(t) + sum(u) <= slack and (step + 1 < g or sum(t) + sum(u) == target)
        }
    return choices


def classify(h, blocks):
    N = sum(r for r, d in h)
    slope = Fraction(sum(d for r, d in h), N)
    base = h[:blocks]
    G = sum(r for r, d in base)
    D = sum(d for r, d in base)
    alpha = min(Fraction(d, r) for r, d in base)
    for s in range(1, N // 5 + 1):
        if 5 * s < G:
            continue
        for vector in possibilities(s, G):
            cost = D
            for j, v in enumerate(vector):
                if j:
                    cost -= int((j - alpha) * v // 1)
                bound = sum(r for r, d in h if d + j * r >= alpha * r)
                if sum(vector[: j + 1]) > bound:
                    break
            else:
                if cost <= 5 * s * slope:
                    yield vector


def review(src, stem):
    path = src / (stem + "_prefix.csv")
    if not path.exists():
        return
    records = defaultdict(dict)
    for t in read(src / (stem + "_growth.csv")):
        trial = (int(t["degree"]), int(t["loss"]), int(t["a"]), int(t["trial"]))
        L = tuple(map(int, t["unweighted"].split()))
        assert t["weighted"] == t["unweighted"] and t["X"] == "X5"
        assert L not in records[trial]
        j = int(t["step"])
        q = int(t["width"])
        assert q in (2, 3) and j >= q - 1 and L[j : j + 2] == (q, q + 1)
        r = sum(L[:j]) - q * (q - 1) // 2
        assert r > 0 and r % 5 and r == int(t["invariant_rank"])
        records[trial][L] = (t["degree"], t["loss"], t["a"])
    seen = set()
    for t in read(path):
        assert t["X"] == "X5"
        h = tuple(tuple(map(int, x.split("/"))) for x in t["rank_degree"].split())
        a = int(t["a"])
        n = int(t["degree"])
        assert sum(r for r, d in h) == 5 * a
        assert sum(d for r, d in h) == n - 5 * a * (a + 3) // 2
        trial = (int(t["degree"]), int(t["loss"]), int(t["a"]), int(t["trial"]))
        assert trial not in seen
        seen.add(trial)
        if t["direction"] == "dual":
            h = tuple((r, -(a + 3) * r - d) for r, d in reversed(h))
        else:
            assert t["direction"] == "forward"
        i = int(t["blocks"])
        assert 1 <= i < len(h) and sum(r for r, d in h[:i]) == int(t["prefix_rank"])
        assert all(
            z == (t["degree"], t["loss"], t["a"]) for z in records[trial].values()
        )
        assert len(records[trial]) == int(t["admissible"])
        assert set(records[trial]) == set(classify(h, i)), t
    assert set(records) == seen
    if stem == "linked_cubic":
        h = ((3, 3), (4, 0), (3, -3), (4, -8), (4, -12), (2, -8))
        L = set(classify(h, 1))
        assert len(L) == 7
        for row in read(src / "linked_cubic_line.csv"):
            assert (int(row["degree"]), int(row["loss"]), int(row["a"])) == (42, 78, 4)
            assert (
                tuple(tuple(map(int, x.split("/"))) for x in row["rank_degree"].split())
                == h
            )
            v = tuple(map(int, row["growth"].split()))
            L.remove(v)
            if row["exclusion"] == "full":
                assert v[:3] == (3, 3, 4) and sum(v) == 20
            else:
                assert row["exclusion"] == "invariant" and (
                    v[1:3] == (2, 3) or (v[2:4] == (3, 4) and (v[0] + v[1] - 3) % 5)
                )
        assert not L
    print(
        "Recomputed",
        len(seen),
        "prefixes and",
        sum(map(len, records.values())),
        "vectors",
        flush=True,
    )


def polar(k, before, after, dest, stem):
    X = name(k)
    src = folder(X)
    out = dest / X if dest else src
    root = after / X if after else src
    prior = before / X
    changes = []

    def tables(p, label):
        A = {key(t): t for t in read(p / f"{label}_polar.csv")}
        B = defaultdict(Counter)
        for t in read(p / f"{label}_extra_terms.csv"):
            B[key(t)][tuple(x for x in (t["left"], t["right"]) if x)] += int(
                t["coefficient"]
            )
        return A, B

    rules = {}
    for gv in (False, True):
        suffix = "_gv" if gv else ""
        tag = "combined" + suffix
        A, P = tables(prior, tag)
        B, Q = tables(root, tag)
        assert A.keys() == B.keys()
        # The comparison is local to this release. The equations are
        # triangular with respect to the earlier family.
        values = defaultdict(Counter)
        data = out if (out / (stem + suffix + "_terms.csv")).exists() else src
        for t in read(data / (stem + suffix + "_terms.csv")):
            u = "b_" + t["degree"] + "_" + t["loss"]
            values[u][t["factor"]] += int(t["coefficient"])
        rules[gv] = values
        if gv:
            assert all(set(v) == {""} for v in values.values())
        for z, t in B.items():
            a = A[z]
            assert t["q_power"] == a["q_power"] and t["parameter"] == a["parameter"]
            if a == t and P.get(z) == Q.get(z):
                continue
            if t["source"] != stem:
                assert a["Omega"] == t["Omega"] and P.get(z) == Q.get(z)
                assert a["multicover"] != t["multicover"]
                continue
            assert a["status"] == "polynomial" and not a["Omega"]
            kind = "added" if t["Omega"] else "polynomial"
            if gv:
                expected = Counter()
                for mon, c in P[z].items():
                    rest = []
                    for v in mon:
                        if v in values:
                            c *= values[v][""]
                        else:
                            rest.append(v)
                    expected[tuple(rest)] += c
                expected = {mon: c for mon, c in expected.items() if c}
                if t["Omega"]:
                    assert expected == {(): int(t["Omega"])} and not Q.get(z)
                else:
                    assert expected == dict(Q[z]), z
            changes.append(
                (
                    X,
                    *z,
                    t["q_power"],
                    "GV" if gv else "geometry",
                    kind,
                    a["source"],
                    t["Omega"],
                )
            )
    print(X, Counter((x[5], x[6], x[1]) for x in changes), flush=True)
    write(
        out / (stem + "_changes.csv"),
        "X r d j q_power branch outcome old_source Omega",
        changes,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--before", type=Path)
    p.add_argument("--after", type=Path)
    p.add_argument("--dest", type=Path)
    p.add_argument("--stem", default="prefix_cuts")
    p.add_argument("--k", nargs="+", type=int, choices=(2, 3, 5), default=(3, 5))
    a = p.parse_args()
    if 5 in a.k:
        review(a.dest / "X5" if a.dest else folder("X5"), a.stem)
    if a.before:
        for k in a.k:
            polar(k, a.before, a.after, a.dest, a.stem)
