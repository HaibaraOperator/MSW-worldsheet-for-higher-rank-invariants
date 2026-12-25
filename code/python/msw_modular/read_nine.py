"""Evaluate the three X8 rank-nine dependent integer indices in a binomial basis."""

import argparse
from collections import Counter
from fractions import Fraction
from math import comb, prod

from common import key
from read_six import locate
from verify_steps import label, stream


def choose(v, n):
    return comb(v, n) if v >= 0 else (-1) ** n * comb(n - 1 - v, n)


def evaluate(row, x):
    return sum(
        c * prod(choose(x.get(z, 0), e) for z, e in Counter(m).items())
        for m, c in row.items()
    )


def load(path):
    polar = [t for t in stream(path / "polar.csv") if int(t["r"]) <= 9]
    fields = {t["parameter"]: int(t["r"]) for t in polar if t["status"] == "free"}
    targets = {key(t): t for t in polar if t["r"] == "9" and t["status"] == "dependent"}
    assert len(targets) == 3
    assert all(t["multicover"] == "0" for t in targets.values())
    rows = {u: {} for u in targets}
    counts = Counter()
    for t in stream(path / "r9_pivot_family.csv"):
        u = key(t)
        a = tuple(t[z] for z in ("first", "second", "third"))
        m = tuple(z for z in a if z)
        assert (*sorted(m), *([""] * (3 - len(m)))) == a
        assert m not in rows[u] and all(z in fields for z in m)
        assert sum(fields[z] for z in m) <= 9
        rows[u][m] = int(t["coefficient"])
        counts[len(m)] += 1
    assert counts == {0: 3, 1: 3971, 2: 16730, 3: 858}, counts
    expected = {}
    for file in ("response.csv", "response_two.csv", "response_three.csv"):
        for t in stream(path / file):
            if t["r"] != "9":
                continue
            m = (label(*(int(t["input_" + s]) for s in ("r", "d", "j"))),)
            if t.get("rank3_d"):
                m = tuple(sorted((*m, label(3, int(t["rank3_d"]), int(t["rank3_j"])))))
            assert (key(t), m) not in expected
            expected[key(t), m] = int(t["coefficient"])
    high = {
        (u, m): c
        for u, row in rows.items()
        for m, c in row.items()
        if any(6 <= fields[z] <= 8 for z in m)
    }
    assert high == expected and len(high) == 6620
    low = {(u, z) for u in targets for z, r in fields.items() if r <= 5}
    assert len(low) == 345
    for t in stream(path / "r9_derivative_check.csv"):
        u, z = key(t), t["parameter"]
        low.remove((u, z))
        assert rows[u].get((z,), 0) == int(t["linear"])
        Fraction(t["partial"])
    assert not low
    return fields, rows


def main():
    p = argparse.ArgumentParser(description=__doc__)
    g = p.add_mutually_exclusive_group()
    g.add_argument("--set", nargs="+", default=[])
    g.add_argument("--sample", action="store_true")
    a = p.parse_args()
    fields, rows = load(locate("X8"))
    x = {}
    for arg in a.set:
        z, v = arg.split("=", 1)
        if z not in fields or z in x:
            p.error(f"Unknown or duplicate parameter {z}")
        x[z] = int(v)
    if a.sample:
        x = {z: (-1) ** i * (1 + i % 7) for i, z in enumerate(sorted(fields))}
    print("r,d,j,Omega")
    for u, row in sorted(rows.items()):
        print(*u, evaluate(row, x), sep=",")


if __name__ == "__main__":
    main()
