"""Evaluate the unspecialized rank-ten pivot indices. See TEN.md."""

import argparse
from collections import Counter
from fractions import Fraction
from math import ceil

from common import covers, key, lead, sectors
from read_nine import evaluate, model
from read_six import locate
from verify_steps import label, stream

MODELS = {"X8": 2, "X6": 3}
HIGH = {"X8": 11239, "X6": 34331}
TERMS = {"X8": (3, 6908, 45212, 7392), "X6": (4, 16943, 162244, 28640)}


def upper(record):
    """Upper bound recorded in an Arb decimal string, a grid diagnostic."""
    values = record.strip("[]").split(" +/- ")
    return sum(abs(Fraction(v)) for v in values if v)


def check_witnesses(path, rows):
    """Verify one unassigned index changes each pivot in each combined system."""
    for prefix in ("combined", "combined_gv"):
        independent = {
            t["parameter"]
            for t in stream(path / f"{prefix}_polar.csv")
            if t["r"] == "10" and t["status"] == "input"
        }
        todo = set(rows)
        for t in stream(path / f"{prefix}_witness.csv"):
            if t["r"] != "10":
                continue
            u, a = key(t), t["parameter"]
            todo.remove(u)
            assert a in independent
            assert rows[u][a,] == int(t["delta_Omega"]) != 0
        assert not todo


def corrections(path, targets, fields):
    """Divisor terms of the rank-ten pivots in the raw Omega coordinates."""
    x = model(path)
    k = MODELS[x]
    need = {u: list(covers(k, *u)) for u in targets}
    source = {v for row in need.values() for v, _ in row}
    assert all(v[0] == 5 for v in source)
    terms = {}
    for t in stream(path / f"{x}_r5_first7.csv"):
        v = key(t)
        if v not in source:
            continue
        assert v not in terms
        f = {(): int(t["Omega_constant"])}
        f.update({(p,): int(a) for p, a in t.items() if p in fields and int(a)})
        terms[v] = f
    assert terms.keys() == source
    result = {}
    for u, row in need.items():
        y = Counter()
        for v, m in row:
            for z, a in terms[v].items():
                y[z] += Fraction(a, m * m)
        result[u] = dict(y)
    return result


def high_terms(path):
    ans = {}
    for file in ("response.csv", "response_two.csv", "response_three.csv"):
        for t in stream(path / file):
            if t["r"] != "10":
                continue
            a = label(*(int(t["input_" + s]) for s in ("r", "d", "j")))
            z = (a,)
            if t.get("rank3_d"):
                z = tuple(sorted((a, label(3, int(t["rank3_d"]), int(t["rank3_j"])))))
            pos = key(t), z
            assert pos not in ans
            ans[pos] = int(t["coefficient"])
    assert len(ans) == HIGH[model(path)]
    return ans


def load(path):
    """Validate every coefficient, independent high response and reference pivot."""
    x = model(path)
    k = MODELS[x]
    fields = {}
    targets = {}
    for t in stream(path / "polar.csv"):
        if t["status"] == "free" and int(t["r"]) <= 10:
            fields[t["parameter"]] = int(t["r"])
        if t["r"] == "10" and t["status"] == "dependent":
            targets[key(t)] = t
    rows = {u: {} for u in targets}
    expected = high_terms(path)
    deg = Counter()
    total = Counter()
    for t in stream(path / "r10_pivot_family.csv"):
        u = key(t)
        keys = tuple(t[a] for a in ("first", "second", "third"))
        z = tuple(a for a in keys if a)
        assert (*sorted(z), *([""] * (3 - len(z)))) == keys
        assert u in targets and z not in rows[u]
        ranks = [fields[a] for a in z]
        assert sum(ranks) <= 10 and all(a >= 3 for a in ranks)
        value = int(t["coefficient"])
        assert value or not z
        rows[u][z] = value
        total[len(z)] += 1
        if any(7 <= r <= 9 for r in ranks):
            assert expected.pop((u, z)) == value
        elif all(r <= 6 for r in ranks):
            deg[len(z)] += 1
    assert not expected
    assert tuple(total[m] for m in range(4)) == TERMS[x]
    check_witnesses(path, rows)
    corr = corrections(path, targets, fields)
    for u, t in targets.items():
        assert () in rows[u]
        if t["multicover"]:
            assert not any(a for z, a in corr[u].items() if z)
            assert corr[u].get((), 0) == Fraction(t["multicover"])
        else:
            assert any(a for z, a in corr[u].items() if z)
    wanted = set(rows) | {
        (10, d, ceil(-lead(k, 10, d)) + j) for d in sectors(k, 10) for j in (0, 1)
    }
    for t in stream(path / "r10_origin_check.csv"):
        u = key(t)
        wanted.remove(u)
        assert t["X"] == x and Fraction(t["q_power"]) == lead(k, 10, u[1]) + u[2]
        v = int(t["Omega_origin"])
        assert upper(t["first_distance"]) < Fraction(1, 10**7)
        assert upper(t["second_distance"]) < Fraction(1, 10**20)
        c = Fraction(t["multicover_origin"])
        assert v + c == Fraction(t["bar_Omega_origin"])
        if u in rows:
            assert t["kind"] == "pivot" and v == rows[u][()]
            assert c == evaluate(corr[u], {})
        else:
            assert t["kind"] == "check"
    assert not wanted
    missing = {(g, j) for g in ("primary", "secondary") for j in range(4)}
    for t in stream(path / "r10_derivative_check.csv"):
        j = int(t["degree"])
        missing.remove((t["grid"], j))
        assert t["X"] == x and int(t["r"]) == 10
        assert int(t["positions"]) - int(t["zeros"]) == deg[j]
        if j:
            digits = 7 if t["grid"] == "primary" else 22
            assert upper(t["max_distance"]) < Fraction(1, 10**digits)
    assert not missing
    return fields, rows


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("model", choices=sorted(MODELS))
    p.add_argument("--rational", action="store_true")
    g = p.add_mutually_exclusive_group()
    g.add_argument("--set", nargs="+", default=[])
    g.add_argument("--sample", action="store_true")
    a = p.parse_args()
    path = locate(a.model)
    fields, rows = load(path)
    cov = corrections(path, rows, fields)
    x = {}
    for arg in a.set:
        z, v = arg.split("=", 1)
        if z not in fields or z in x:
            p.error(f"Unknown or duplicate parameter {z}")
        x[z] = int(v)
    if a.sample:
        x = {z: (-1) ** i * (1 + i % 7) for i, z in enumerate(sorted(fields))}
    print("r,d,j,Omega" + (",multicover,bar_Omega" if a.rational else ""))
    for u, row in sorted(rows.items()):
        n = evaluate(row, x)
        c = evaluate(cov[u], x)
        print(*u, n, *([c, n + c] if a.rational else []), sep=",")


if __name__ == "__main__":
    main()
