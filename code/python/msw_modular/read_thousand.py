"""Read the affine rank-three family through j=1000. Default to the surface restrictions."""

import argparse
import csv
import gzip
from fractions import Fraction
from pathlib import Path

from common import covers, key, lead, name, read
from read_boundary import coordinates
from restricted import folder


def stream(src, model):
    for part in ("j100.csv", "extended.csv", "j201_1000.csv.gz"):
        path = src / f"{model}_r3_{part}"
        op = gzip.open if path.suffix == ".gz" else open
        with op(path, "rt", encoding="utf-8-sig", newline="") as f:
            yield from csv.DictReader(f)


def specialization(src):
    return {
        t["parameter"]: int(t["Omega"])
        for t in read(src / "boundary_polar.csv")
        if int(t["r"]) == 3 and t["parameter"] and t["status"] == "numeric"
    }


def rows(model, original=False, degree=None, grade=None):
    src = folder(model)
    fixed = {} if original else specialization(src)
    for t in stream(src, model):
        _, d, j = key(t)
        if degree is not None and d != degree or grade is not None and grade != j:
            continue
        shift = sum(n * int(t.pop(a)) for a, n in fixed.items())
        t["Omega_constant"] = str(int(t["Omega_constant"]) + shift)
        t["bar_Omega_constant"] = str(Fraction(t["bar_Omega_constant"]) + shift)
        yield t


def check(k):
    label = name(k)
    src = folder(label)
    expected = coordinates(src, 3)
    assert expected == coordinates(src, 3, "gv")
    one = {key(t): int(t["Omega"]) for t in read(src / f"{label}_r1_j1000.csv")}
    slots = {key(t): t for t in read(src / "boundary_polar.csv") if t["r"] == "3"}
    if k == 3:
        before = {key(t): t for t in read(src / "X6_r3_sextic_six.csv")}
    else:
        before = {}
    seen = set()
    for t in rows(label):
        u = key(t)
        r, d, j = u
        assert u not in seen and r == 3 and d <= 3 * k // 2 and t["X"] == label
        seen.add(u)
        assert int(t["mu"]) == (-d) % (3 * k)
        assert Fraction(t["q_power"]) == lead(k, 3, d) + j
        z = sum(Fraction(one[v], a * a) for v, a in covers(k, *u))
        assert Fraction(t["multicover"]) == z
        assert Fraction(t["bar_Omega_constant"]) == int(t["Omega_constant"]) + z
        mult = {a: int(b) for a, b in t.items() if a.startswith("u_")}
        assert mult.keys() == expected.keys()
        if u in slots:
            x = slots[u]
            if x["status"] == "numeric":
                assert not any(mult.values()) and t["Omega_constant"] == x["Omega"]
            if x["status"] == "input":
                assert t["Omega_constant"] == "0" and {
                    a: q for a, q in mult.items() if q
                } == {x["parameter"]: 1}
        if u in before:
            assert before.pop(u) == t
    assert not before and seen == {
        (3, d, j) for d in range(3 * k // 2 + 1) for j in range(1001)
    }
    print(label, len(seen), "verified positions", len(expected), "inputs")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("model", choices=["X5", "X6", "X8"])
    p.add_argument("--check", action="store_true")
    p.add_argument("--degree", type=int)
    p.add_argument("--grade", type=int)
    p.add_argument("--original", action="store_true")
    p.add_argument("--output", type=Path)
    a = p.parse_args()
    if a.check:
        check({"X5": 5, "X6": 3, "X8": 2}[a.model])
    else:
        import sys
        from contextlib import nullcontext

        with (
            a.output.open("w", encoding="utf-8", newline="")
            if a.output
            else nullcontext(sys.stdout)
        ) as file:
            writer = csv.writer(file, lineterminator="\n")
            count = 0
            for t in rows(a.model, a.original, a.degree, a.grade):
                if not count:
                    writer.writerow(t.keys())
                writer.writerow(t.values())
                count += 1
            if not count:
                p.error("No matching sector or grade")
