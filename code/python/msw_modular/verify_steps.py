"""Compare exact responses at distances 1, 2 and 3 with expanded modular families."""

import argparse
import csv
from collections import Counter
from decimal import Decimal

from common import key, name
from read_six import columns, locate, records


def label(r, d, j):
    return f"u_{d}_{j}" if r == 3 else f"u_{r}_{d}_{j}"


def stream(file):
    with file.open(encoding="utf8", newline="") as f:
        yield from csv.DictReader(f)


def test(k, r):
    model = name(k)
    p = locate(model)
    src = p
    expected = {}
    for diff, table in enumerate(["response", "response_two", "response_three"], 1):
        file = p / f"{table}.csv"
        for x in stream(file):
            if int(x["r"]) != r:
                continue
            u = key(x)
            z = label(*(int(x["input_" + w]) for w in ("r", "d", "j")))
            assert int(x["input_r"]) == r - diff
            q = (
                label(3, int(x["rank3_d"]), int(x["rank3_j"]))
                if x.get("rank3_d")
                else ""
            )
            assert (u, z, q) not in expected
            expected[u, z, q] = int(x["coefficient"])
    if k == 5 and r == 8:
        checked = {}
        for row in stream(p / "r8_linear_check.csv"):
            u = (r, int(row["d"]), int(row["j"]))
            z = row["parameter"]
            assert (u, z) not in checked
            checked[u, z] = int(row["linear"])
            for field, bound in (
                ("trial_distance", "0.03125"),
                ("fine_distance", "1e-40"),
            ):
                value = row[field].strip("[]").split(" +/- ")
                assert sum(abs(Decimal(v)) for v in value) < Decimal(bound)
        assert len(checked) == 111 * 159
    else:
        checked = {}
    powers = set(expected)
    targets = {key(x) for x in stream(p / "pivots.csv") if int(x["r"]) == r}
    assert {u for u, z, q in powers} == targets

    def high(z):
        return z.count("_") == 3 and r - 3 <= int(z.split("_")[1]) < r

    tail = "first4" if r == 7 else {2: "first2", 3: "first3", 5: "first5"}[k]
    for x in stream(src / f"{model}_r{r}_{tail}.csv"):
        u = key(x)
        if checked:
            for z in x:
                if (u, z) in checked:
                    assert int(x[z]) == checked.pop((u, z))
        if u not in targets:
            continue
        for z, v in x.items():
            if high(z) and v != "0":
                assert expected.pop((u, z, "")) == int(v), (u, z)
    for x in records(columns(src, model, r)[1]):
        u = key(x)
        if u not in targets:
            continue
        a, b = x["left"], x["right"]
        if high(b):
            a, b = b, a
        if high(a):
            assert not high(b) and b.count("_") == 2 and x["factor"] == "product"
            assert expected.pop((u, a, b)) == int(x["coefficient"]), (u, a, b)
    assert not checked
    assert not expected, (len(expected), list(expected)[:2])
    counts = Counter(r - int(z.split("_")[1]) for u, z, v in powers)
    print(
        model,
        r,
        len(targets),
        "response terms verified",
        dict(sorted(counts.items())),
        flush=True,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--k", type=int, nargs="+", default=[2, 3, 5])
    p.add_argument("--r", type=int, nargs="+", choices=(7, 8), default=[7])
    a = p.parse_args()
    for k in a.k:
        for r in a.r:
            test(k, r)
