"""Check the published longer tables without generating the lattice kernels."""

import argparse
from collections import Counter
from math import ceil

from common import F, covers, key, lead, name, read, sectors
from read_combined import assignment
from read_dual import coordinates
from read_six import columns, locate, records


def test(k, r):
    X = name(k)
    src = locate(X)
    prefix = X + f"_r{r}_longer"
    intervals = read(src / (prefix + "_ranges.csv"))
    certificates = {key(t): t for t in read(src / (prefix + "_bounds.csv"))}
    expected = set()
    maximum = F(0)
    for d, t in zip(sectors(k, r), intervals, strict=True):
        assert int(t["r"]) == r and int(t["d"]) == d and t["X"] == X
        lo, hi = int(t["start"]), int(t["stop"])
        assert lo == {4: 45, 5: 25, 6: 15 if k == 5 else 11}[r]
        assert hi - lo == int(t["added"]) > 0
        j = ceil(-lead(k, r, d))
        for u, w in [("first_q", lo), ("last_q", hi - 1), ("first_excluded_q", hi)]:
            assert F(t[u]) == lead(k, r, d) + j + w
        part = {(r, d, j + h) for h in range(lo, hi)}
        assert (
            max(F(certificates[z]["total_upper"]) for z in part)
            == F(t["max_total_upper"])
            < F(1, 2)
        )
        maximum = max(maximum, F(t["max_total_upper"]))
        expected.update(part)
    assert expected == certificates.keys()
    files, products, over = columns(src, X, r, "longer")
    fields = list(next(records(files)))
    low = {}
    for a in range(1, r // 2 + 1):
        tag = "j100" if a == 3 else "j1000"
        for t in read(src / f"{X}_r{a}_{tag}.csv"):
            low[key(t)] = t
    seen = set()
    factors = []
    for t in records(files):
        assert list(t) == fields and t["X"] == X
        z = key(t)
        assert z not in seen and lead(k, r, z[1]) + z[2] == F(t["q_power"])
        assert int(t["mu"]) == (-z[1]) % (k * r)
        seen.add(z)
        if z not in expected:
            continue
        b = certificates[z]
        assert (
            t["q_power"] == b["q_power"] and t["Omega_constant"] == b["Omega_constant"]
        )
        cover = F(0)
        for u, n in covers(k, *z):
            q = low[u]
            cover += F(q.get("Omega", q.get("Omega_constant"))) / (n * n)
            if u[0] == 3:
                for a, v in q.items():
                    if a.startswith("u_") and int(v):
                        factors.append((z, a, F(v) / (n * n)))
        assert (
            cover
            == F(b["cover_constant"])
            == F(t["multicover" if r < 6 else "multicover_constant"])
        )
        assert int(t["Omega_constant"]) + cover == F(t["bar_Omega_constant"])
        assert F(b["distance_upper"]) <= F(b["total_upper"]) and F(
            b["radius_upper"]
        ) <= F(b["total_upper"])
    assert seen == {
        (r, d, j)
        for d, t in enumerate(intervals)
        for j in range(ceil(-lead(k, r, d)) + int(t["stop"]))
    }
    nprod = 0
    if r == 6:
        assert sorted(factors) == sorted(
            (key(t), t["parameter"], F(t["coefficient"])) for t in records([over[-1]])
        )
        cases = Counter()
        for t in records(p for p in products if "longer_products" in p.name):
            a, b = t["left"], t["right"]
            assert a <= b and a in fields and b in fields
            assert t["factor"] == ("product" if a != b else "binomial2") and int(
                t["coefficient"]
            )
            cases[key(t)] += 1
            nprod += 1
        assert cases.keys() == expected
    print(
        X,
        r,
        len(seen),
        "rows",
        len(expected),
        "added",
        nprod,
        "products",
        len(factors),
        "cover terms",
        float(maximum),
        "maximum",
        flush=True,
    )
    return seen


def run(k, top):
    X = name(k)
    src = locate(X)
    rows = set().union(*(test(k, r) for r in range(4, top + 1)))
    for mode in ("combined", "combined_gv"):
        v = {
            u: ((23 * i + 9) % 47) - 23
            for i, u in enumerate(sorted(coordinates(src, top, mode)))
        }
        out = {
            tuple(t[1:4]): t
            for t in assignment(src, X, top, v, mode == "combined_gv", "longer")
        }
        assert {z for z in out if z[0] >= 4} == rows
        for t in assignment(src, X, top, v, mode == "combined_gv", True):
            assert t == out[tuple(t[1:4])]
        print(X, mode, "old rows unchanged, all assigned divisors checked", flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("k", type=int, nargs="+", choices=(2, 3, 5))
    p.add_argument("--through", type=int, choices=(4, 5, 6), default=6)
    a = p.parse_args()
    for k in a.k:
        run(k, a.through)
