"""Read the published coefficient families back, including higher orders and covers."""

import argparse
from collections import Counter
from math import ceil

from common import MODELS, F, covers, key, lead, name, read, sectors
from read_six import columns, evaluate, locate, records
from restricted import expand


def check(k, stop):
    model = name(k)
    p = locate(model)
    info = {key(t): t for t in read(p / "polar.csv")}
    stronger = {
        key(t): int(t["Omega"]) for t in read(p / "restricted_polar.csv") if t["Omega"]
    }
    vals = {
        t["coordinate"]: (-1) ** i * (1 + i % 11)
        for i, t in enumerate(read(p / "restricted_coordinates.csv"))
        if int(t["r"]) <= stop
    }
    inputs = expand(p, vals, stop)
    integer = {
        key(t): int(t["Omega"])
        for r in (1, 2)
        for t in read(p / f"{model}_r{r}_j1000.csv")
    }
    for r in range(3, stop + 1):
        extended = 3 <= r <= 6 or (r == 7 and k in (2, 3))
        files, _prod, _cov = columns(p, model, r, extended)
        free = {
            t["parameter"]
            for u, t in info.items()
            if u[0] <= r and t["status"] == "free"
        }
        for f in files:
            z = next(records([f]))
            assert {a for a in z if a.startswith("u_")} == free
        y = {a: inputs[a] for a in free}
        extra = Counter()
        previous = {}
        if r == 4 and k == 5:
            previous = {key(t): t for t in read(p / "X5_r4_next2.csv")}
            for t in records(files[1:]):
                if key(t) in previous:
                    assert previous.pop(key(t)) == t
            assert not previous
        seen = set()
        for row in evaluate(p, model, y, r, extended):
            X, R, d, j, mu, q, n, c, b, integer_status, _bar_status = row
            u = (R, d, j)
            assert (
                X == model
                and R == r
                and d in sectors(k, r)
                and int(mu) == (-d) % (k * r)
            )
            assert F(q) == j + lead(k, r, d) and n + c == b and u not in integer
            assert c == sum((F(integer[v], m * m) for v, m in covers(k, *u)), F(0)), u
            if F(q) < 0:
                slot = info[u]
                if slot["status"] == "free":
                    assert n == y[slot["parameter"]] and integer_status == "assigned"
                if slot["Omega"]:
                    assert (
                        n == int(slot["Omega"])
                        and integer_status == "fixed_under_assumptions"
                    )
                if u in stronger:
                    assert stronger[u] == n
            else:
                extra[d] += 1
            integer[u] = n
            seen.add(u)
        count = {
            3: None,
            4: 45,
            5: 25,
            6: 15 if k == 5 else 11,
            7: {2: 6, 3: 7, 5: 4}[k],
            8: {2: 2, 3: 3, 5: None}[k],
        }[r]
        assert {u for u in info if u[0] == r} <= seen
        if r != 8 or k != 5:
            assert seen == {
                (r, d, j)
                for d in sectors(k, r)
                for j in range(201 if r == 3 else ceil(-lead(k, r, d)) + count)
            }
        else:
            assert sum(extra.values()) == 38
            assert seen == {
                (r, d, j)
                for d in sectors(k, r)
                for j in range(ceil(-lead(k, r, d)) + extra[d])
            }
        print(
            model,
            r,
            len(seen),
            sum(extra.values()),
            "orders and covers checked",
            flush=True,
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--k", nargs="+", type=int, choices=list(MODELS), default=list(MODELS)
    )
    parser.add_argument("--stop", type=int, choices=range(3, 9), default=6)
    opts = parser.parse_args()
    for k in opts.k:
        check(k, opts.stop)
