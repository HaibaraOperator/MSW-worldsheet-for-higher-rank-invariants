"""Test how rank-ten inputs move all polar pivots, keeping lower ranks fixed."""

import argparse
from collections import Counter

from common import key
from read_combined import assignment
from read_dual import coordinates
from read_six import locate
from read_ten import family_records
from verify_steps import stream


def check(model, gv):
    prefix = "combined_gv" if gv else "combined"
    src = locate(model)
    fields = sorted(coordinates(src, 10, prefix))
    # A deliberately nonphysical signed assignment, identical on repeated runs.
    values = {a: (i**3 + 3 * i + 6) % 19 - 9 for i, a in enumerate(fields)}
    size = sum(int(t["polar"]) for t in stream(src / f"{prefix}_summary.csv"))

    def evaluate():
        result = {}
        for _, r, d, j, q, _, n, c, total in assignment(src, model, 10, values, gv):
            assert q < 0 and n + c == total
            assert (r, d, j) not in result
            result[r, d, j] = (n, c)
        assert len(result) == size
        return result

    earlier = evaluate()
    witnesses = [t for t in stream(src / f"{prefix}_witness.csv") if t["r"] == "10"]
    steps = {}
    for t in witnesses:
        param = t["parameter"]
        assert param in values and param.startswith("u_10_")
        if param not in steps:
            steps[param] = (-2) ** (len(steps) + 1)
    targets = {key(t) for t in witnesses}
    response = Counter()
    for t in family_records(src):
        if t["first"] in steps:
            assert not t["second"] and not t["third"]
            response[key(t)] += int(t["coefficient"]) * steps[t["first"]]
    assert set(response) == targets
    for t in stream(src / f"{prefix}_polar.csv"):
        a = t["parameter"]
        if a in steps:
            assert t["status"] == "input" and key(t) not in targets
            response[key(t)] = steps[a]
    assert len(response) == len(targets) + len(steps)
    for a, z in steps.items():
        values[a] += z
    later = evaluate()
    assert later.keys() == earlier.keys()
    for u, (n, c) in earlier.items():
        assert later[u] == (n + response[u], c), u
    print(
        model,
        prefix,
        len(fields),
        "inputs",
        size,
        "polar positions",
        len(targets),
        "pivots",
        flush=True,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("models", nargs="*", default=["X5", "X6", "X8"])
    args = p.parse_args()
    for model in args.models:
        if model not in ("X5", "X6", "X8"):
            p.error("Expected X5, X6 or X8")
        for gv in (False, True):
            check(model, gv)
