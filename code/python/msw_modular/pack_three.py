"""Validate the support of the response three ranks below and collect by target."""

from common import ROOT, key, name, read, write
from export import data, directory, found
from sixth_export import free_at


def process(k):
    known = found(k)
    model = name(k)
    rows = []
    header = "r d j input_r input_d input_j rank3_d rank3_j coefficient"
    short = set(free_at(k, 3, known))
    for r in range(7, 11):
        targets = set(data(k, r, known)[1])
        if not targets:
            assert (k, r) == (3, 8)
            continue
        a = r - 3
        free = set(free_at(k, a, known))
        path = ROOT / "basis" / "extra" / f"{model}_response3_{r}.csv"
        part = read(path)
        seen = set()
        bare = set()
        for t in part:
            assert list(t) == header.split()
            v, d, j = key(t)
            assert v == r and (d, j) in targets
            assert (
                int(t["input_r"]) == a
                and (int(t["input_d"]), int(t["input_j"])) in free
            )
            assert bool(t["rank3_d"]) == bool(t["rank3_j"])
            if t["rank3_d"]:
                assert (int(t["rank3_d"]), int(t["rank3_j"])) in short
            else:
                bare.add((d, j))
            assert int(t["coefficient"]) != 0
            u = tuple(t.values())
            assert u[:-1] not in seen
            seen.add(u[:-1])
            rows.append(u)
        assert bare == targets
        print(model, r, len(part), len(targets), len(free), flush=True)
    write(directory(k) / "response_three.csv", header, rows)
    print(model, "total", len(rows), flush=True)


if __name__ == "__main__":
    import sys

    for k in map(int, sys.argv[1:] or [2, 3, 5]):
        process(k)
