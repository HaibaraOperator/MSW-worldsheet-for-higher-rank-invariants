"""Read the three fixed-polynomial CSVs and validate their charge and cover conventions."""

import sys
from concurrent.futures import ProcessPoolExecutor

from common import (
    MODELS,
    ROOT,
    F,
    Path,
    charge,
    covers,
    key,
    name,
    read,
    sectors,
    write,
)


def extract(item):
    k, data = item
    model = name(k)
    rows = read(data / model / (model + ".csv"))
    table = {}
    for row in rows:
        r, d, j = key(row)
        if r > 10:
            continue
        q1, qh, chi = charge(k, r, d, j)
        assert (q1, qh, chi) == (F(row["q1"]), -F(row["q_power"]), int(row["chi"]))
        assert d in sectors(k, r) and qh > 0 and j >= 0
        assert (r, d, j) not in table
        table[r, d, j] = (
            int(row["Omega"]),
            F(row["bar_Omega"]),
            "fixed_msw",
            row["cell"],
            row["geometry"],
        )
    for (r, d, j), (x, y, *_) in table.items():
        assert y - x == sum(F(table[t][0], n * n) for t, n in covers(k, r, d, j))
    write(
        ROOT / "inputs" / (model + ".csv"),
        "X r d j Omega bar_Omega source flag method",
        [(model, *t, *v) for t, v in sorted(table.items())],
    )
    return model, len(table)


if __name__ == "__main__":
    with ProcessPoolExecutor(3) as pool:
        for x in pool.map(extract, [(k, Path(sys.argv[1])) for k in MODELS]):
            print(*x)
