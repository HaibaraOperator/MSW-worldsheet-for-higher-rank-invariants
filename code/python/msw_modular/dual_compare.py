"""Compare the two new tables and propagate the one remaining elementary X5 difference."""

from collections import defaultdict

from common import key, name, read, write
from dual_curves import extend, numbers
from dual_poly import dual
from shared import terms


def compare(k, src, out, A, heights, sec, B):
    ordinary = read(out / "dual_polar.csv")
    gv = read(out / "dual_gv_polar.csv")
    rows = [
        (x, y)
        for x, y in zip(ordinary, gv, strict=True)
        if x["Omega"] and x["Omega"] != y["Omega"]
    ]
    assert all(key(x) == key(y) and y["Omega"] for x, y in rows)
    if k != 5:
        assert not rows
        return
    revised = numbers(B)
    changed = {z: revised[z] for z in A if z in revised and A[z] != revised[z]}
    assert set(changed) == {(6, 3)}
    corrected = A | changed
    expanded = extend(k, corrected, heights)
    C = numbers(expanded)
    old = defaultdict(list)
    for t in read(src / "boundary_pairs.csv"):
        old[key(t)].append(("full", int(t["x"]), int(t["y"]), int(t["cost"]), 0))
    both = {u: E for u, i, E, L, why in sec if E}
    result = []
    for x, y in rows:
        u = key(x)
        r, d, _ = u
        i = int(x["loss"])
        if u in both:
            row = dual(k, r, d, i, both[u], C, expanded)[2]
        else:
            if u not in old:
                from surface_test import check

                assert d == 0
                old[u] = check(k, r, d, i)[0]
                assert old[u]
            row = terms(k, r, d, i, old[u], C)
        assert row == {(): int(y["Omega"])}, (u, row, y)
        diff = int(y["Omega"]) - int(x["Omega"])
        result.append((name(k), *u, x["q_power"], x["Omega"], y["Omega"], diff))
    write(
        out / "dual_gv_compare.csv",
        "X r d j q_power geometric_Omega gv_Omega difference",
        result,
    )
