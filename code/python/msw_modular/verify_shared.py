"""Check all reduced-coordinate expressions and the integer divisibility test."""

from common import ROOT, inputs, key, name, read
from incidence import evaluate, seed, signatures
from read_shared import apply, load


def check(k):
    root = ROOT / "basis" / name(k)
    summary = read(root / "curve_counts.csv")
    table = read(root / "curve_substitutions.csv")
    original = {key(q): q for q in read(root / "polar.csv")}
    ind = read(root / "curve_coordinates.csv")
    assert len({t["parameter"] for t in table}) == len(table)
    piv, rows = load(root)
    assert len(rows) == len(table) and len(piv) == len(ind)
    B0, _, _ = seed(k, max(12, max(int(z["loss"]) for z in table)), inputs(k))
    for z in read(root / "curve_constants.csv"):
        assert B0[int(z["d"]), int(z["loss"])] == int(z["B"])
    assert sum(int(z["eliminated"]) for z in summary) == len(table) - len(ind)
    for z in table:
        t = original[key(z)]
        assert t["status"] == "free" and t["parameter"] == z["parameter"]
    for test in (1, 2):
        B = {
            a: (-1) ** (l + test) * ((5 * l + 7 * test * l * l + 17) % 101 + test)
            for l, (a, u, w) in enumerate(piv)
        }
        _, U = apply(root, B)
        by_charge = B0 | {
            (int(t["degree"]), int(t["loss"])): B[t["curve"]] for t in ind
        }
        for t in table:
            r, d, _j = key(t)
            i = int(t["loss"])
            v = evaluate(k, r, d, i, signatures(k, r, d, i), by_charge)
            assert v[0] == U[t["parameter"]]
        for r in range(5, 11):
            active = [(z, v) for z, v, w in piv if int(v.split("_")[1]) <= r]
            small = {z: U[z] for v, z in active}
            b, u = apply(root, small, r, source="u")
            assert b == {z: B[z] for z, v in active}
            assert u == {v: t for v, t in U.items() if int(v.split("_")[1]) <= r}
        small[piv[0][1]] += 1
        try:
            apply(root, small, source="u")
        except ValueError as e:
            assert "divisor" in str(e)
        else:
            raise AssertionError("altered pivot went undetected")
    print(
        name(k),
        len(piv),
        "recoverable curve parameters",
        len(table),
        "tested polar substitutions",
        flush=True,
    )


if __name__ == "__main__":
    for k in (5, 3, 2):
        check(k)
