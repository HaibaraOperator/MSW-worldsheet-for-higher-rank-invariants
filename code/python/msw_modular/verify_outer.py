"""Recheck all auxiliary ideals via the two-sided slope budget at the fixed polynomial."""

import argparse
from math import floor
from pathlib import Path

# isort: off
from common import F, name, read, key
from incidence import P
from lift import raw_maps, first, tail, m
from minimal_surface import avoid_any
from restricted import folder
from surface_test import negative
from verify_sections import main as sections


def run(k, src):
    sections(k, src, "outer_axes")
    g = read(src / "outer_axes_genus.csv")
    assert len(g) == 40 * k
    seen = set()
    for t in g:
        n, a = int(t["degree"]), int(t["first_equation"])
        assert (n, a) not in seen
        seen.add((n, a))
        assert int(t["P"]) == P(k, n)
        assert int(t["tail"]) == 9 * n - m(k, 9) + tail(k, n, 10, n) < P(k, n)
        assert int(t["bound"]) == first(k, n, a) == P(k, n) - int(t["gap"]) < P(k, n)
    assert seen == {(n, a) for n in range(13 * k + 1, 18 * k + 1) for a in range(2, 10)}
    expected = []

    def resolve(k, y, budget, cut):
        target = P(k, y) - budget
        assert avoid_any(k, y, cut) < target
        return cut

    for row in read(src / "outer_axes_polar.csv"):
        r, d, j = key(row)
        i = int(row["loss"])
        for n, a, t, s, L, R in raw_maps(k, r, d, i, F(0)):
            if max(L, R) < 13 * k + 1:
                continue
            assert (n, a, t, s) == (1, -1, 0, r)
            assert R < 18 * k + 1
            used = set()
            for label, x, y, cost, b, z, _ in negative(
                k, r, d, i, t, s, L, R, resolve=resolve, proposal=True
            ):
                assert label == "divide" and 2 * r * z < (r - 1) * (k * r - 2 * d)
                assert x not in used and x <= L and y == x + k * r + d <= R
                used.add(x)
                target = P(k, y) - b
                expected.append(
                    (
                        name(k),
                        r,
                        d,
                        j,
                        i,
                        L,
                        R,
                        x,
                        y,
                        b,
                        target,
                        z + d,
                        avoid_any(k, y, z + d),
                        "minimal",
                    )
                )
            assert used == {
                x
                for x in range(floor(L) + 1)
                if r * x + P(k, d + k * r) - P(k, x) - P(k, x + d + k * r) <= i
            }
    actual = read(src / "outer_axes_degrees.csv")
    assert sorted(tuple(map(str, line)) for line in expected) == sorted(
        tuple(t.values()) for t in actual
    )
    print(name(k), len(g), "genus checks", len(expected), "auxiliary pairs", flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--dest", type=Path)
    ap.add_argument("--k", type=int, choices=(2, 3, 5), nargs="+", default=(2, 3, 5))
    args = ap.parse_args()
    for k in args.k:
        run(k, folder(name(k)) if args.dest is None else args.dest / name(k))
