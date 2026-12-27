"""One and two extra losses in degree fourteen. See QUINTIC_FOURTEEN.md."""

import argparse
from math import comb
from pathlib import Path

# isort: off
from common import name, read, write
from incidence import P
from geometry import MODELS, lines, m, points
from lift import energy
from minimal_surface import surplus
from neutral_frames import factors
from projection import profiles, reverse
from projection_height import test
from quadric_frames import top
from restricted import folder
from surface_flags import parts

STEM = "quintic_fourteen"


def support():
    n = 14
    assert P(5, n) == 25 and top(5, n) == 21
    assert all(2 * P(5, b) < b for b in range(1, 4)) and 2 * P(5, 4) == 4
    rows = []
    for j in range(3):
        v = 21 - j
        ok, audit = test(5, n, v, commuting=True)
        assert ok and all(not r[-1] for r in audit)
        h = []
        for w, L in profiles(5, 2, 4, energy(5, 2, n) + j, True):
            dual = reverse(L, 5)
            if dual[0] != (1, 0) and surplus(dual, 0) <= w:
                h.append((w, L))
        assert h == (
            [] if j == 0 else [(j - 1, ((2, -1), (2, -2), (2, -4), (2, -6), (2, -8)))]
        )
        chi = 2 * m(5, 3) - 3 * m(5, 2) - 3 - v
        assert chi == 1 + j
        rows.append(
            (
                "X5",
                n,
                4 + j,
                v,
                sum(r[-2] for r in audit),
                len(h),
                h[0][0] if h else "",
                chi,
            )
        )
    return rows


def pencil():
    e = MODELS[5][2]
    b = m(5, 1) * 3 - 1
    assert b == 14
    return [(b - j) * points(2 * e, j) for j in range(3)]


def nets():
    e = MODELS[5][2]
    s = m(5, 1)
    h = 2 * s - 3
    base = comb(h, 3)
    off = 2 * comb(h - 1, 3)
    on = 3 * comb(h - 1, 3)
    marked = (e - 2) * off + 2 * on
    quadratic = (comb(3, 2) - 2) * comb(2 * s - 4, 3)
    net = [0, base, marked + quadratic]
    pieces = [
        ("line", 1, 1, base),
        ("line_mark_off", 2, e - 2, off),
        ("line_mark_on", 2, 2, on),
        ("quadratic", 2, comb(3, 2) - 2, comb(2 * s - 4, 3)),
    ]
    return net, pieces


def run(dest, gv):
    X = name(5)
    src = folder(X)
    out = src if dest is None else dest / X
    out.mkdir(parents=True, exist_ok=True)
    A = factors(5, src, False)
    N = lines(5)
    e = MODELS[5][2]
    d = 14
    write(
        out / (STEM + "_support.csv"),
        "X degree loss genus_minus_one removed_cubic quadric_profiles slack characteristic",
        support(),
    )
    frames = pencil()
    net, pieces = nets()
    write(
        out / (STEM + "_nets.csv"),
        "locus extra base weight contribution",
        [(z, j, r, h, r * h) for z, j, r, h in pieces],
    )
    point = []
    corr = []
    for j in range(3):
        # Restore the point factor for the unmarked and once-marked net separately.
        with_points = sum(net[a] * points(e, j - a) for a in range(j + 1))
        signed = -frames[j] - with_points
        subtract = sum(corr[a] * points(e, j - a) for a in range(j))
        corr.append(signed - subtract)
        point.append(
            (
                X,
                d,
                4 + j,
                points(2 * e, j),
                14 - j,
                -frames[j],
                -with_points,
                signed,
                subtract,
                corr[j],
            )
        )
    write(
        out / (STEM + "_frames.csv"),
        "X degree loss quot width pencil net full lower correction",
        point,
    )
    records = []
    base = []
    new = []
    for i in range(7):
        plane = 0
        for row in parts(5, d, i, 4, A):
            assert row[4] > 0
            plane += row[-1]
            records.append((X, d, i, *row))
        delta = N * corr[i - 4] if i >= 4 else 0
        value = plane + delta
        if i < 5:
            assert value == A[d, i]
        else:
            assert (d, i) not in A
            new.append((X, d, i, "", value))
        base.append((X, d, i, plane, delta, value))
    write(
        out / (STEM + "_plane.csv"),
        "X degree loss x onset primitive_loss residual_loss width primitive B contribution",
        records,
    )
    write(out / (STEM + ".csv"), "X degree loss plane additional B", base)
    header = "X degree loss factor coefficient"
    write(out / (STEM + "_terms.csv"), header, new)
    print(X, [(r[2], r[-1]) for r in new], flush=True)
    if gv:
        series = {
            int(r["loss"]): int(r["B"])
            for r in read(src / "dual_gv_curves.csv")
            if int(r["degree"]) == d and r["status"] == "series"
        }
        checks = []
        for _, _, i, _, value in new:
            assert value == series[i]
            checks.append((X, d, i, value, series[i], 0))
        write(
            out / (STEM + "_checks.csv"),
            "X degree loss geometry series difference",
            checks,
        )
        write(out / (STEM + "_gv_terms.csv"), header, [])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--dest", type=Path)
    p.add_argument("--gv", action="store_true")
    a = p.parse_args()
    run(a.dest, a.gv)
