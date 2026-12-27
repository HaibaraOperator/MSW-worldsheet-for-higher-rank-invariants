"""Pencils on and off the quintic at degree ten. See TEN_POINT.md."""

import argparse
from math import comb
from pathlib import Path

# isort: off
from common import read, write
from incidence import P
from geometry import MODELS
from lift import energy
from minimal_surface import surplus
from neutral_frames import factors
from projection import profiles, reverse
from projection_height import test
from restricted import folder
from surface_flags import parts

STEM = "ten_point"


def support():
    out = []
    for i in (4, 5):
        assert test(5, 10, P(5, 10) - i, commuting=True)[0]
        z = []
        for w, L in profiles(5, 2, 0, energy(5, 2, 10) + i, True):
            if L[0] == (1, 0):
                continue
            dual = reverse(L, 5)
            if dual[0] == (1, 0) or surplus(dual, 0) > w:
                continue
            z.append((w, L))
            out.append(("X5", 10, i, 15 - i, w, " ".join(f"{a}/{b}" for a, b in L)))
        assert len(z) == i - 3
        assert (i - 4, ((3, -3), (2, -4), (2, -6), (3, -12))) in z
        if i == 5:
            assert (0, tuple((2, -b) for b in range(1, 10, 2))) in z
    return out


def pieces():
    e = MODELS[5][2]
    H = comb(4, 2)
    K = H - 3
    U = comb(H, 2)
    return [
        (4, "on", e, U),
        (5, "on_separate", e * (e - 1), K * (H - 1)),
        (5, "on_centre_column", e, K * (H - 1)),
        (5, "on_centre_local", e, U),
        (5, "outside", 5 - e, U),
    ]


def run(dest, gv):
    X = "X5"
    src = folder(X)
    out = src if dest is None else dest / X
    out.mkdir(parents=True, exist_ok=True)
    A = factors(5, src, False)
    write(
        out / (STEM + "_support.csv"),
        "X degree loss genus_minus_one slack plane_list",
        support(),
    )
    counts = pieces()
    write(
        out / (STEM + "_pieces.csv"),
        "X degree loss locus base weight contribution",
        [(X, 10, i, t, p, w, -p * w) for i, t, p, w in counts],
    )
    records = []
    base = []
    for i in range(6):
        plane = 0
        for row in parts(5, 10, i, 2, A):
            assert row[4] > 0
            plane += row[-1]
            records.append((X, 10, i, *row))
        delta = -sum(p * w for j, t, p, w in counts if j == i)
        B = plane + delta
        if i < 5:
            assert B == A[10, i]
        else:
            assert (10, i) not in A
        base.append((X, 10, i, plane, delta, B))
    write(
        out / (STEM + "_plane.csv"),
        "X degree loss x onset primitive_loss residual_loss width primitive B contribution",
        records,
    )
    write(out / (STEM + ".csv"), "X degree loss plane additional B", base)
    header = "X degree loss factor coefficient"
    write(out / (STEM + "_terms.csv"), header, [(X, 10, 5, "", B)])
    (r,) = read(src / "alternating.csv")
    assert r["curve"] == "b_10_5"
    index = int(r["constant"]) + B * int(r["multiplier"])
    print(X, "B", B, "Omega", index, flush=True)
    if gv:
        (row,) = (
            t
            for t in read(src / "dual_gv_curves.csv")
            if (t["degree"], t["loss"]) == ("10", "5")
        )
        (old,) = read(src / "alternating_gv.csv")
        assert (
            row["status"] == "series"
            and B == int(row["B"])
            and int(old["Omega"]) == index
        )
        write(
            out / (STEM + "_checks.csv"),
            "X degree loss geometry series difference r d j Omega",
            [(X, 10, 5, B, row["B"], 0, 3, 5, 8, index)],
        )
        write(out / (STEM + "_gv_terms.csv"), header, [])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--dest", type=Path)
    p.add_argument("--gv", action="store_true")
    a = p.parse_args()
    run(a.dest, a.gv)
