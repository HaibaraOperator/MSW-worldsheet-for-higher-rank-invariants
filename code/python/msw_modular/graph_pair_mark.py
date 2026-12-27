"""Conditional graph-net calculation with a vertical pair on X6 and X8."""

import argparse
from math import comb
from pathlib import Path

# isort: off
from common import name, read, write
from incidence import P, sign
from geometry import MODELS, lines, m
from graph_nets import check
from lift import energy
from minimal_surface import surplus
from neutral_frames import factors
from projection import profiles, reverse
from projection_height import test
from restricted import folder
from surface_flags import parts

STEM = "graph_pair_mark"


def support(k):
    L, _ = check(k)
    n = 3 * k - 1
    i = k + 1
    v = P(k, n) - i
    assert test(k, n, v)[0]
    assert 2 * m(k, 3) - 3 * m(k, 2) - 3 - v == 3
    rows = []
    for w, h in profiles(k, 2, k - 1, energy(k, 2, n) + 2, True):
        dual = reverse(h, 5)
        if dual[0] == (1, 0) or surplus(dual, 0) > w:
            continue
        assert (w == 1 and h == L) or (
            k == 3 and w == 0 and h == ((3, -3), (2, -6), (1, -4))
        )
        rows.append((name(k), n, i, v, w, " ".join(f"{a}/{b}" for a, b in h)))
    assert len(rows) == k - 1
    return rows


def pieces(k):
    e = MODELS[k][2]
    # Four intersections of the graph with its residual. On the triple
    # cover the residual is elliptic. On the double cover it is a line.
    h = 2 + (0 if k == 3 else 2) - 4
    off = (e - h, 2, 2)
    residual = (h - 2, 2, 1)
    line = (2 - 4, 3, 3)
    contact = (4, 3, 2)
    records = []
    for label, (u, r, a) in zip(
        ("away", "other_sheets", "graph", "contact"),
        (off, residual, line, contact),
        strict=True,
    ):
        fibre = (r - a) * comb(5, 3) + a * comb(4, 3)
        records.append((label, u, r, a, fibre))
    records.append(("quadratic", comb(3, 2) - 2, "", "", comb(4, 3)))
    pairs = 4 - 2 if k == 2 else e - h
    # At the transverse vertical defect fix the relation through the line
    # and the additional base point. The other two relations form a plane.
    records.append(("vertical_reverse", pairs, "", "", comb(3, 2) * 2))
    return records


def run(k, dest, gv):
    X = name(k)
    src = folder(X)
    out = src if dest is None else dest / X
    out.mkdir(parents=True, exist_ok=True)
    n = 3 * k - 1
    i = k + 1
    N = lines(k)
    A = factors(k, src, False)
    write(
        out / (STEM + "_support.csv"),
        "X degree loss genus_minus_one slack plane_list",
        support(k),
    )
    plane = list(parts(k, n, i, k - 1, A))
    assert all(t[4] > 0 for t in plane)
    H = sum(t[-1] for t in plane)
    write(
        out / (STEM + "_plane.csv"),
        "X degree loss x onset primitive_loss residual_loss width primitive B contribution",
        [(X, n, i, *t) for t in plane],
    )
    counts = pieces(k)
    K = sign(k) * N
    write(
        out / (STEM + "_pieces.csv"),
        "X degree loss locus base target_rank evaluation_rank weight signed_lines contribution",
        [(X, n, i, *t, K, K * t[1] * t[-1]) for t in counts],
    )
    M = K * sum(t[1] * t[-1] for t in counts[:-1])
    R = K * counts[-1][1] * counts[-1][-1]
    B = H + M + R
    (frame,) = read(src / "frame.csv")
    assert frame["curve"] == f"b_{n}_{i}"
    I = int(frame["constant"]) + int(frame["multiplier"]) * B
    write(
        out / (STEM + ".csv"),
        "X degree loss plane net before_reverse vertical_reverse B r d j Omega",
        [(X, n, i, H, M, H + M, R, B, 3, 1, frame["j"], I)],
    )
    header = "X degree loss factor coefficient"
    write(out / (STEM + "_terms.csv"), header, [(X, n, i, "", B)])
    print(X, "before reverse", H + M, "B", B, "Omega", I, flush=True)
    if gv:
        (v,) = (
            r
            for r in read(src / "dual_gv_curves.csv")
            if (r["degree"], r["loss"]) == (str(n), str(i))
        )
        assert v["status"] == "series" and int(v["B"]) == B
        assert int(read(src / "frame_gv.csv")[0]["Omega"]) == I
        write(
            out / (STEM + "_checks.csv"),
            "X degree loss geometry series difference",
            [(X, n, i, B, v["B"], 0)],
        )
        write(out / (STEM + "_gv_terms.csv"), header, [])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--dest", type=Path)
    p.add_argument("--gv", action="store_true")
    a = p.parse_args()
    for k in (2, 3):
        run(k, a.dest, a.gv)
