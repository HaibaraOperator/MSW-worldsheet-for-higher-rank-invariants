"""Curves of degree 3k with one and two marks. See MARKED_NETS.md."""

import argparse
from collections import defaultdict
from math import comb
from pathlib import Path

# isort: off
from common import name, read, write
from incidence import P, sign
from geometry import MODELS, m
from lift import energy, tail
from minimal_surface import avoid, surplus
from neutral_frames import factors
from projection import profiles, reverse
from quadric_frames import top
from restricted import folder
from surface_flags import parts

STEM = "marked_nets"
VERT = "vertical_nets"


def grass(n, a):
    """Cell polynomial value and derivative at 1."""
    x = comb(n, a)
    return x, x * a * (n - a) // 2


def bad(n, z):
    x, y = grass(z, 3)
    a, b = grass(z, 2)
    c, d = grass(n - z, 1)
    return x + a * c, y + a * d + b * c + a * c * (z - 2)


def quotient(n, blocks, derivative=1):
    x, y = grass(n, 3)
    for z, u, v in blocks:
        a, b = bad(n, z)
        x -= u * a
        y -= v * a + u * b
    if not derivative:
        return x
    assert x == 0 and y % derivative == 0
    return y // derivative


def weights(s):
    free = quotient(2 * s, [(s, 2, 1)], 2)
    one = quotient(2 * s - 1, [(s, 1, 0), (s - 1, 1, 1)])
    n = 2 * s - 2
    same = quotient(n, [(s, 1, 0), (s - 2, 1, 1)])
    diff = quotient(n, [(s - 1, 2, 0), (s - 2, 0, 1)])
    jet = quotient(n, [(s - 1, 1, 0), (s - 2, 1, 1)], 0)
    split = quotient(n, [(s - 1, 2, 1)], 2)
    # Vertical pairs with coincident quotient rows have one linear condition.
    # For distinct rows remove a base point from both systems.
    vert_two = one + 2 * split - same - diff
    vert_jet = one - same - jet
    assert vert_two == vert_jet
    return free, one, same, diff, jet, split, vert_two


def support(k):
    d = 3 * k
    v = 2 * m(k, 3) - 3 * m(k, 2)
    assert P(k, d) - k == v == top(k, d)
    h = max(
        [avoid(k, d, a, k - 1) for a in range(3, 10)]
        + [9 * d - m(k, 9) + tail(k, d, 10, d)]
    )
    assert h < v - 2
    data = []
    for j in range(3):
        lists = []
        for w, L in profiles(k, 2, k, energy(k, 2, d) + j, True):
            dual = reverse(L, 5)
            if dual[0] != (1, 0) and surplus(dual, 0) <= w:
                lists.append((w, L))
        expected = tuple((2, -2 * t * MODELS[k][3]) for t in range(k))
        assert lists == ([(0, expected)] if j == 2 else [])
        data.append(
            (
                name(k),
                d,
                k + j,
                v - j,
                h,
                len(lists),
                " ".join(f"{p}/{q}" for p, q in expected) if lists else "",
            )
        )
    return data


def run(k, dest, gv):
    X = name(k)
    src = folder(X)
    out = src if dest is None else dest / X
    out.mkdir(parents=True, exist_ok=True)
    A = factors(k, src, False)
    d = 3 * k
    s = m(k, 1)
    e = MODELS[k][2]
    V = {2: 4, 3: e, 5: 0}[k]
    a, b, c, f, g, h, t = weights(s)
    logs = defaultdict(list)
    logs["support"] = support(k)
    terms = [
        ("unmarked", 0, 1, a),
        ("one", 1, e, b),
        ("two_separate", 2, e * (e - 1) // 2, c + f),
        ("tangent", 2, 3 * e, c + g),
        ("split", 2, e, h),
        ("vertical", 2, V, t),
    ]
    if V:
        assert s == 4
        terms.append(("vertical_dual", 2, V, (s - 1) * comb(s - 1, 2)))
    delta = defaultdict(int)
    for locus, j, base, weight in terms:
        add = sign(k) * base * weight
        logs["pieces"].append((X, d, k + j, locus, base, weight, sign(k), add))
        delta[k + j] += add
    logs["weights"] = [(X, s, a, b, c, f, g, h, t)]
    values = {}
    for i in range(k + 3):
        plane = 0
        for row in parts(k, d, i, k - 1, A):
            assert row[4] > 0
            plane += row[-1]
            logs["plane"].append((X, d, i, *row))
        B = plane + delta[i]
        if i <= k:
            assert B == A[d, i]
            status = "control"
        else:
            assert (d, i) not in A
            status = VERT if V and i == k + 2 else STEM
            values[i] = (status, B)
        logs["main"].append((X, d, i, plane, delta[i], B, status))
    for tag, header in {
        "support": "X degree loss genus_minus_one higher_bound candidates plane_list",
        "weights": "X s free one same distinct jet split vertical_increment",
        "pieces": "X degree loss locus base weight sign contribution",
        "plane": "X degree loss x onset primitive_loss residual_loss width primitive B contribution",
        "main": "X degree loss plane additional B status",
    }.items():
        write(
            out / (STEM + ("" if tag == "main" else "_" + tag) + ".csv"),
            header,
            logs[tag],
        )
    header = "X degree loss factor coefficient"
    steps = [STEM, VERT] if V else [STEM]
    for step in steps:
        write(
            out / (step + "_terms.csv"),
            header,
            [(X, d, i, "", v) for i, (tag, v) in values.items() if tag == step],
        )
    print(X, d, values, flush=True)
    if not gv:
        return
    series = {
        int(r["loss"]): int(r["B"])
        for r in read(src / "dual_gv_curves.csv")
        if int(r["degree"]) == d and r["status"] == "series"
    }
    checks = []
    for i, (tag, B) in values.items():
        assert series[i] == B
        checks.append((X, d, i, tag, B, series[i], 0))
    write(
        out / (STEM + "_checks.csv"),
        "X degree loss step geometry series difference",
        checks,
    )
    for step in steps:
        write(out / (step + "_gv_terms.csv"), header, [])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--dest", type=Path)
    p.add_argument("--gv", action="store_true")
    a = p.parse_args()
    for k in (2, 3, 5):
        run(k, a.dest, a.gv)
