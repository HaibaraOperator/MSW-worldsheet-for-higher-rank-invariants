"""Recompute the graph pencil flags, overlaps and all changes of polar rows."""

import argparse
from itertools import combinations
from math import comb
from pathlib import Path

# isort: off
from common import name, read
from outer_graph import STEM
from geometry import MODELS, lines, m
from pencil_check import check
from quadric_overlap import points
from neutral_frames import factors


def binary(w):
    # Bit rows in reduced echelon form. The last two places record
    # the two adjacent quadratic syzygies on the graph.
    ranks = [0] * 3
    for a, b in combinations(range(w), 2):
        for u in range(1 << (w - a - 2)):
            i = (
                (1 << a)
                | ((u << (a + 1)) & ((1 << b) - 1))
                | ((u >> (b - a - 1)) << (b + 1))
            )
            x = i >> (w - 2)
            for v in range(1 << (w - b - 1)):
                y = ((1 << b) | (v << (b + 1))) >> (w - 2)
                ranks[int(bool(x or y)) + int(bool(x and y and x != y))] += 1

    def gauss(h):
        return ((1 << h) - 1) * ((1 << h) - 2) // 6

    assert ranks[0] == gauss(w - 2)
    assert ranks[2] == 1 << (2 * (w - 2))
    assert sum(ranks) == gauss(w)
    # On the binary cubic locus a torus-fixed hyperplane has a base
    # point exactly when one of the extreme monomials is omitted.
    good = []
    for a in combinations(range(4), 3):
        if 0 in a and 3 in a:
            assert {i + j for i in a for j in (0, 1)} == set(range(5))
            good.append(a)
    assert len(good) == 2
    return ranks


def audit(k, src):
    e = MODELS[k][2]
    n = 3 * k + 1
    t = k - 1
    w = 3 * m(k, 1) - 4
    print(name(k), "binary restriction ranks", binary(w))
    pieces = list(read(src / (STEM + "_pieces.csv")))
    A = factors(k, src, False)
    coeff = points(e)
    h = comb(w, 2)
    q = comb(w - 1, 2)
    # Cubic completions, with a distinguished generator on the square.
    assert 3 * comb(w, 3) == (w - 2) * h
    assert 3 * comb(w - 1, 3) == (w - 3) * q
    vertical = {5: 0, 3: e, 2: 4}[k]
    for r in read(src / (STEM + "_balance.csv")):
        j = int(r["extra"])
        i = int(r["loss"])
        raw = sum(A[t, z] * coeff[j - z] for z in range(j + 1))
        assert raw == int(r["marked"])
        width = m(k, 3) + int(r["genus_minus_one"]) - 3 * n
        assert width == w + 2 - j
        a = int(r["virtual"])
        assert int(r["quadric_net"]) == int(r["sections"]) - (-1) ** (
            k + 1
        ) * raw * sum(range(1, a + 1))
        per = h if j == 2 else e * (3 * q - h) + 4 * q + 3 * (w - 1) * vertical
        signed = (-1) ** (k + 1) * lines(k) * per
        assert (
            signed
            == int(r["cubic"])
            == sum(int(x["contribution"]) for x in pieces if int(x["loss"]) == i)
        )
        assert int(r["total"]) == int(r["quadric_net"]) + signed
    tab = list(read(src / (STEM + ".csv")))
    tested = list(read(src / (STEM + "_checks.csv")))
    assert len(tab) == len(tested) == 2 - (k == 3)
    assert all(
        int(r["B"])
        == int(r["plane_constant"]) + int(r["quadric_constant"]) + int(r["additional"])
        and int(r["nested_constant"]) == 0
        for r in tab
    )
    assert all(
        int(r["formula"]) == int(r["series"]) and not int(r["difference"])
        for r in tested
    )
    if k == 3:
        (u,) = read(src / (STEM + "_trial.csv"))
        assert (
            u["status"] == "excluded"
            and int(u["series"]) - int(u["trial"]) == int(u["series_minus_trial"]) != 0
        )
        assert not any(
            x["loss"] == u["loss"] for x in read(src / (STEM + "_terms.csv"))
        )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for x in ("before", "after", "dest"):
        p.add_argument("--" + x, type=Path)
    args = p.parse_args()
    for k in (2, 3, 5):
        check(k, args.before, args.after, args.dest, STEM, audit)
