"""Verify the pencil weights and every polynomial in the transition between tables."""

import argparse
from collections import Counter, defaultdict
from itertools import product
from math import comb
from pathlib import Path

from common import F, key, name, read, write
from lift import P, m
from prefix_check import review
from read_dual import pieces
from restricted import folder
from surface_flags import factors

STEM = "residual_pencils"


def weights(k, src):
    tab = {}
    for t in read(src / f"{STEM}_pencils.csv"):
        a, n, u, i = [int(t[w]) for w in ("a", "degree", "residual", "loss")]
        assert 0 <= u and n + u == a * a * k
        bg = P(k, u)
        B = 1 if not u else factors(k)[u, 0]
        h = m(k, a) - a * u + bg
        assert (int(t["ground"]), int(t["genus_minus_one"]), int(t["h"])) == (B, bg, h)
        v = bg + a * (n - u)
        assert v + i == P(k, n)
        assert n not in tab
        tab[n] = (-1) ** i * B * comb(h, 2)
        assert tab[n] == int(t["pencil"])
    total = Counter()
    for t in read(src / f"{STEM}_planes.csv"):
        n, x, b, c, l, r = [
            int(t[w])
            for w in (
                "degree",
                "kernel_degree",
                "b",
                "c",
                "kernel_genus_minus_one",
                "plane_genus_minus_one",
            )
        ]
        v = P(k, n) - int(t["loss"])
        assert v == l + c * x + r
        if t["equal_slope_difference"]:
            assert k == 2 and b * n == 3 * (x + k)
            chi = m(k, b + c) + v
            z = 3 * (chi - (m(k, c) + r)) - b * chi
            assert z == int(t["equal_slope_difference"])
            if z < 0:
                assert not t["contribution"]
                continue
        assert b == 2 and tab[x] == int(t["pencil"])
        assert int(t["contribution"]) == int(t["width"]) * tab[x]
        total[n] += int(t["contribution"])
    for t in read(src / f"{STEM}_totals.csv"):
        n = int(t["degree"])
        assert int(t["cubic"]) == tab[n] and total[n] == int(t["quadric"])
        assert tab[n] + total[n] == int(t["adjustment"])
    for t in read(src / f"{STEM}.csv"):
        n, i = [int(t[w]) for w in ("degree", "loss")]
        assert int(t["additional"]) == (
            tab[n] + total[n] if i >= n - 2 * k or n > 4 * k else 0
        )
        if t["B"]:
            assert sum(
                int(t[w])
                for w in (
                    "additional",
                    "nested_constant",
                    "plane_constant",
                    "quadric_constant",
                )
            ) == int(t["B"])
    for t in read(src / f"{STEM}_checks.csv"):
        assert int(t["formula"]) == int(t["series"]) and int(t["difference"]) == 0


def tables(src, path, prefix):
    T = {key(t): t for t in read(path / f"{prefix}_polar.csv")}
    polys = defaultdict(Counter)
    for t in pieces(path, 10, prefix, src):
        mon = tuple(sorted(y for y in (t["left"], t["right"]) if y))
        polys[key(t)][mon] += int(t["coefficient"])
    assert set(polys) == {z for z, t in T.items() if t["status"] == "polynomial"}
    return T, polys


def substitutions(src, suffix, stem=STEM):
    raw = defaultdict(Counter)
    for t in read(src / f"{stem}{suffix}_terms.csv"):
        z = "b_" + t["degree"] + "_" + t["loss"]
        raw[z][t["factor"]] += int(t["coefficient"])
    rules = {}
    for z in sorted(raw, key=lambda s: tuple(map(int, s[2:].split("_")))):
        row = Counter()
        for x, a in raw[z].items():
            if x in raw:
                assert x in rules
                for w, b in rules[x]:
                    row[w] += a * b
            else:
                row[x] += a
        rules[z] = tuple((x, v) for x, v in row.items() if v)
    return rules


def check(k, before, after, dest, stem=STEM, audit=weights):
    X = name(k)
    src = folder(X)
    out = dest / X if dest else src
    root = after / X if after else src
    if k == 5:
        review(src, stem)
    audit(k, src)
    edits = []
    if before is None:
        return
    for suffix, label in [("", "geometry"), ("_gv", "GV")]:
        A, P = tables(src, before / X, "combined" + suffix)
        B, Q = tables(src, root, "combined" + suffix)
        assert list(A) == list(B)
        rules = substitutions(src, suffix, stem)
        for z, t in B.items():
            a = A[z]
            assert all(t[w] == a[w] for w in ("parameter", "q_power", "mu", "loss"))
            if a["status"] == "numeric":
                assert a == t
            if a["status"] == "polynomial":
                expected = Counter()
                for mon, c in P[z].items():
                    for terms in product(*(rules.get(w, ((w, 1),)) for w in mon)):
                        d = c
                        for w, v in terms:
                            d *= v
                        expected[tuple(sorted(w for w, v in terms if w))] += d
                poly = {m: c for m, c in expected.items() if c}
                if t["status"] == "numeric":
                    assert poly == {(): int(t["Omega"])} and not Q.get(z)
                    assert F(t["bar_Omega"]) == F(t["multicover"]) + int(t["Omega"])
                else:
                    assert t["status"] == "polynomial" and poly == dict(Q[z]), z
            if a == t and P.get(z) == Q.get(z):
                continue
            if a["status"] == "polynomial":
                kind = "added" if t["Omega"] else "polynomial"
            else:
                assert t["multicover"] != a["multicover"]
                kind = "multicover"
            edits.append(
                (
                    X,
                    *z,
                    t["q_power"],
                    label,
                    kind,
                    a["source"],
                    t["Omega"],
                    t["multicover"],
                )
            )
    print(X, Counter((x[5], x[6], x[1]) for x in edits), flush=True)
    write(
        out / f"{stem}_changes.csv",
        "X r d j q_power branch outcome old_source Omega multicover",
        edits,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--before", type=Path)
    p.add_argument("--after", type=Path)
    p.add_argument("--dest", type=Path)
    a = p.parse_args()
    for k in (2, 3, 5):
        check(k, a.before, a.after, a.dest)
