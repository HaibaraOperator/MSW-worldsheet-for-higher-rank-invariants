"""Conditional residual nets of three quadrics. See RESIDUAL_NETS.md."""

import argparse
from collections import defaultdict
from math import comb
from pathlib import Path

# isort: off
from common import name, read, write
from incidence import P, sign
from geometry import conics, lines, m
from hyperplane_rank2 import upper, thinprof
from lift import energy, tail
from minimal_surface import surplus, avoid
from neutral_frames import factors
from projection import profiles, reverse
from quadric_frames import top
from residual_pencils import splits
from restricted import folder
from surface_flags import parts, threshold

STEM = "residual_nets"


def support(k, n, i, logs):
    t = 3 * k - n
    d = k - t
    v = P(k, n) - i
    e = (n - k - 1) // 2
    assert e >= d >= 1 and t >= 2
    assert all(2 * P(k, b) < b for b in range(1, d + 1))
    first = max(
        [avoid(k, n, a, e) for a in range(3, 9)] + [8 * n - m(k, 8) + tail(k, n, 9, n)]
    )
    assert first < v
    split = [
        (x, l + c * x + r)
        for b, c, x, l, r, tie in splits(k, n, 2, e)
        if l + c * x + r >= v
    ]
    assert not split or (t == 2 and split == [(k - 1, v)])
    assert P(k, n) - top(k, n) == d
    j = i - d
    assert all(threshold(k, n, x) > 0 for x in range(1, e + 1))
    total = 0
    for b in range(j + 1):
        for w, h in profiles(k, 2, d, energy(k, 2, n) + b, True):
            dual = reverse(h, 5)
            if dual[0] == (1, 0) or surplus(dual, 0) > w:
                continue
            assert not w and b == j
            assert dual[0] == (2, -2)
            assert all(p < 0 for q, p in h + dual)
            if k == 5:
                assert all(p % q == 0 for q, p in h)
                cubic = sum(q * comb(4 + p // q, 2) for q, p in dual if p >= -2 * q)
            else:
                assert k == 3 and dual[1][1] < -2 * dual[1][0]
                cubic = 6
            syzygies = 3 * m(k, 1) - (cubic + m(k, 1))
            assert syzygies == (1 if t == 4 else 2)
            code = " ".join(f"{q}/{p}" for q, p in h)
            logs["profiles"].append((name(k), n, i, d, b, w, code, cubic, syzygies))
            total += 1
    assert total == (2 if k == 3 else 1)
    for b in range(e + 1):
        D = v - n - b - P(k, b)
        if D <= upper(k, n - b):
            lists = thinprof(k, n - b, D)
            logs["reverse"].append((name(k), n, i, b, D, upper(k, n - b), len(lists)))
    logs["height"].append(
        (name(k), n, i, v, e, first, split[0][0] if split else "", total)
    )


def compact(k, t, i, A, logs):
    """Signed compact contributions, including the stated boundary hypotheses."""
    n = 3 * k - t
    s = m(k, 1)
    z = s - 2
    N = lines(k)
    v = P(k, n) - i
    c = 2 * m(k, 3) - 3 * m(k, 2) - 3 * t - v
    assert c == {1: 2, 2: 2, 3: 2, 4: 1}[t]
    terms = []

    def add(locus, number, weight, orientation):
        count = sign(i) * orientation * number * weight
        logs["pieces"].append(
            (name(k), n, i, t, c, locus, number, weight, orientation, count)
        )
        terms.append(count)

    h = 2 * s - t - c
    if t == 1:
        assert k in (2, 3) and i == k and h == 5
        add("graph_line", N, comb(h, 3), 1)
    elif t == 2:
        C = conics() if k == 5 else -A[2, 1]
        assert C > 0
        add("conic", C, comb(h, 3), sign(3 * (h - 3)))
        add("distinct", comb(N, 2), (z * (z - 1)) ** 2, 1)
        # Stable Kronecker quivers of dimension (2,3).
        add("diagonal", N, z * (z - 1) * (3 * z * z - 5 * z + 1) // 6, 1)
        if k == 3:
            assert N == A[2, 0]
            add("elliptic_regular", -N, comb(h, 3), 1)
            add("elliptic_special", N, comb(h + 1, 3), 1)
    else:
        assert k == 5 and t in (3, 4) and h == 5
        add("twisted_cubic" if t == 3 else "quartic_mark", -A[t, 1], comb(h, 3), 1)
    return sum(terms)


def run(k, dest, gv):
    X = name(k)
    src = folder(X)
    out = src if dest is None else dest / X
    out.mkdir(parents=True, exist_ok=True)
    A = factors(k, src, False)
    logs = defaultdict(list)
    new = {}
    result = {}
    start = 2 if k == 5 else 1
    for t in range(start, max(2, k)):
        n = 3 * k - t
        end = 4 if k == 5 else k
        e = (n - k - 1) // 2
        if t > 1:
            support(k, n, end, logs)
        for i in range(end + 1):
            B = 0
            for row in parts(k, n, i, e, A):
                assert row[4] > 0
                logs["plane"].append((X, n, i, *row))
                B += row[-1]
            extra = compact(k, t, i, A, logs) if i == end else 0
            value = B + extra
            result[n, i] = value
            if (n, i) in A:
                assert A[n, i] == value
                status = "control"
            else:
                assert t >= 2 and i == end
                new[n, i] = value
                status = "new"
            logs["main"].append((X, n, i, B, extra, value, status))
    for tag, header in {
        "main": "X degree loss plane additional B status",
        "plane": "X degree loss x onset primitive_loss residual_loss width primitive B contribution",
        "profiles": "X degree loss charge extra slack rank_degree cubics_mod_quadric linear_relations",
        "height": "X degree loss genus_minus_one plane_cut higher_bound equal_split profiles",
        "reverse": "X degree loss b bound_required bound_available lists",
        "pieces": "X degree loss residual characteristic locus base fibre orientation contribution",
    }.items():
        if logs[tag]:
            write(
                out / (STEM + ("" if tag == "main" else "_" + tag) + ".csv"),
                header,
                logs[tag],
            )
    header = "X degree loss factor coefficient"
    write(
        out / (STEM + "_terms.csv"),
        header,
        [(X, n, i, "", v) for (n, i), v in new.items()],
    )
    print(X, len(new), "new and", len(result) - len(new), "controls", flush=True)
    if not gv:
        return
    # Only the separately requested comparison uses a series input.
    series = {
        (int(r["degree"]), int(r["loss"])): int(r["B"])
        for r in read(src / "dual_gv_curves.csv")
        if r["status"] == "series"
    }
    checks = []
    for z, value in result.items():
        if z in series:
            assert value == series[z]
            checks.append((X, *z, value, series[z], 0))
    assert set(new) <= series.keys()
    write(
        out / (STEM + "_checks.csv"), "X degree loss geometry series difference", checks
    )
    write(out / (STEM + "_gv_terms.csv"), header, [])
    print(X, len(checks), "series comparisons", flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--dest", type=Path)
    p.add_argument("--gv", action="store_true")
    a = p.parse_args()
    for k in (2, 3, 5):
        run(k, a.dest, a.gv)
