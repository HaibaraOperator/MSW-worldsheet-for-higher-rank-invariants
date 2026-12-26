"""Quintic cubic, d=i=5. Conditional reverse incidences in ALTERNATING.md."""

import argparse
from collections import Counter
from itertools import combinations, permutations
from math import comb, floor
from pathlib import Path

# isort: off
from common import F, covers, key, lead, name, read, write
from cubic_commuting import exclusions
from cubic_lifts import charge, m, pieces
from incidence import start
from neutral_frames import factors
from restricted import folder


def degree_checks():
    k = 5
    slope = F(5, 6)
    # Kernel of evaluation by four sections and proper quotients thereof.
    for s in (1, 2):
        assert all(v < s * slope for _, v in pieces(k, 4, s))
        for a in range(1, 5):
            if 4 * s >= 3 * a:
                continue
            for blocks, upper in pieces(k, a, s):
                if upper < s * slope:
                    continue
                r, t = blocks[-1]
                assert 4 * t < -3 * r
    for a in (2, 3):
        assert all(v < slope for _, v in pieces(k, a, 1))
    # Plane dimensions and the first linear syzygy.
    a = 4
    b = 4 * 3 + 3
    c = 4 * 6 + 3 * 3 + 3
    relations = a * m(k, 1) - b
    double = a * m(k, 2) - c
    assert (a, b, c, relations, double, relations * m(k, 1) - double) == (
        4,
        15,
        36,
        5,
        24,
        1,
    )
    assert 5 * m(k, 2) - 4 * m(k, 1) - m(k, 3) == 20
    for t in (4, 5):
        # A_t = coker(O(-2) -> t O(-1)).
        assert F(k * (t - 4), 2) + (5 - t) * F(k, 2) == 3 * slope


def minor(edges, omit):
    """The four by four signed monomial minor in the alternating evaluation."""
    rows = [x for x in range(5) if x != omit]
    val = Counter()
    for p in permutations(rows):
        if any(x not in e for x, e in zip(p, edges)):
            continue
        powers = [0] * 5
        inversions = sum(a > b for a, b in combinations(p, 2))
        for x, (i, j) in zip(p, edges):
            powers[i + j - x] += 1
            inversions += int(x == j)
        val[tuple(powers)] += (-1) ** inversions
    return {k: v for k, v in val.items() if v}


def count(out):
    labels = range(5)
    checks = []
    for edges in combinations(combinations(labels, 2), 4):
        degree = Counter(x for edge in edges for x in edge)
        tri = int(
            any(
                set(combinations(q, 2)).issubset(edges) for q in combinations(labels, 3)
            )
        )
        radical = int(len(degree) < 5)
        tree = not tri and not radical
        det = []
        for j in labels:
            z = minor(edges, j)
            assert bool(z) == tree
            if tree:
                power = tuple(degree[x] - 1 + int(x == j) for x in labels)
                assert len(z) == 1 and abs(z[power]) == 1
                det.append((-1) ** j * z[power])
        assert not det or len(set(det)) == 1
        checks.append(
            (
                " ".join(f"{i}{j}" for i, j in edges),
                tri,
                radical,
                int(tree),
                det[0] if tree else 0,
            )
        )
    weights = Counter((a, b) for _, a, b, _, _ in checks)
    assert weights == {(0, 0): 125, (1, 0): 10, (0, 1): 15, (1, 1): 60}
    assert len(checks) == comb(10, 4)
    assert weights[1, 0] + weights[1, 1] == comb(5, 3) * 7
    assert weights[0, 1] + weights[1, 1] == 5 * comb(6, 4)
    assert weights[1, 1] == 5 * comb(4, 3) * 3
    write(
        out / "alternating_fixed.csv",
        "edges triangle common_radical nonzero minor_sign",
        checks,
    )
    return weights[0, 0], len(checks) - weights[0, 0]


def solve(src, out, gv, open_count, restored):
    k, d, i = 5, 5, 5
    label = name(k)
    j0 = floor(start(k, 3, d))
    u = 3, d, j0 + i
    assert not list(covers(k, *u))
    T = {key(t): t for t in read(src / "dual_polar.csv")}
    assert T[u]["status"] == "input"
    B = factors(k, src, gv)
    for j in range(i):
        (low, _, _, high, var, _, _), _, _ = charge(k, d, j, B)
        assert not var and low + high == int(T[3, d, j0 + j]["Omega"])
    (low, w, z, high, var, _, _), parts, detail = charge(k, d, i, B)
    assert (low, w) == (-545151153646525, -15)
    assert var == ("" if gv else "b_10_5")
    assert low == sum(t[-1] for t in parts) and high == w * z
    base = low + high + open_count
    ans = base + restored
    mult = w if var else 0
    tag = "alternating_gv" if gv else "alternating"
    write(
        out / f"{tag}.csv",
        "X r d j q_power loss parameter ordinary width difference_constant complementary_constant open before_restoration_constant restored constant curve multiplier Omega",
        [
            (
                label,
                *u,
                lead(k, 3, d) + u[2],
                i,
                T[u]["parameter"],
                low,
                w,
                z,
                high,
                open_count,
                base,
                restored,
                ans,
                var,
                mult,
                ans if not var else "",
            )
        ],
    )
    write(
        out / f"{tag}_overlap.csv",
        "X r d j degree loss curve common points difference",
        [(label, *u, 3 * k - d, *p) for p in detail],
    )
    if not gv:
        write(
            out / "alternating_pairs.csv",
            "X r d j x y threshold loss_left width contribution",
            [(label, *u, *p) for p in parts],
        )
    print(label, u, ans, mult, var, flush=True)
    return ans, mult, B.get((10, 5))


def run(dest, gv):
    src = folder("X5")
    out = src if dest is None else dest / "X5"
    rows = list(exclusions(5, 5, 5))
    assert Counter(t[3] for t in rows) == {
        "dual": 35,
        "forward": 10,
        "reverse": 4,
        "alternating": 1,
    }
    write(
        out / "alternating_profiles.csv",
        "X r d j allowance slopes dual_cost reason layers",
        [("X5", 3, 5, 8, *row) for row in rows],
    )
    degree_checks()
    op, rev = count(out)
    a, b, x = solve(src, out, False, op, rev)
    assert x is None
    if gv:
        c, t, x = solve(src, out, True, op, rev)
        assert t == 0 and c == a + b * x


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--gv", action="store_true")
    p.add_argument("--dest", type=Path)
    a = p.parse_args()
    run(a.dest, a.gv)
