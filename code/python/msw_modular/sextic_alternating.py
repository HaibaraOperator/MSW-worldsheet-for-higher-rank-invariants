"""The rank-three X6 charge four with a linear quotient. See SEXTIC_ALTERNATING.md."""

import argparse
from collections import Counter
from itertools import combinations, product
from math import comb, floor
from pathlib import Path

# isort: off
from common import F, covers, key, lead, read, write
from incidence import P, start, support
from projection import profiles, reverse, sections
from prefix_height import layers
from dual_tests import limit
from neutral_frames import factors
from dual_poly import dual
from restricted import folder
from geometry import lines

STEM = "sextic_alternating"
Z = (3, 4, 6)
FIRST = ((2, -1), (1, -1), (2, -5), (1, -3), (1, -4), (2, -9))
SECOND = ((3, -3), (2, -4), (1, -3), (1, -4), (2, -9))


def force(out):
    seen = []
    for u, h in profiles(3, 3, 4, start(3, 3, 4) + 3):
        B = reverse(h, 6)
        c = sections(B, 1)
        v = ""
        if B[0] == (1, -1) or c > u:
            reason = "opposite"
        elif h == FIRST:
            assert not u
            (L,) = layers(3, 3, 4, h, 2)
            assert L == (3, 0, 3, 0, 3, 0, 0)
            v = " ".join(map(str, L))
            reason = "ordinary_module"
        else:
            assert not u and h == SECOND
            (L,) = layers(3, 3, -4, B, 1)
            assert L == (2, 0, 2, 0, 2, 0)
            v = " ".join(map(str, L))
            p = [(r, d) for r, d in B if 2 * d >= -7 * r]
            assert p == [(2, -3), (1, -2), (1, -3)]
            # The step and every new nonzero layer are even. Only sheet
            # powers contribute new directions after the first block.
            bound = sum(d for r, d in p) + 2 * (-3 - 2)
            assert bound == -18 > sum(L) * (F(-4, 9) - 3)
            reason = "saturated_dual"
        seen.append(("X6", 4, 3, u, " ".join(f"{r}/{d}" for r, d in h), c, reason, v))
    assert Counter(r[-2] for r in seen) == {
        "opposite": 5,
        "ordinary_module": 1,
        "saturated_dual": 1,
    }
    write(
        out / (STEM + "_profiles.csv"),
        "X degree loss slack rank_degree opposite_demand reason growth",
        seen,
    )


def chi(t):
    return (t + 1) * (t + 2) // 2


def stability(out):
    # Plane pushforward of the dual ordinary module is Omega(1) plus a unit.
    tests = []
    for s in (1, 2):
        for a, b, c in product(range(4), repeat=3):
            if a + b + c != 3 * s or not a <= b <= c:
                continue
            mu = F(-22, 9)
            bound = -2 * b - 4 * c
            if a == b == c:
                if s == 1:
                    reason = "unit_line"
                else:
                    reason = "common_negative_degree"
                    bound -= 3
            else:
                reason = "distinct_ranks"
            assert (bound >= mu * 3 * s) == (reason == "unit_line")
            tests.append((s, a, b, c, bound, mu * 3 * s, reason))
    write(
        out / (STEM + "_stability.csv"),
        "surface_degree first second third upper minimum test",
        tests,
    )
    E = [4 * chi(t) - chi(t - 1) for t in (0, -2, -4)]
    assert E == [4, -1, 6]
    J = support(3, 3, 4) - 3 + 4 - 9
    assert J == 7 and J - sum(E) == -2


def count(out):
    # The support polynomial is obtained by expansion along the fourth row.
    edges = list(combinations(range(4), 2))
    rows = []
    for B in combinations(edges, 4):
        mon = []
        for T in combinations(B, 3):
            deg = [sum(i in e for e in T) for i in range(4)]
            if not min(deg):
                continue
            for j in (2, 3):
                mon.append(
                    tuple(
                        sorted(
                            [j] + [i for i, a in enumerate(deg) for _ in range(a - 1)]
                        )
                    )
                )
        dim = len(set(mon))
        rows.append(
            (
                " ".join(f"{i}{j}" for i, j in B),
                len(mon) // 2,
                " ".join("".join(map(str, v)) for v in sorted(set(mon))),
                dim,
                8 - dim,
            )
        )
    assert len(rows) == comb(6, 4)
    write(
        out / (STEM + "_determinants.csv"),
        "four_edges trees cubic_monomials proper deleted",
        rows,
    )
    return sum(t[-2] for t in rows), sum(t[-1] for t in rows)


def calculate(src, out, pair, gv):
    r, d, j = Z
    assert floor(start(3, r, d)) + 3 == j and not list(covers(3, *Z))
    assert limit(3, r, d) == 0 and 9 - 2 * d == 1
    assert all(2 * P(3, b) < 3 * b for b in range(1, 6))
    assert all(2 * max(3 * d - s * d, s * d) < 9 * s * (3 - s) for s in [1, 2])
    B = factors(3, src, gv)
    rules = {z: {None: b} for z, b in B.items()}
    old = {key(t): t for t in read(src / "dual_polar.csv")}
    rows = []
    for i in range(4):
        L, R, Y = dual(3, 3, 4, i, [("full", 0, 4, 0, 0)], B, rules)
        lo = L[()]
        hi = R.get((), 0)
        assert lo + hi == Y[()] and set(Y) <= {(), ((4, i),), ((5, i),)}
        A = Y.get(((4, i),), 0)
        C = Y.get(((5, i),), 0)
        if i < 3:
            assert not (A or C) and int(old[r, d, j - 3 + i]["Omega"]) == lo + hi
        else:
            assert (A, C) == ((0, 0) if gv else (12, -11))
        rows.append(("X6", r, d, j - 3 + i, i, lo, hi, A, C, Y[()]))
    assert old[Z]["status"] == "input"
    tag = STEM + ("_gv" if gv else "")
    write(
        out / (tag + "_checks.csv"),
        "X r d j loss ordinary_constant opposite_constant B4_coefficient B5_coefficient section_sum",
        rows,
    )
    a, b = (-lines(3) * x for x in pair)
    op = lo + hi + a
    total = op + b
    if gv:
        (ref,) = read(out / (STEM + ".csv"))
        for column, value in (("constant", total), ("open_constant", op)):
            assert int(ref[column]) + 12 * B[4, 3] - 11 * B[5, 3] == value
    write(
        out / (tag + ".csv"),
        "X r d j q_power loss parameter section_sum signed_open signed_boundary open_constant constant curve multiplier curve_2 multiplier_2 Omega",
        [
            (
                "X6",
                r,
                d,
                j,
                lead(3, r, d) + j,
                i,
                old[Z]["parameter"],
                lo + hi,
                a,
                b,
                op,
                total,
                "" if gv else "b_4_3",
                A,
                "" if gv else "b_5_3",
                C,
                total if gv else "",
            )
        ],
    )
    print(tag, lo, hi, pair, op, total, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--dest", type=Path)
    p.add_argument("--gv", action="store_true")
    a = p.parse_args()
    src = folder("X6")
    out = src if a.dest is None else a.dest / "X6"
    out.mkdir(parents=True, exist_ok=True)
    force(out)
    stability(out)
    pair = count(out)
    calculate(src, out, pair, False)
    if a.gv:
        calculate(src, out, pair, True)
