"""Quintic degree three at the first equality of the two charges. See THIRD_EQUAL.md."""

import argparse
from collections import Counter
from math import floor
from pathlib import Path

# isort: off
from common import F, key, lead, covers, read, write
from geometry import P, m
from restricted import folder
from projection import profiles, reverse, sections
from projection_height import excluded_by_commutation
from two_end import pieces, line_map, section_gap
from incidence import start, support
from surface_flags import threshold
from neutral_frames import factors
from dual_curves import hyp
from dual_tests import limit
from dual_poly import dual, expand
from shared import terms
from cubic_lifts import charge, avoid_any, parts


def force(out):
    seen = []
    for u, A in profiles(5, 3, 3, start(5, 3, 3) + 4):
        B = reverse(A, 6)
        c = sections(B, 1)
        if B[0] == (1, -1) or c > u:
            reason = "opposite"
        elif excluded_by_commutation(5, 3, 3, A):
            reason = "forward"
        elif excluded_by_commutation(5, 3, -3, B):
            reason = "reverse"
        elif B[0] == (2, -2) and B[1][1] == -2 * B[1][0] and u <= 3:
            reason = "gap"
        else:
            assert u == 0 and A == ((3, -3), (4, -8), (2, -6), (4, -16), (2, -9))
            assert sections(A, 1) == 3 and sections(A, 2) == 13
            reason = "three_sections"
        seen.append((u, " ".join(f"{v}/{w}" for w, v in A), c, reason))
    print(Counter(t[-1] for t in seen), flush=True)
    assert sum(x[-1] == "three_sections" for x in seen) == 1
    write(out / "third_equal_profiles.csv", "allowance slopes dual_cost test", seen)
    for s in (1, 2):
        assert max(q for _, q in pieces(5, 3, s)) < s * F(3, 2)
    assert line_map(3, 4)
    assert threshold(5, 12, 1) + section_gap(5, 4) > 4
    # A rank-two trivial pair in the normalized kernel has quotient
    # I_C with deg C=3-deg Q. Positive degrees below three give no
    # canonical section. At degree three compare Euler characteristics.
    chi = support(5, 3, 3) - 4
    twisted = chi - 3 * 5 + 3
    assert 3 * m(5, 1) - 3 - P(5, 3) > twisted
    assert all(P(5, j) < 0 for j in (1, 2))
    q = chi - 3 * (m(5, 2) - m(5, 1))
    assert -q - 2 * 3 == 2 > P(5, 3)
    # The two strict tests on ordinary pairs become equalities for x=3.
    assert limit(5, 3, 3) == 2
    for x in range(4):
        assert all(2 * P(5, b) < 3 * b for b in range(1, x + 4))
        for s in (1, 2):
            rhs = 3 * 5 * s * (3 - s)
            lhs = 2 * max(3 * (x + 3) - 3 * s, 3 * x + 3 * s)
            assert lhs == rhs if x == 3 else lhs < rhs
    assert 12 - 2 * 3 > 5
    for b in range(1, 13):
        if 2 * P(5, b) >= 3 * b:
            assert 2 - (12 - b) >= 0 and 2 * avoid_any(5, b, b - 10) < 3 * b


def calc(src, out, gv):
    k = 5
    z = 3, 3, 8
    assert z[2] == floor(start(5, 3, 3)) + 4 and not list(covers(5, *z))
    suffix = "_gv" if gv else ""
    base = {key(t): t for t in read(src / "dual_polar.csv")}
    B = factors(k, src, gv)
    rules = {a: {None: b} for a, b in B.items()}
    rows = []
    W = support(5, 3, 12)
    assert W == 17
    for i in range(5):
        entries = [
            ("full", x, x + 3, threshold(k, 12, x), 0)
            for x in range(3)
            if threshold(k, 12, x) <= i
        ]
        L, R, Y = dual(k, 3, 3, i, entries, B, rules)
        assert set(L) == {()} and set(Y) <= {(), ((12, 4),)}
        a, b = [hyp(k, 12, i, x, rules) for x in (2, 3)]
        assert set(a) == set(b) == {None}
        extension = b[None] - a[None]
        move = extension * (W - i)
        if i < 4:
            (lo, _, _, hi, _, _, _), _, _ = charge(k, 3, i, B)
            assert (
                lo == L[()]
                and lo + hi == Y[()] == int(base[3, 3, i + 4]["Omega"])
                and not extension
            )
        else:
            assert threshold(k, 12, 3) == 4
            coeff = expand(terms(k, 3, 3, i, [("full", 3, 6, 4, 0)], B), rules)
            flags = [t for t in parts(k, 12, i, 3, B) if t[0] == 3]
            assert len(flags) == 1 and flags[0][-1] == extension
            assert coeff == {(): move}
            assert support(k, 3, 3) - 4 - 3 * 3 == W - i == 13
            assert extension == B[3, 0] * B[6, 0]
        low, high = L[()], R.get((), 0)
        assert low + move + high - move == Y[()]
        rows.append(
            (
                "X5",
                3,
                3,
                4 + i,
                i,
                a[None],
                b[None],
                extension,
                W - i,
                move,
                low,
                high,
                low + move,
                high - move,
                Y[()],
                Y.get(((12, 4),), 0),
            )
        )
    assert base[z]["status"] == "input"
    lab = "third_equal" + suffix
    ans = Y[()]
    mult = Y.get(((12, 4),), 0)
    if gv:
        prev = read(out / "third_equal.csv")[0]
        assert (
            not mult
            and ans == int(prev["constant"]) + int(prev["multiplier"]) * B[12, 4]
        )
    else:
        assert mult == 13
    write(
        out / f"{lab}_checks.csv",
        "X r d j loss flags_2 flags_3 difference width transfer low_2 high_2_constant low_3 high_3_constant constant b_12_4",
        rows,
    )
    write(
        out / f"{lab}.csv",
        "X r d j q_power loss parameter ordinary complementary_constant transfer constant curve multiplier curve_2 multiplier_2 Omega",
        [
            (
                "X5",
                *z,
                lead(5, 3, 3) + 8,
                4,
                base[z]["parameter"],
                low,
                high,
                move,
                ans,
                "" if gv else "b_12_4",
                mult,
                "",
                0,
                ans if gv else "",
            )
        ],
    )
    print(lab, z, low, high, move, ans, mult, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--gv", action="store_true")
    p.add_argument("--dest", type=Path)
    a = p.parse_args()
    src = folder("X5")
    out = a.dest / "X5" if a.dest else src
    force(out)
    calc(src, out, False)
    if a.gv:
        calc(src, out, True)
