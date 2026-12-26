"""X6, rank three, degree three and loss five. See SEXTIC_PENCIL.md.

Exploratory specializations only. Do not insert into the combined results.
"""

import argparse
from collections import Counter
from itertools import combinations, product
from math import comb, floor
from pathlib import Path

# isort: off
from common import F, key, read, write, lead, covers
from incidence import P, start, support, sign
from geometry import lines, m, points, MODELS
from restricted import folder
from projection import profiles, reverse, sections
from two_end import pieces
from surface_flags import threshold
from minimal_surface import avoid_any
from neutral_frames import factors
from dual_tests import limit
from dual_curves import flag, hyp
from dual_poly import dual, expand
from shared import terms
from graph_incidence import first_graph

K = 3
E = MODELS[K][2]
N = lines(K)
TARGET = (3, 3, 7)


def projected(out):
    k = r = d = 3
    passed = []
    rows = []
    for u, A in profiles(k, r, d, start(k, r, d) + 5):
        B = reverse(A, 6)
        c = sections(B, 1)
        ok = B[0] != (1, -1) and c <= u
        if ok:
            passed.append((u, A))
        rows.append((u, " ".join(f"{v}/{t}" for t, v in A), c, int(ok)))
    assert len(rows) == 6 and passed == [
        (0, ((3, -3), (1, -2), (2, -6), (1, -4), (2, -9)))
    ]
    A = passed[0][1]
    assert sections(A, 1) == 3 and sections(A, 2) == 10
    write(
        out / "sextic_pencil_profiles.csv",
        "allowance slopes opposite_cost residual",
        rows,
    )
    # The equality in surface degree two needs a separate Pluecker argument.
    assert max(q for a, q in pieces(k, 3, 1)) < F(1, 2)
    assert [(a, q) for a, q in pieces(k, 3, 2) if q >= 1] == [(((2, -1), (1, -1)), 1)]
    # Topological Euler characteristics of the sheaves and the curve quotients.
    f = support(k, 3, 3) - 5
    j = f - k * r + d
    assert (f, j) == (13, 7)
    assert j - 3 * m(k, 1) == -5
    assert 5 - 3 == 2
    for n in (1, 2, 3):
        # Upper bound on g-1 from three successive plane images.
        top = []
        for a, b, c in product(range(n + 1), repeat=3):
            if a >= b >= c and a + b + c == n:
                t = sum(w * (w - 3) // 2 for w in (a, b, c)) + 2 * b + 4 * c
                top.append(((a, b, c), t))
        assert max(t for a, t in top) == P(k, n)
        if n >= 2:
            assert [a for a, t in top if t >= P(k, n)] == [(1,) * n + (0,) * (3 - n)]
    assert j - (3 * m(k, 1) - 2 - P(k, 2)) == -3
    assert j - (3 * m(k, 1) - 3 - P(k, 3)) == 1
    # The square, projected through the triple cover. At loss <= s
    # each saturated graded image must have the same rank.
    for s in (1, 2):
        assert [
            (a, b, c)
            for a, b, c in product(range(4), repeat=3)
            if a <= b <= c and a + b + c == 3 * s and 2 * (c - a) <= s
        ] == [(s, s, s)]
        assert s < 3
        assert max(P(3, j) + 1 for j in range(1, s + 1)) < s


def square(out):
    # x e_i and y e_i for i=0,1,2, then the binary syzygy.
    # The binary syzygy uses the first and second rows.
    flags = []
    for v in combinations(range(7), 3):
        rows = {j // 2 for j in v if j < 6}
        good = rows == {0, 1, 2} or (6 in v and 2 in rows and len(rows) == 2)
        flags.append((*v, int(good)))
    write(out / "sextic_pencil_flags.csv", "a b c nonzero_determinant", flags)
    assert Counter(int(c == 6) for a, b, c, t in flags if t) == {0: 8, 1: 8}
    assert len(flags) == comb(7, 3)
    return 3 * E, sum(t for a, b, c, t in flags), len(flags), 5 + 3 * (7 - 3)


def elliptic():
    # An independent row after the two sections, then affine choices of the lifts.
    h = 2 * m(3, 1) + 2
    w = h - 3
    row = w - 2
    assert (w, row) == (7, 5)
    line = row - 2 * 2
    assert line == 1 and 2 * (row - 1) == 8
    assert 2 * m(3, 1) - 2 > F(14, 3)
    # At the only fixed independent row, the two ordinary lifts give
    # xL + yL where L=<sx,sy,tx,ty>. List the distinct cubic monomials.
    L = {a + b for a in "st" for b in "xy"}
    monomials = {"".join(sorted(a + b)) for a in "xy" for b in L}
    rank = len(monomials)
    lifts = 2 * (row - 1)
    assert rank == 6 and lifts - rank == 2
    # Extensions by W_R. On disjoint lines the two independent
    # Hartshorne-Serre classes contribute a nonzero sheet coefficient.
    # On the same line we divide the six binary quintics by the
    # multiples of the intersection quartic by binary linear forms.
    skew = 2
    same = (5 + 1) - 2
    assert (skew, same) == (2, 4)
    for label, num, ext, extra in (
        ("elliptic_skew", N * (N - 1), skew, skew),
        ("elliptic_same", N, same, 0),
    ):
        dimension = row - 1 + lifts + ext - 1
        proper = rank + extra
        completed = lifts + ext
        # Check the open Euler number again, separating split and nonsplit frames.
        assert proper == (lifts - (lifts - rank)) + (
            ext if label.endswith("skew") else 0
        )
        yield label, num * line, proper, completed, dimension


def triple():
    # Numbers of base points with one, two or three distinct preimages,
    # counted by Euler integration. The branch surface need not be smooth.
    k = 3
    c2 = 12 * m(k, 1) - 2 * k
    ram = 4 * c2 + 4**3 * k
    one = 4 * 6 * (4 - 4 - 6)
    two = ram - one
    three = 4 - one - two
    assert one + 2 * two + 3 * three == E
    T = one + 4 * two + 9 * three
    # Ordered pairs on a pencil: the coincident projection has a P^2 of lines.
    squares = E * E + 2 * T
    pencils = 3 * E - squares + 3 * T + ram
    assert (T, ram) == (-1332, 360)
    rank1 = 2 * 2
    rank2 = 4 - rank1
    return pencils, rank1 + rank2, 4, 4 + 3 + 3 + 3 * 4 - 2


def no_sections(out):
    projected(out)
    strata = [
        ("square", *square(out)),
        *elliptic(),
        ("triple", *triple()),
    ]
    data = [
        (*row, sign(d) * a * b, sign(d) * a * (c - b))
        for row in strata
        for _, a, b, c, d in [row]
    ]
    write(
        out / "sextic_pencil_strata.csv",
        "locus multiplicity proper completed dimension signed_open signed_restoration",
        data,
    )
    return sum(q[-2] for q in data), sum(q[-1] for q in data)


def incidences(src, out, gv, op, add):
    k = r = d = 3
    B = factors(k, src, gv)
    rules = {z: {None: v} for z, v in B.items()}
    suffix = "_gv" if gv else ""
    data = {
        key(t): t
        for t in read(src / f"combined{suffix}_polar.csv")
        if key(t)[:2] == (r, d)
    }
    u = support(k, r, d)
    v = support(k, r, 6)
    assert (u, v, limit(k, r, d)) == (18, 15, 0)
    assert threshold(k, 6, 1) == threshold(k, 6, 2) == 4
    assert P(k, 5) - 1 > avoid_any(k, 5, 0)
    graph = first_graph(k, r, 4)
    assert B[4, 1] - flag(k, 6, 5, 1)[1, 0] == graph == -5 * N
    rows = []
    for i in range(6):
        j = floor(start(k, r, d)) + i
        p = data[r, d, j]
        L, R, Y = dual(k, r, d, i, [("full", 0, 3, 0, 0)], B, rules)
        assert set(L) == {()} and set(Y) <= {(), ((6, 5),)}
        a = b = 0
        for h in range(i + 1):
            a += points(E, i - h) * B[d, h]
            low, high = [hyp(k, 6, h, x, rules) for x in (0, 1)]
            assert set(low) == set(high) == {None}
            b += points(E, i - h) * (high[None] - low[None])
        left = L[()]
        right = R.get((), 0)
        coeff = Y.get(((6, 5),), 0)
        assert left == -(u - i) * a
        raw = (
            expand(terms(k, r, d, i, [("full", 1, 4, 4, 0)], B), rules)
            if i >= 4
            else {}
        )
        assert set(raw) <= {()}
        common = (v - i) * b
        transfer = raw.get((), 0)
        change = transfer - common
        assert change == ((v - i) * N * graph if i == 5 else 0)
        base = left + right
        assert Y[()] == base
        if i < 5:
            assert not coeff and base == F(p["bar_Omega"])
        rows.append(
            (i, j, v - i, left, right, transfer, common, change, base + change, coeff)
        )
    z = (r, d, j)
    assert z == TARGET and p["parameter"] == "u_3_7" and p["status"] == "input"
    assert not list(covers(k, *z)) and F(p["q_power"]) == lead(k, r, d) + j == F(-13, 8)
    assert coeff == (0 if gv else 10)
    if gv:
        assert (
            base
            == int(read(out / "sextic_pencil_incidence.csv")[-1]["constant"])
            - change
            + 10 * B[6, 5]
        )
    write(
        out / f"sextic_pencil{suffix}_incidence.csv",
        "loss j width left right_constant ordinary_extra common graph constant b_6_5",
        rows,
    )
    for label, restore in [("open", 0), ("restored", add)]:
        c = base + change + op + restore
        lab = f"sextic_pencil_{label}{suffix}"
        write(
            out / f"{lab}.csv",
            "X r d j q_power loss parameter ordinary complementary_constant graph signed_open signed_restoration constant curve multiplier curve_2 multiplier_2 Omega",
            [
                (
                    "X6",
                    *z,
                    lead(3, 3, 3) + j,
                    5,
                    "u_3_7",
                    left,
                    right,
                    change,
                    op,
                    restore,
                    c,
                    "" if gv else "b_6_5",
                    coeff,
                    "",
                    0,
                    c if gv else "",
                )
            ],
        )
        specialize(src, out, suffix, lab, c, coeff)
        print(lab, "constant", c, "coefficient of b_6_5", coeff, flush=True)


def specialize(src, out, suffix, lab, c, b):
    t = read(src / f"modular_form_r3_extended{suffix}.csv")
    keys = tuple(t[0])
    assert keys[4] == "parameter" and keys[-1] == "coefficient"
    rows = Counter()
    for x in t:
        u = x["parameter"]
        for v, w in [("constant", c), ("b_6_5", b)] if u == "u_3_7" else [(u, 1)]:
            if w:
                y = x | {"parameter": v}
                rows[tuple(y[z] for z in keys[:-1])] += w * F(x["coefficient"])
    assert len(
        {p[4] for p, m in rows.items() if p[4] and p[4] != "constant" and m}
    ) == (9 if suffix else 12)
    write(
        out / f"modular_form_r3_{lab}.csv",
        " ".join(keys),
        ((*u, x) for u, x in rows.items() if x),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--dest", type=Path)
    p.add_argument("--gv", action="store_true")
    args = p.parse_args()
    src = folder("X6")
    out = args.dest / "X6" if args.dest else src
    out.mkdir(parents=True, exist_ok=True)
    a, b = no_sections(out)
    incidences(src, out, False, a, b)
    if args.gv:
        incidences(src, out, True, a, b)
