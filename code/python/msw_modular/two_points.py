"""Length two on the exceptional quintic pencil and the degree-one frame. See TWO_POINTS.md."""

import argparse
from collections import Counter
from itertools import combinations
from math import comb, floor
from pathlib import Path

# isort: off
from common import F, key, lead, covers, read, write
from geometry import lines, m, MODELS
from incidence import support, start
from restricted import folder
from surface_flags import threshold
from neutral_frames import factors
from two_curve_frames import (
    wedge,
    unit,
    profiles,
    reverse,
    sections,
    excluded_by_commutation,
    pieces,
    section_gap,
)
from dual_poly import dual
from cubic_lifts import charge


def plane_test(out):
    info = []
    for slack, A in profiles(5, 3, 1, start(5, 3, 1) + 6):
        B = reverse(A, 6)
        need = sections(B, 1)
        if B[0] == (1, -1) or need > slack:
            reason = "dual"
        elif excluded_by_commutation(5, 3, 1, A):
            reason = "forward"
        elif excluded_by_commutation(5, 3, -1, B):
            reason = "reverse"
        elif B[0] == (2, -2) and B[1][1] == -2 * B[1][0] and slack <= 3:
            reason = "gap"
        else:
            assert not slack and A == ((3, -3), (3, -6), (3, -9), (3, -12), (3, -14))
            reason = "matrix_or_line"
        info.append((slack, " ".join(f"{p}/{g}" for g, p in A), need, reason))
    print("planes", Counter(t[-1] for t in info), flush=True)
    assert sum(x[-1] == "matrix_or_line" for x in info) == 1
    write(out / "two_points_profiles.csv", "allowance slopes dual_cost test", info)
    for n in (2, 3):
        for s in range(1, n):
            assert all(z < s * (F(5, 2) - F(1, 3)) for _, z in pieces(5, n, s))
    assert F(1) + 2 * (F(1, 3) - F(5, 2)) < 0
    assert threshold(5, 14, 1) + section_gap(5, 2) == 6
    assert all(threshold(5, 14, x) + section_gap(5, x + 1) > 6 for x in (2, 3, 4))
    assert support(5, 3, 1) - 6 - 3 * (m(5, 2) - m(5, 1)) == -5
    cols = [unit(i, j) for i in range(3) for j in (2, 3, 4)]
    cols.extend([((0, 1, -1), (1, 0, 1)), ((1, 1, -1), (2, 0, 1))])
    choices = [
        (*z, int(bool(wedge([cols[j] for j in z])))) for z in combinations(range(11), 3)
    ]
    write(out / "two_points_columns.csv", "first second third nonzero", choices)
    opened = sum(t[-1] for t in choices)
    assert (opened, len(choices)) == (72, 165)
    return opened, len(choices) - opened


def quartic(out):
    # Binary homogeneous polynomials are represented by lists in order H^i h^(n-i).
    jet = [1]
    for p in (1, 1, 2):
        jet = [x * p + 3 * y for x, y in zip(jet + [0], [0] + jet, strict=True)]
    assert jet == [2, 15, 36, 27]
    H = sum(jet[1:])
    h = sum(jet[2:])
    genus = 1 + (6 * H + 2 * h) // 2
    cusp = 2 * H + 4 * h
    node = comb(h - 1, 2) - genus - cusp
    assert (H, h, genus, cusp, node) == (78, 63, 298, 408, 1185)
    nu = 2 - 2 * genus
    rows = [
        ("smooth", 3 - (nu - node), -4, 0),
        ("one_node", nu - 2 * node - cusp, -3, 1),
        ("two_nodes", node, -2, 2),
        ("cusp", cusp, -2, 1),
    ]
    assert sum(v for _, v, t, c in rows) == 3
    assert sum(v * c for _, v, t, c in rows) == nu
    assert sum(v * t for _, v, t, c in rows) == MODELS[5][2] + 2
    assert sum(v * t * t for _, v, t, c in rows) == 4536
    write(
        out / "two_points_quartic.csv",
        "stratum parameter_euler curve_euler singular_points",
        rows,
    )
    return rows


def pair(x):
    return x * (x - 1) // 2


def quot(out):
    e = MODELS[5][2]
    y = 2 * e
    # The two exceptional base points in Euler characteristic form the line.
    a = 2
    genuine = []
    z0 = pair(a)
    z1 = a * (y - 2 - (a - 1))
    genuine.append(("different", z0, z1, 4 * pair(e) - z0 - z1))
    genuine.append(("cyclic", a, 2 * a, 6 * e - 3 * a))
    genuine.append(("split", 0, a, e - a))
    total = 4 * pair(e) + 7 * e
    assert total == 3 * y + pair(y) == 79000
    curves = quartic(out)
    deleted = []
    for kind, c, v, num in curves:
        # Sum over s in the projective plane of sections with zero locus R_s.
        # Derivative of s has rank two at each smooth point and one at a singular point.
        rank = 2 * v - num
        r0 = pair(e + v) - v
        r1 = (e + v - 1) * (e - v)
        deleted.extend(
            [
                (kind + "_different", c * r0, c * r1, c * (4 * pair(e) - r0 - r1)),
                (
                    kind + "_cyclic",
                    c * (3 * e + 3 * v - rank),
                    c * rank,
                    c * (3 * e - 3 * v),
                ),
                (kind + "_split", c * v, c * (e - v), 0),
            ]
        )
    A, B = ([sum(z[i] for z in part) for i in (1, 2, 3)] for part in (genuine, deleted))
    assert A == [3, -800, 79797] and B == [99675, 115662, 21663]
    assert sum(A) == total and sum(B) == 3 * total
    write(
        out / "two_points_evaluation.csv",
        "source stratum rank0 rank1 rank2",
        (
            (tag, *t)
            for tag, part in (("all", genuine), ("deleted", deleted))
            for t in part
        ),
    )
    rows = []
    for j in (1, 2):
        q = sum(comb(14 - h, j) * v for h, v in enumerate(A))
        b = sum(comb(5 - h, j) * v for h, v in enumerate(B))
        # To recover the single-column part multiply by (-1)^6 and width -12.
        dim = 8 + j * (14 - j - 2)
        assert dim % 2 == j % 2
        rows.append((j, dim, q, q - b, b))
    write(
        out / "two_points_incidence.csv", "columns dimension total open deleted", rows
    )
    values = [rows[1][a] - 12 * rows[0][a] for a in (2, 3, 4)]
    assert values[0] == -78 * total + pair(2) + 2
    assert sum(values[1:]) == values[0]
    return values[1:]


def relative(out):
    mat = plane_test(out)
    pen = quot(out)
    n = lines(5)
    write(
        out / "two_points_signed.csv",
        "chart multiplicity per_line_open per_line_deleted signed_open signed_deleted total",
        (
            (tag, n, a, b, n * a, n * b, n * (a + b))
            for tag, (a, b) in [("pencil", pen), ("matrix", mat)]
        ),
    )
    return n * sum(pen), n * sum(mat), n * (pen[0] + mat[0]), n * (pen[1] + mat[1])


def solve(src, out, gv, corrections):
    k, d = 5, 1
    suffix = "_gv" if gv else ""
    raw = {key(t): t for t in read(src / "dual_polar.csv")}
    u = (3, d, floor(start(k, 3, d)) + 6)
    assert u == (3, 1, 8) and raw[u]["status"] == "input" and not list(covers(k, *u))
    B = factors(k, src, gv)
    rules = {a: {None: b} for a, b in B.items()}
    one = read(src / f"pencil_point{suffix}.csv")[0]
    c5 = ((14, 5),)
    c6 = ((14, 6),)
    details = []
    pen, mat, opened, deleted = corrections
    assert pen + mat == opened + deleted
    for i in range(7):
        E = [
            ("full", x, x + 1, threshold(k, 14, x), 0)
            for x in range(5)
            if threshold(k, 14, x) <= i
        ]
        L, R, Y = dual(k, 3, d, i, E, B, rules)
        assert set(Y) <= {(), c5, c6} and set(L) == {()}
        a, w = 0, 0
        if i == 4:
            v = 3 * m(k, 2) - (m(k, 3) - 4)
            a = lines(k) * (comb(v, 2) - v * v)
        elif i == 5:
            a = int(one["pencil_shift"])
        elif i == 6:
            a, w = pen, mat
        value = Y[()] + a + w
        if i < 5:
            assert not any(Y) and value == int(raw[3, 1, i + 2]["Omega"])
            (t, _, _, h, _, _, _), _, _ = charge(k, 1, i, B)
            assert t + h == value
        elif i == 5:
            assert value == int(one["constant"]) and Y.get(c5, 0) == int(
                one["multiplier"]
            )
        details.append(
            (
                "X5",
                3,
                d,
                i + 2,
                i,
                L[()],
                R.get((), 0),
                a,
                w,
                value,
                Y.get(c5, 0),
                Y.get(c6, 0),
            )
        )
    if gv:
        original = read(out / "two_points.csv")[0]
        assert (
            value
            == int(original["constant"])
            + int(original["multiplier"]) * B[14, 6]
            + int(original["multiplier_2"]) * B[14, 5]
        )
        assert not any(Y)
    else:
        assert (Y[c5], Y[c6]) == (2400, -12)
    tag = "two_points" + suffix
    write(
        out / f"{tag}_incidence_terms.csv",
        "X r d j loss ordinary complementary_constant pencil matrix constant B14_5 B14_6",
        details,
    )
    write(
        out / f"{tag}.csv",
        "X r d j q_power loss parameter ordinary complementary_constant signed_open signed_restoration before_restoration constant curve multiplier curve_2 multiplier_2 Omega",
        [
            (
                "X5",
                *u,
                lead(k, 3, d) + u[2],
                6,
                raw[u]["parameter"],
                L[()],
                R[()],
                opened,
                deleted,
                Y[()] + opened,
                value,
                "" if gv else "b_14_6",
                Y.get(c6, 0),
                "" if gv else "b_14_5",
                Y.get(c5, 0),
                value if gv else "",
            )
        ],
    )
    print(
        tag,
        "open correction",
        opened,
        "deleted",
        deleted,
        "combined",
        value,
        flush=True,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--dest", type=Path)
    p.add_argument("--gv", action="store_true")
    args = p.parse_args()
    src = folder("X5")
    out = args.dest or src
    corrections = relative(out)
    solve(src, out, False, corrections)
    if args.gv:
        solve(src, out, True, corrections)
