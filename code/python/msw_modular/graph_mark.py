"""A marked graph line in the octic cubic. See GRAPH_MARK.md."""

import argparse
from itertools import combinations
from math import comb, floor
from pathlib import Path

# isort: off
from common import covers, key, lead, read, write
from geometry import lines, m, MODELS
from restricted import folder
from incidence import start, support, points
from neutral_frames import factors
from projection import profiles, layers, reverse, sections
from framed_three import nonzero, strata, gr, pi
from dual_poly import dual
from surface_flags import threshold
from cubic_lifts import charge


def test(out):
    e = start(2, 3, 1) + 4
    accepted = []
    data = []
    for u, A in profiles(2, 3, 1, e):
        B = reverse(A, 6)
        c = sections(B, 1)
        rule = "line" if B[0] == (1, -1) else "dual" if c > u else "bundle"
        if rule == "bundle":
            assert A[0] == (3, -3) and A[1][1] < -2 * A[1][0]
            accepted.append((A, u - c))
        data.append((u, " ".join(f"{b}/{a}" for a, b in A), c, rule))
    assert len(accepted) == 2 and all(x == 1 for _, x in accepted)
    for s in (1, 2):
        assert all(3 * t < 11 * s for t, _ in layers(2, s, 3))
    for c in range(2):
        J0 = support(2, 3, 1) - 4 - 3 * (m(2, 2) - m(2, 1))
        assert J0 + 2 * c == -6 + 2 * c
    write(out / "graph_mark_profiles.csv", "allowance slopes dual_cost test", data)


def basis(i, n):
    return tuple(int(i == j) for j in range(n))


def matrices():
    old = {
        p: int(nonzero([basis(i, 8) for i in p], 0)) for p in combinations(range(8), 3)
    }
    assert sum(old.values()) == strata(1)[0] == 30
    return old


def flags(out):
    # W has basis x e1, y e1, x e2, y e2, x e3, y e3, b1, b2.
    # p off the projected line, over the line on the other sheet, or on R.
    e = MODELS[2][2]
    n = 4
    tests = [
        ("off", e - (4 - n), (0, 2, 4)),
        ("other", 2 - n, (6, 7)),
        ("graph", 2 - n, (6, 7, 0, 1)),
        ("branch", n, (6, 7, 0)),
    ]
    assert sum(z for _, z, _ in tests) == e
    rows = []
    old = matrices()
    data = []
    for tag, z, mask in tests:
        opened = total = 0
        for p, proper in old.items():
            for j in p:
                if j not in mask:
                    data.append((tag, *p, j, proper))
                    opened += proper
                    total += 1
        assert total == (8 - len(mask)) * comb(7, 2)
        rows.append((tag, z, opened, total - opened, total))
    rows.append(("point_on_quotient", 2, 30, 26, 56))
    # Gr(3,4) for the cubic system on R. Deleting its base point curve
    # leaves Euler 2. For the two fixed systems there is one syzygy.
    other = []
    for miss in (1, 2):
        b = 6 if miss == 2 else 7
        for p in combinations([*range(6), b], 3):
            other.append((miss, *p, old[p]))
    assert len(other) == 2 * comb(7, 3)
    a = sum(t[-1] for t in other)
    rows.append(("cubic_system", 1, a, len(other) - a, len(other)))
    # The plane bundle quotient has two choices of support. For p away
    # from L there is a pencil. Over p on L there is an affine line.
    for label, z, f in [("bundle_away", 1, 2), ("bundle_on", 2, 1)]:
        rows.append((label, 2 * z, f, 0, f))
    for on in (False, True):
        split = (0, 1, -1) if on else (0, 0, 0)
        assert sum(2 - a for a in split) == 6 and sum(3 - a for a in split) == 9
        assert 2 + 6 - 5 + (21 - 9) == 15
        for q in (2, 3, 5):
            # Framing choices before and after dividing by Aut E.
            aut = (q - 1) ** 2 * q**3
            all_frames = (
                ((q - 1) if on else q * q - 1) * (q * q - q) * q ** (3 if on else 2)
            )
            assert all_frames == aut * (q if on else q + 1)
            assert (gr(4, 3, q) - pi(1, q)) * gr(7, 3, q) == (q**2 + q**3) * gr(7, 3, q)
    write(out / "graph_mark_flags.csv", "stratum i j k marked proper", data)
    write(out / "graph_mark_cubic.csv", "missing i j k proper", other)
    N = lines(2)
    write(
        out / "graph_mark_strata.csv",
        "stratum base_euler open deleted total signed_open signed_deleted signed_total",
        [(*r, *(-N * r[1] * v for v in r[2:])) for r in rows],
    )
    opened, deleted = [-N * sum(r[1] * r[i] for r in rows) for i in (2, 3)]
    assert opened + deleted == -N * (5 * e * comb(7, 2) + 2 * 56 + 2 * 35 + 8)
    return opened, deleted


def calc(src, out, gv, correction):
    lab = "graph_mark" + ("_gv" if gv else "")
    k = 2
    z = 3, 1, 6
    assert floor(start(k, 3, 1)) + 4 == z[-1] and not list(covers(k, *z))
    t = {key(w): w for w in read(src / "dual_polar.csv")}
    assert t[z]["status"] == "input"
    B = factors(k, src, gv)
    rules = {a: {None: b} for a, b in B.items()}
    v, u = ((5, 3),), ((5, 4),)
    opened, deleted = correction
    incid = []
    for i in range(5):
        entries = [
            ("full", x, x + 1, threshold(k, 5, x), 0)
            for x in (0, 1)
            if threshold(k, 5, x) <= i
        ]
        L, R, Y = dual(k, 3, 1, i, entries, B, rules)
        assert set(Y) <= {(), u, v} and set(L) == {()}
        w = -56 * lines(k) if i == 3 else opened + deleted if i == 4 else 0
        val = Y[()] + w
        if i < 3:
            assert not any(Y) and val == int(t[3, 1, i + 2]["Omega"])
        elif i == 3:
            frame = read(src / ("frame_gv.csv" if gv else "frame.csv"))[0]
            assert val == int(frame["constant"]) and Y.get(v, 0) == int(
                frame["multiplier"]
            )
        if gv or i < 4:
            (a, b, c, d, _, _, _), _, _ = charge(k, 1, i, B)
            assert a == L[()] and a + d == Y[()] and d == b * c
        incid.append(
            (
                "X8",
                3,
                1,
                i + 2,
                i,
                L[()],
                R.get((), 0),
                w,
                val,
                Y.get(u, 0),
                Y.get(v, 0),
            )
        )
    if gv:
        prev = read(out / "graph_mark.csv")[0]
        assert not any(Y)
        assert (
            val
            == int(prev["constant"])
            + int(prev["multiplier"]) * B[5, 4]
            + int(prev["multiplier_2"]) * B[5, 3]
        )
    else:
        assert (Y[u], Y[v]) == (-8, -8 * points(MODELS[2][2], 1))
    write(
        out / f"{lab}_incidence.csv",
        "X r d j loss ordinary complementary_constant correction constant b_5_4 b_5_3",
        incid,
    )
    write(
        out / f"{lab}.csv",
        "X r d j q_power loss parameter ordinary complementary_constant signed_open signed_restoration before_restoration constant curve multiplier curve_2 multiplier_2 Omega",
        [
            (
                "X8",
                *z,
                lead(k, 3, 1) + z[2],
                4,
                t[z]["parameter"],
                L[()],
                R.get((), 0),
                opened,
                deleted,
                val - deleted,
                val,
                "" if gv else "b_5_4",
                Y.get(u, 0),
                "" if gv else "b_5_3",
                Y.get(v, 0),
                val if gv else "",
            )
        ],
    )
    print(lab, z, val, opened, deleted, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--gv", action="store_true")
    p.add_argument("--dest", type=Path)
    args = p.parse_args()
    src = folder("X8")
    out = args.dest / "X8" if args.dest else src
    test(out)
    corrections = flags(out)
    calc(src, out, False, corrections)
    if args.gv:
        calc(src, out, True, corrections)
