"""Two-curve quotients and a marked bundle on X8. See OCTIC_QUOTIENTS.md."""

import argparse
from collections import Counter
from itertools import combinations, product
from math import comb, floor
from pathlib import Path

# isort: off
from octic_global import line_bundle, marked_bundle
from common import covers, key, lead, read, write
from geometry import lines, m, MODELS
from restricted import folder
from incidence import start, support, points
from neutral_frames import factors
from projection import profiles, layers, reverse, sections
from branch_lines import strata, curve_marks, graph_conics, incidence_series
from dual_poly import dual
from surface_flags import threshold
from cubic_lifts import charge
from two_curve_frames import unit, wedge, rank, lift, nullity


def test(out):
    e = start(2, 3, 2) + 5
    kept = []
    data = []
    for u, A in profiles(2, 3, 2, e):
        B = reverse(A, 6)
        c = sections(B, 1)
        rule = (
            "line"
            if B[0] == (1, -1)
            else "dual"
            if c > u
            else "square"
            if A[0] == (3, -3)
            else "mark"
        )
        if rule in ("mark", "square"):
            kept.append((A, u - c))
        data.append((u, " ".join(f"{b}/{a}" for a, b in A), c, rule))
    assert kept == [(((3, -3), (1, -4), (2, -9)), 0), (((3, -2), (3, -14)), 1)]
    for s in (1, 2):
        assert all(3 * t < 10 * s for t, _ in layers(2, s, 3))
    assert support(2, 3, 2) - 5 - 3 * (m(2, 2) - m(2, 1)) == -7
    write(out / "octic_quotients_profiles.csv", "allowance slopes dual_cost test", data)


def mul(a, b):
    return [sum(a[j] * b[i - j] for j in range(i + 1)) for i in range(4)]


def roots(p):
    # Cyclic over the projected line. Off the branch there are two lifts
    # for every positive multiplicity. At a branch point count square roots
    # modulo powers through order three.
    h = [1, 0, 0, 0]
    for j in range(len(p) - 2):
        h = mul(h, [1, -2, 2, -2])
    for r in p:
        h = mul(h, [1, 1, int(r >= 2), 2 if r == 2 else int(r > 2)])
    v = curve_marks(p, 3)
    assert h == [v[0], v[1], v[2] - 2 * v[0], v[3] - 2 * v[1]]
    return *v, h[3]


def primitive(out):
    a = strata()
    assert a == strata((1, 5, 17, 29))
    data = [(" ".join(map(str, p)), v, *roots(p)) for p, v in a.items()]
    write(
        out / "octic_quotients_roots.csv",
        "partition lines h0 h1 h2 h3 cyclic_three",
        data,
    )
    z = sum(row[1] * row[-1] for row in data)
    v = incidence_series(3)
    assert z == v[3] - 2 * v[1]
    return z


def smooth():
    rel = [unit(i, 3) for i in range(3)]
    rel.extend([((i, i + 1, 1), (i + 1, i, -1)) for i in (0, 1)])
    mid = [((0, 2, 1), (1, 1, -1)), ((1, 1, 1), (2, 0, -1))]
    for j in range(3):
        count = Counter()
        for sub in combinations(rel, 3 - j):
            images = [wedge(sub + q) for q in combinations(mid, j)]
            count["open"] += rank(images)
            count["total"] += len(images)
        yield "conic", j, count["open"], count["total"]


def systems():
    L = [unit(0, k) for k in [2, 3]]
    R = [unit(i, k) for i in [1, 2] for k in [2, 3]]
    R.append(((1, 1, 1), (2, 0, -1)))
    for j in range(3):
        D = [wedge(a + b) for a in combinations(L, j) for b in combinations(R, 3 - j)]
        yield "cyclic", j, sum(map(bool, D)), len(D)
    for label, (v, w) in [("skew", (0, 1)), ("same", (2, 3))]:
        for j, r in enumerate(R):
            images = []
            for g in R:
                images.extend([wedge((unit(0, v), g, r)), wedge((g, unit(0, w), r))])
            yield label, j, rank(images), 2 * (len(R) - 1)


def field(q, common):
    basis = [unit(i, j) for i in (1, 2) for j in (2, 3)]
    count = 0
    for a, b in product(range(q), repeat=2):
        A = unit(0, 2) + lift((1, 0, 0), 3, a)
        B = unit(0, 3) + lift((0, int(common), int(not common)), 3, b)
        forms = [wedge((A, B, v)) for v in basis]
        h = nullity(forms, q)
        count += (q**h - 1) // (q - 1)
        assert not nullity([wedge((A, B, ((1, 1, 1), (2, 0, -1))))], q)
    predicted = (q + 2) * common
    assert count == predicted
    return q, int(common), q * q, q * q * (q**4 - 1) // (q - 1), count, predicted


def chart(out):
    primitive_count = primitive(out)
    coeffs = graph_conics()
    assert coeffs == graph_conics((2, 17, 193, 2003))
    N = lines(2)
    e = MODELS[2][2]
    rows = [*smooth(), *systems()]
    write(out / "octic_quotients_flags.csv", "chart index open total", rows)
    write(
        out / "octic_quotients_fields.csv",
        "q common lifts normal_flags deleted expected",
        [field(q, b) for q in [2, 3, 5, 7] for b in (0, 1)],
    )
    result = {}
    for tag in ("conic", "cyclic", "skew", "same"):
        n, h = [sum(r[j] for r in rows if r[0] == tag) for j in (2, 3)]
        assert h == (comb(7, 3) if tag in ("conic", "cyclic") else 5 * 8)
        result[tag] = (n, h)
    # The four simple branch points each remove three fixed normal flags.
    ext = 2 * (1 + 4) - 4 * (2 + 1)
    hot, total = result["same"]
    locs = [
        ("conic", coeffs[-1], *result["conic"], 12),
        ("cyclic", primitive_count, *result["cyclic"], 19),
        ("skew", N * (N - 2), *result["skew"], 11),
        ("conjugate", N, hot, total, 15),
        ("repeated", N, hot + ext, total, 11),
        ("bundle", e, marked_bundle(), marked_bundle(), 21),
    ]
    vals = []
    for tag, count, a, b, dim in locs:
        v = count * (-1) ** dim
        vals.append((tag, count, dim, a, b - a, b, v * a, v * (b - a), v * b))
    write(
        out / "octic_quotients_strata.csv",
        "chart multiplicity dimension open deleted total signed_open signed_deleted signed_total",
        vals,
    )
    return tuple(sum(row[i] for row in vals) for i in (6, 7))


def solve(src, out, gv, correction):
    name = "octic_quotients" + ("_gv" if gv else "")
    k, d = 2, 2
    z = 3, d, 6
    assert floor(start(k, 3, d)) + 5 == z[-1] and not list(covers(k, *z))
    t = {key(w): w for w in read(src / "dual_polar.csv")}
    assert t[z]["status"] == "input"
    B = factors(k, src, gv)
    rules = {a: {None: b} for a, b in B.items()}
    v, u = ((4, 4),), ((4, 5),)
    opened, deleted = correction
    incid = []
    for i in range(6):
        entries = [("full", 0, 2, threshold(k, 4, 0), 0)]
        L, R, Y = dual(k, 3, d, i, entries, B, rules)
        assert set(Y) <= {(), u, v} and set(L) == {()}
        w = -line_bundle() if i == 4 else opened + deleted if i == 5 else 0
        val = Y[()] + w
        if i < 4:
            assert not any(Y) and val == int(t[3, d, i + 1]["Omega"])
        elif i == 4:
            frame = read(src / ("degree_two_gv.csv" if gv else "degree_two.csv"))[0]
            assert val == int(frame["constant"]) and Y.get(v, 0) == int(
                frame["multiplier"]
            )
        if gv or i < 5:
            (a, b, c, f, _, _, _), _, _ = charge(k, d, i, B)
            assert a == L[()] and a + f == Y[()] and f == b * c
        incid.append(
            (
                "X8",
                3,
                d,
                i + 1,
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
        prev = read(out / "octic_quotients.csv")[0]
        assert not any(Y)
        assert (
            val
            == int(prev["constant"])
            + int(prev["multiplier"]) * B[4, 5]
            + int(prev["multiplier_2"]) * B[4, 4]
        )
    else:
        assert (Y[u], Y[v]) == (-9, -9 * points(MODELS[2][2], 1))
    write(
        out / f"{name}_incidence.csv",
        "X r d j loss ordinary complementary_constant correction constant b_4_5 b_4_4",
        incid,
    )
    write(
        out / f"{name}.csv",
        "X r d j q_power loss parameter ordinary complementary_constant signed_open signed_restoration before_restoration constant curve multiplier curve_2 multiplier_2 Omega",
        [
            (
                "X8",
                *z,
                lead(k, 3, d) + z[2],
                5,
                t[z]["parameter"],
                L[()],
                R.get((), 0),
                opened,
                deleted,
                val - deleted,
                val,
                "" if gv else "b_4_5",
                Y.get(u, 0),
                "" if gv else "b_4_4",
                Y.get(v, 0),
                val if gv else "",
            )
        ],
    )
    print(name, z, val, opened, deleted, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--gv", action="store_true")
    p.add_argument("--dest", type=Path)
    args = p.parse_args()
    src = folder("X8")
    out = args.dest / "X8" if args.dest else src
    test(out)
    corrections = chart(out)
    solve(src, out, False, corrections)
    if args.gv:
        solve(src, out, True, corrections)
