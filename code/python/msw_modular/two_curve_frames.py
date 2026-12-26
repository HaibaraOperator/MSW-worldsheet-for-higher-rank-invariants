"""Ordinary Euler strata on the quintic at cubic degree two. See TWO_CURVE_FRAMES.md."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, floor
from pathlib import Path

# isort: off
from common import F, read, write, lead, covers, key
from cubic_lifts import profiles, reverse, sections, start, charge, support
from geometry import conics, lines, m
from restricted import folder
from neutral_frames import factors
from projection_height import excluded_by_commutation
from two_end import pieces, section_gap
from surface_flags import threshold
from dual_poly import dual
from charged import load


def wedge(cols):
    """Expand the determinant in five independent linear coordinates."""
    ans = Counter()
    for terms in product(*cols):
        a, b, c = [x[0] for x in terms]
        if len({a, b, c}) < 3:
            continue
        v = terms[0][2] * terms[1][2] * terms[2][2]
        ans[tuple(sorted(q[1] for q in terms))] += v * (-1) ** int(
            (a > b) + (a > c) + (b > c)
        )
    return {u: v for u, v in ans.items() if v}


def rank(forms):
    pivots = {}
    for p in forms:
        x = Counter(p)
        while x:
            a = min(x)
            v = x[a]
            if not v:
                del x[a]
            elif a not in pivots:
                pivots[a] = {j: Q(h, v) for j, h in x.items()}
                break
            else:
                for j, h in pivots[a].items():
                    x[j] -= v * h
    return len(pivots)


def unit(i, l):
    return ((i, l, 1),)


def smooth():
    """Plane conic. The two relation generators of middle weight form one pencil."""
    rel = [unit(i, u) for i in range(3) for u in (3, 4)]
    rel.extend([((i, i + 1, 1), (i + 1, i, -1)) for i in (0, 1)])
    mid = [((0, 2, 1), (1, 1, -1)), ((1, 1, 1), (2, 0, -1))]
    counts = Counter()
    for p in range(3):
        for others in combinations(rel, 3 - p):
            images = [wedge(others + Q0) for Q0 in combinations(mid, p)]
            counts[p, True] += rank(images)
            counts[p, False] += len(images) - rank(images)
    return counts


def line_spaces(double):
    # x0,x1 on the degree-one twist line. On distinct lines x2,x3
    # restrict to a basis on the component carrying the trivial twist.
    left = (2, 3, 4) if double else (0, 1, 4)
    right = [unit(i, u) for i in (1, 2) for u in (2, 3, 4)]
    right.append(((1, 1, 1), (2, 0, -1)))
    return left, right


def one_shared_column(double):
    """Intersection dimension one. The determinant of a graph is linear."""
    left, right = line_spaces(double)
    for v, w in combinations(left, 2):
        for j, q in enumerate(right):
            images = []
            for h in right:
                images.extend((wedge([unit(0, v), h, q]), wedge([h, unit(0, w), q])))
            r = rank(images)
            yield v, w, j, r


def character(i, h):
    v = [0] * 5
    v[i] -= 1
    for row, u, _ in h[:1]:
        v[row - 1] += 1
        v[u] += 1
    return tuple(v)


def no_shared_column(double):
    left, right = line_spaces(double)
    grouped = defaultdict(list)
    for i, u in enumerate(left):
        for j, col in enumerate(right):
            grouped[character(u, col)].append((i, j))
    results = []
    for pairs in grouped.values():
        # In a fixed weight space a single entry gives zero determinant.
        # The remaining cases have at most three entries.
        kinds = []
        for a, b in combinations(pairs, 2):
            i, j = a
            s, t = b
            if i == s:
                continue
            cols = [unit(0, h) for h in left]
            cols[i] = right[j]
            cols[s] = right[t]
            if wedge(cols):
                kinds.append((a, b))
        results.append((pairs, kinds))
    return results


def chart_euler(out):
    rows = []
    for p in (0, 1, 2):
        h = smooth()
        rows.append(
            ("conic", p, "middle", comb(8, 3 - p) * comb(2, p), h[p, True], h[p, False])
        )
    assert sum(row[4] for row in rows) == 67
    flags = []
    multiple = []
    for double in (False, True):
        tag = "repeated" if double else "distinct"
        for v, w, j, t in one_shared_column(double):
            flags.append((tag, v, w, j, t))
        e = sum(row[4] for row in flags if row[0] == tag)
        assert e == (156 if double else 171)
        for j, (pairs, edges) in enumerate(no_shared_column(double)):
            # When the dimension is two a nonempty complement of the two
            # coordinate points has Euler number zero. The triples below
            # have identically zero determinant.
            assert len(pairs) <= 2 or not edges
            assert not edges or len(edges) == 1 and len(pairs) == 2
            multiple.append(
                (
                    tag,
                    j,
                    len(pairs),
                    " ".join(f"{x},{y}" for x, y in pairs),
                    len(edges),
                    0,
                )
            )
        dim0 = 21 - 2 * double
        dim1 = 12 - 2 * double
        rows.append((tag, 0, "split", dim0, 0, dim0))
        rows.append((tag, 1, "split", 21 * dim1, e, 21 * dim1 - e))
    # Nonsplit self-extensions along the same rigid line.
    # Its 3x3 quadratic coefficient map has rank three off a reduced
    # determinant divisor of degree three on the parameter line.
    for rank0, n in [(3, 2 - 3), (2, 3)]:
        rows.append(("repeated", 0, "rank" + str(rank0), n, n, 0))
        rows.append(("repeated", 1, "rank" + str(rank0) + "_syzygy", 3 * n, 3 * n, 0))
        deleted = 6 + (2 if rank0 == 3 else 0)
        rows.append(
            (
                "repeated",
                1,
                "rank" + str(rank0) + "_normal",
                18 * n,
                (18 - deleted) * n,
                deleted * n,
            )
        )
    ans = {}
    for tag in ("conic", "distinct", "repeated"):
        total, genuine, dropped = (
            sum(a[i] for a in rows if a[0] == tag) for i in (3, 4, 5)
        )
        assert total == genuine + dropped
        ans[tag] = (total, genuine, dropped)
    assert ans == {
        "conic": (120, 67, 53),
        "distinct": (273, 171, 102),
        "repeated": (273, 190, 83),
    }
    write(
        out / "two_curve_strata.csv",
        "type index stratum total_euler open_euler deleted_euler",
        rows,
    )
    write(
        out / "two_curve_flags.csv",
        "type first second generator determinant_rank",
        flags,
    )
    write(
        out / "two_curve_weights.csv",
        "type space dimension entries cross_terms open_euler",
        multiple,
    )
    return ans


def nullity(forms, p):
    pivots = {}
    for vals in forms:
        d = {x: v % p for x, v in vals.items() if v % p}
        while d:
            j = min(d)
            if j not in pivots:
                pivots[j] = {a: v * pow(d[j], -1, p) % p for a, v in d.items()}
                break
            for a, v in pivots[j].items():
                if a != j:
                    w = (d.get(a, 0) - v * d[j]) % p
                    if w:
                        d[a] = w
                    else:
                        d.pop(a, None)
            del d[j]
    return len(forms) - len(pivots)


def two_planes(p):
    for a, b in combinations(range(3), 2):
        c = 3 - a - b
        for u in range(p if c > a else 1):
            for v in range(p if c > b else 1):
                A = [0] * 3
                B = [0] * 3
                A[a] = B[b] = 1
                A[c] = u
                B[c] = v
                yield A, B


def lift(z, r, e):
    a, b, c = z if r == 3 else (z[0], 0, z[1])
    return ((1, 0, a), (1, 1, b - e), (2, 0, e), (2, 1, c))


def field_test(p, r):
    """Count the deleted normal flags directly over the indicated prime field."""
    H = 0
    del_count = 0
    basis = [unit(a, i) for a in (1, 2) for i in range(2, 5)]
    for u, v in two_planes(p):
        for a, b in product(range(p), repeat=2):
            A, B = [
                tuple((0, i + 2, t) for i, t in enumerate(y) if t) + lift(y, r, j)
                for y, j in ((u, a), (v, b))
            ]
            forms = [wedge((A, B, g)) for g in basis]
            h = nullity(forms, p)
            H += 1
            del_count += (p**h - 1) // (p - 1)
            assert nullity([wedge((A, B, ((1, 1, 1), (2, 0, -1))))], p) == 0
    assert H == (1 + p + p * p) * p * p
    predicted = (p + 1) * (p * p + p + 1 + int(r == 3))
    assert del_count == predicted, (del_count, predicted)
    return p, r, H, H * (p**6 - 1) // (p - 1), del_count, predicted


def projection():
    for slack, a in profiles(5, 3, 2, start(5, 3, 2) + 5):
        b = reverse(a, 6)
        u = sections(b, 1)
        if b[0] == (1, -1) or u > slack:
            reason = "dual"
        elif excluded_by_commutation(5, 3, 2, a):
            reason = "forward"
        elif excluded_by_commutation(5, 3, -2, b):
            reason = "reverse"
        elif b[0] == (2, -2) and b[1][1] == -2 * b[1][0] and slack <= 3:
            reason = "gap"
        else:
            assert (slack, a) == (0, ((3, -3), (3, -6), (3, -9), (4, -16), (2, -9)))
            reason = "matrix_or_line"
        yield slack, " ".join(f"{p}/{g}" for g, p in a), u, reason


def checks(out):
    rows = list(projection())
    assert sum(t[-1] == "matrix_or_line" for t in rows) == 1
    print("profiles", Counter(t[-1] for t in rows), flush=True)
    write(out / "two_curve_profiles.csv", "allowance slopes dual_cost test", rows)
    for n in (2, 3):
        for s in range(1, n):
            assert all(bound < s * (F(5, 2) - F(2, 3)) for _, bound in pieces(5, n, s))
    assert all(threshold(5, 13, x) + section_gap(5, x + 2) > 5 for x in (2, 3))
    assert threshold(5, 13, 1) + section_gap(5, 3) == 5
    assert F(1) + 2 * (F(2, 3) - F(5, 2)) < 0
    assert support(5, 3, 2) - 5 - 3 * (m(5, 2) - m(5, 1)) == -7
    D = chart_euler(out)
    write(
        out / "two_curve_fields.csv",
        "prime rank lift_pairs normal_flags deleted predicted",
        (field_test(p, r) for p in (2, 3, 5, 7) for r in (2, 3)),
    )
    N = lines(5)
    multiplicity = {"conic": conics(), "distinct": N * (N - 1), "repeated": N}
    sign = {"conic": -1, "distinct": 1, "repeated": 1}
    total, open_value, restore = (
        sum(multiplicity[a] * sign[a] * v[j] for a, v in D.items()) for j in (0, 1, 2)
    )
    assert total == open_value + restore
    write(
        out / "two_curve_signed.csv",
        "type multiplicity sign full_euler open_euler deleted_euler signed_open signed_deleted signed_full",
        (
            (
                a,
                n,
                sign[a],
                *D[a],
                sign[a] * n * D[a][1],
                sign[a] * n * D[a][2],
                sign[a] * n * D[a][0],
            )
            for a, n in multiplicity.items()
        ),
    )
    return total, open_value, restore


def charge_inputs(src, out, gv, chart):
    k, r, d, i = 5, 3, 2, 5
    u = r, d, floor(start(k, r, d)) + i
    assert u == (3, 2, 9) and not list(covers(k, *u))
    raw = {key(t): t for t in read(src / "dual_polar.csv")}
    assert raw[u]["status"] == "input"
    B, rules = load(k, src, gv)
    suffix = "_gv" if gv else ""
    z = read(src / f"commuting_cubic{suffix}.csv")[0]
    c13 = ((13, 4),)
    c15 = ((13, 5),)
    endpoints = []
    for j in range(i + 1):
        E = [
            ("full", x, x + 2, threshold(k, 13, x), 0)
            for x in range(4)
            if threshold(k, 13, x) <= j
        ]
        L, R, Y = dual(k, r, d, j, E, B, rules)
        if j < 4:
            assert Y == {(): int(raw[r, d, 4 + j]["Omega"])}
        if j == 4:
            assert Y == (
                {(): int(z["constant"])}
                if gv
                else {(): int(z["constant"]), c13: int(z["multiplier"])}
            )
        assert set(L) == {()} and set(Y) <= {(), c13, c15}
        endpoints.append(
            (
                "X5",
                3,
                2,
                4 + j,
                j,
                L[()],
                R.get((), 0),
                Y.get((), 0),
                Y.get(c13, 0),
                Y.get(c15, 0),
            )
        )
    if gv:
        # Independently generate the two ordinary sections and subtractions.
        values = factors(k, src, True)
        for j in range(6):
            (a, _, _, b, unknown, _, _), _, _ = charge(k, d, j, values)
            assert not unknown and a + b == endpoints[j][7]
        saved = read(out / "two_curve_frames.csv")[0]
        assert (
            int(saved["constant"])
            + int(saved["multiplier"]) * values[13, 5]
            + int(saved["multiplier_2"]) * values[13, 4]
            == Y[()] + chart[0]
        )
    else:
        assert (Y[c13], Y[c15]) == (-2400, 12)
    total, genuine, restored = chart
    full = Y[()] + total
    text = "two_curve_frames" + suffix
    write(
        out / f"{text}_incidence.csv",
        "X r d j loss ordinary complementary_constant sum_constant B13_4 B13_5",
        endpoints,
    )
    write(
        out / f"{text}.csv",
        "X r d j q_power loss parameter ordinary complementary_constant signed_open signed_restoration before_restoration constant curve multiplier curve_2 multiplier_2 Omega",
        [
            (
                "X5",
                *u,
                lead(k, r, d) + u[2],
                i,
                raw[u]["parameter"],
                L[()],
                R.get((), 0),
                genuine,
                restored,
                Y[()] + genuine,
                full,
                "" if gv else "b_13_5",
                Y.get(c15, 0),
                "" if gv else "b_13_4",
                Y.get(c13, 0),
                full if gv else "",
            )
        ],
    )
    print(text, genuine, restored, full, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--dest", type=Path)
    p.add_argument("--gv", action="store_true")
    args = p.parse_args()
    src = folder("X5")
    out = args.dest or src
    value = checks(out)
    charge_inputs(src, out, False, value)
    if args.gv:
        charge_inputs(src, out, True, value)
