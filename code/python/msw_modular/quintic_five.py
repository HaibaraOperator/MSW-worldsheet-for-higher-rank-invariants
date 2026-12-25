"""A conditional calculation of the degree-five ideal factors on X5.

See QUINTIC_FIVE.md for the support and marked-curve assumptions. No external
curve indices are read. The characteristic-zero factor is left free.
"""

from itertools import permutations
from math import factorial

from ambient import TREES, relative_points, tree_sum, whole
from common import ROOT, read, write
from factors import combine, graph_counts, make_small, product, staircase
from read_shared import apply, load

GRIDS = ((3, 19, 307, 4919, 91841), (1, 31, 997, 30011, 1000033))


def verify_trees():
    for n, trees in TREES.items():
        codes = set()
        for row, sym in trees:
            assert len(row) == n and all(u < j for j, u in enumerate(row, 1))
            forms = {
                tuple(sorted(tuple(sorted((p[i], p[j]))) for j, i in enumerate(row, 1)))
                for p in permutations(range(n + 1))
            }
            assert len(forms) * sym == factorial(n + 1) and not codes.intersection(
                forms
            )
            codes.update(forms)
        assert len(codes) == (n + 1) ** (n - 1)


def ambient(w):
    from pencil_marks import pencil_euler

    N, C, T, Q = graph_counts(5, w)
    rational = whole(tree_sum(5, w) - N * tree_sum(5, w[:2]))
    plane = [pencil_euler(5, i, w) for i in range(12)]
    quartic = [relative_points(i, w) for i in range(5)]
    meet = [relative_points(i, w[:4]) for i in range(5)]
    slope = plane[6] - plane[4]
    assert all(
        plane[i] - (plane[10 - i] if i <= 10 else 0) == (i - 5) * slope
        for i in range(6, 12)
    )
    assert meet == [2, 55, -114, 55, 2]
    norm = slope - N * sum(quartic) - C
    assert 0 < norm < rational
    return (N, C, T, Q, rational - norm), plane, quartic, meet, norm


def factors(ref, L, model, elliptic4):
    counts, plane, quartic, meet, norm = model
    N, C = counts[:2]
    series = combine(counts, {3: C, 4: elliptic4}, 5, L)[5]
    # Simultaneously choosing a graph conic and its residual cubic
    # on the same plane is already part of the plane family.
    for i, v in enumerate(staircase(1, L)):
        series[i] -= C * v
    # Split choosing a line distinct from the one residual to a quartic.
    coeff = [0, 1] + list(range(2, L + 1))
    disjoint = product(quartic, coeff, L)
    hit = product(meet, [1, -1, 1], L)
    direct = product(
        [
            a - b if i < len(meet) else a
            for i, (a, b) in enumerate(zip(quartic, meet, strict=True))
        ],
        coeff,
        L,
    )
    incidence = product(hit, coeff[1:] + [L + 1], L)
    pair = [disjoint[i] + (meet[i] if i < len(meet) else 0) for i in range(L + 1)]
    assert all(direct[i] + incidence[i] == pair[i] for i in range(L + 1))
    pair = [0, 0, 0] + [N * (N - 1) * x for x in pair]
    g2 = ref[4] - plane[4] - pair[4]
    assert g2 > 0
    slope = norm + N * sum(quartic) + C
    result = []
    for i in range(L + 1):
        n = i - 5
        a = plane[i] if i <= 5 else (plane[10 - i] if i <= 10 else 0) + n * slope
        if i < len(plane):
            assert a == plane[i]
        b = pair[i]
        c = g2 * {4: 1, 5: -2, 6: 1}.get(i, 0)
        d = -series[n] if n >= 0 else 0
        val = a + b + c + d
        if i in ref:
            assert val == ref[i]
        # Include the decomposition at i=5, leaving the independent
        # elliptic contribution explicit and the index field empty.
        result.append([5, i, n, a, b, c, d, -int(i == 5), val if i != 5 else ""])
    return g2, result


def checks(src, fix):
    pivots, _rows = load(src)
    assert set(fix) <= {z for z, p, w in pivots}
    for sign in (-1, 1):
        trial = {
            z: sign * (17 * j + 1) for j, (z, p, w) in enumerate(pivots) if z not in fix
        }
        x, y = apply(src, trial | fix)
        x1, y1 = apply(src, trial, implied=fix)
        assert x == x1 and y == y1
        for r in range(5, 11):
            active = {z: p for z, p, w in pivots if int(p.split("_")[1]) <= r}
            sub = {p: y[p] for z, p in active.items() if z not in fix}
            extra = {z: t for z, t in fix.items() if z in active}
            a, b = apply(src, sub, r, source="u", implied=extra)
            assert a == {z: x[z] for z in active}
            assert b == {p: w for p, w in y.items() if int(p.split("_")[1]) <= r}
    summary = []
    for row in read(src / "curve_counts.csv"):
        r = int(row["r"])
        drop = sum(int(p.split("_")[1]) == r and z in fix for z, p, w in pivots)
        m = int(row["remaining"]) - drop
        summary.append((r, int(row["free"]), int(row["eliminated"]), drop, m))
    assert sum(a[3] for a in summary) == len(fix)
    return summary


def main():
    src = ROOT / "basis" / "X5"
    ref = {
        int(z["loss"]): int(z["B"])
        for z in read(src / "curve_constants.csv")
        if z["d"] == "5"
    }
    assert set(ref) == set(range(5))
    L = max(
        int(z["loss"])
        for z in read(src / "curve_coordinates.csv")
        if z["degree"] == "5"
    )
    verify_trees()
    a = ambient(GRIDS[0])
    print("grid 1", a, flush=True)
    assert a == ambient(GRIDS[1])
    E = make_small(5, L)[1]["elliptic_quartic"]
    g2, result = factors(ref, L, a, E)
    print("genus two", g2, "rows", result[3:8], flush=True)
    fixed = {f"b_5_{v[1]}": v[-1] for v in result if v[1] > 5}
    summary = checks(src, fixed)
    print(len(fixed), "new substitutions", summary, flush=True)
    write(
        src / "degree_five.csv",
        "d loss chi planes quartic_and_line genus_two isolated elliptic_multiplier B",
        result,
    )
    write(
        src / "degree_five_counts.csv",
        "r free shared_eliminated extra_eliminated remaining",
        summary,
    )
    write(
        src / "degree_five_geometry.csv",
        "family count",
        [("plane_rational", a[-1]), ("rational_space", a[0][-1]), ("genus_two", g2)],
    )


if __name__ == "__main__":
    main()
