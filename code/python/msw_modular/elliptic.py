"""A conditional, geometric evaluation of the last degree-five factor on X5.

Uses Zinger's reduced genus-one theorem for a main-component Euler integral.
See ELLIPTIC.md for the additional plane and multiple-cover hypotheses.
"""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import factorial, prod

from flint import ctx
from flint import fmpq as Q
from flint import fmpq_series as S

from ambient import whole
from common import ROOT, covers, integral, lead, read, write
from incidence import evaluate, signatures
from quintic_five import GRIDS, checks
from read_shared import at, degree_five, load


def genus_one(top=5):
    # Hypergeometric series of the main-component Euler class, through w^3.
    save = ctx.cap
    ctx.cap = top + 2
    x = S([0, 1])
    A = [[] for _ in range(4)]
    for d in range(top + 2):
        scale = factorial(5 * d) // (factorial(d) ** 5)
        v = [
            sum((Q(5**j, n**j) for n in range(1, 5 * d + 1)), Q(0))
            - sum((Q(5, n**j) for n in range(1, d + 1)), Q(0))
            for j in (1, 2, 3)
        ]
        a, b, c = v
        for u, z in zip(A, (1, a, (a * a - b) / 2, (a**3 - 3 * a * b + 2 * c) / 6)):
            u.append(scale * z)
    I, U, V, W = map(S, A)
    t = U / I
    q = (x * t.exp()).reversion()
    value = (
        Q(25, 12) * t
        - Q(31, 3) * I.log()
        - Q(1, 12) * (1 - 3125 * x).log()
        - Q(1, 2) * (1 + x * t.derivative()).log()
        + Q(5, 24) * (W / I - t * V / I + t**3 / 3)
    )
    result = value(q)
    assert result.prec >= top + 1
    ctx.cap = save
    return result


def plucker(n, weights):
    from pencil_marks import charts, chern, plane_weights

    total = F()
    for base in combinations(weights, 3):
        T0 = [a - v for a in base for v in weights if v not in base]
        for choice in charts(n, 3):
            T = T0[:]
            E = [sum(base)]
            for a, q in zip(base, choice):
                mon, local = plane_weights(*(v - a for v in base if v != a), q)
                T += local
                E.extend(5 * a + u for u in mon)
            total += F(prod(E) * chern(T, E, len(T) - len(E)), prod(T))
    return whole(total)


def rational(z):
    return F(int(z.p), int(z.q))


def local(m):
    # Isolated rational support on the main component.
    return F(m * m - 1, 12 * m**3)


def excess(root):
    # The slice has dimension five. The two torus choices use different
    # linearizations of the base and the Pluecker equation.
    a, b = ([plucker(n, w) for n in range(12)] for w in GRIDS)
    assert a == b and a[11] == 0 and a[:11] == a[10::-1]
    write(root / "elliptic_slice.csv", "length Euler", enumerate(a))
    counts = {t["family"]: int(t["count"]) for t in read(root / "integrals.csv")}
    X = {t["family"]: int(t["count"]) for t in read(root / "degree_five_geometry.csv")}
    from ambient import relative_points

    N, C = counts["line"], counts["conic"]
    Q4 = sum(relative_points(i, GRIDS[0]) for i in range(5))
    D = relative_points(1, GRIDS[1][:4]) + 8
    s = sum(a) - N * D
    lam = F(6 * X["plane_rational"], 12)
    boundary = 4 * Q4 * N + 12 * C
    K = 5 * s
    B = 5 * lam + boundary

    def v(n):
        return F(n * n, 2) * K - F(n, 2) * B + lam

    excess = integral(v(5) - 2 * v(1) - 35 * s)
    assert 2 * excess == 45 * s - 17 * lam - 3 * boundary
    main = genus_one(5)
    # Compute five degrees again after extending the hypergeometric expansion.
    deep = genus_one(7)
    assert all(main[i] == deep[i] for i in range(6))
    rows = []
    residual = []
    for d in range(1, 6):
        line = N * local(d)
        conic = C * local(d // 2) if not d % 2 else 0
        # Display separately the plane contribution at degrees 3,4,5.
        plane = {3: C, 4: Q4 * N, 5: excess}.get(d, 0)
        E = integral(rational(main[d]) - line - conic - plane)
        residual.append(E)
        rows.append((d, rational(main[d]), line, conic, plane, E))
    assert residual[:4] == [0, 0, 0, counts["elliptic_quartic"]]
    E = residual[4]
    assert E > 0
    write(
        root / "elliptic_integrals.csv",
        "degree reduced_integral line_excess conic_excess plane nonplane",
        rows,
    )
    [missing] = [z for z in read(root / "degree_five.csv") if not z["B"]]
    assert missing["loss"] == "5" and missing["elliptic_multiplier"] == "-1"
    prior = sum(
        int(missing[t]) for t in ("planes", "quartic_and_line", "genus_two", "isolated")
    )
    value = prior - E
    write(
        root / "elliptic_geometry.csv",
        "slice_sum split_slice pluecker lambda rational_tail_degree V1 V5 plane_excess nonplane other_terms curve B",
        [
            (
                sum(a),
                N * D,
                s,
                lam,
                boundary,
                v(1),
                v(5),
                excess,
                E,
                prior,
                "b_5_5",
                value,
            )
        ],
    )
    print("slice", a, flush=True)
    print("incidence", s, lam, boundary, excess, flush=True)
    print("integrals", rows, flush=True)
    return value


def main():
    root = ROOT / "basis" / "X5"
    v = excess(root)
    fix = degree_five(root, 10) | {"b_5_5": v}
    assert set(fix) == {f"b_5_{i}" for i in range(5, 48)}
    B = {
        (int(t["d"]), int(t["loss"])): int(t["B"])
        for t in read(root / "curve_constants.csv")
    }
    assert not any(d == 5 and i >= 5 for d, i in B)
    B.update({(5, int(z.split("_")[2])): w for z, w in fix.items()})
    known = {
        t["parameter"]: t for t in read(root / "polar.csv") if t["status"] == "free"
    }
    pivots, table = load(root)
    assert len(pivots) == 235
    all_terms = []
    data = []
    by = Counter()
    for t in read(root / "curve_substitutions.csv"):
        p = t["parameter"]
        y = table[p]
        names = {u for row, c in y for u in row if c}
        if names - set(fix):
            continue
        assert "b_5_5" in names
        a = at(y, fix)
        r, d, j, i = (int(t[k]) for k in ("r", "d", "j", "loss"))
        v = lead(5, r, d) + j
        assert v == F(t["q_power"]) == F(known[p]["q_power"]) and v < 0
        assert not list(covers(5, r, d, j))
        entries = signatures(5, r, d, i)
        assert entries
        b, g = evaluate(5, r, d, i, entries, B)
        assert a == b == sum(x[-1] for x in g)
        # Check the same formula off the physical assignment. This also
        # reveals any dependence on unidentified curve factors.
        for x in [-19, 0, 61]:
            c, _ = evaluate(5, r, d, i, entries, B | {(5, 5): x})
            assert c == at(y, fix | {"b_5_5": x})
        by[r] += 1
        data.append(("X5", r, d, j, i, v, p, b, 0, b, "EG"))
        all_terms.extend([r, d, j, *z] for z in g)
    s = checks(root, fix)
    assert len({u[6] for u in data}) == len(data) == sum(by.values())
    write(
        root / "elliptic_candidates.csv",
        "X r d j loss q_power parameter bar_Omega multicover Omega flag",
        data,
    )
    write(
        root / "elliptic_pieces.csv",
        "r d j x y first_loss remaining width contribution",
        all_terms,
    )
    write(
        root / "elliptic_counts.csv",
        "r free shared_eliminated degree_five_eliminated remaining numerical",
        [(*row, by[row[0]]) for row in s],
    )
    print(
        "factor",
        fix["b_5_5"],
        "new",
        len(data),
        "terms",
        len(all_terms),
        "by rank",
        by,
        flush=True,
    )


if __name__ == "__main__":
    main()
