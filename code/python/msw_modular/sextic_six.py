"""Conditional degree-six flags and the rank-three degree-three pencil on X6.

Read SEXTIC_SIX.md for the geometric hypotheses. Uses the fixed MSW input,
the rank-one series, and Euler integrals. The two predictions are separable.
"""

import argparse
from itertools import product
from math import comb, floor
from pathlib import Path

from common import F, covers, key, lead, read, write
from lift import admitted, folder, lift, schema

# isort: off
from coefficients import planar, prim
from geometry import MODELS, P, lines, m, points, support, start, sign
from projection import projection_test, profiles
from bounds import tail, primitive_bound
from rank_zero import single
from incidence import evaluate


def from_flags():
    k = 3
    e = MODELS[k][2]
    N = lines(k)
    p2 = points(e, 2)

    # Profiles of a spanning CM curve at cost four.
    def bound(d):
        return d * (d - 3) // 2

    top = []
    for p, q, h in product(range(7), repeat=3):
        if not (p >= q >= h and p + q + h == 6):
            continue
        u = bound(p) + bound(q) + bound(h) + 2 * q + 4 * h
        if p >= 3:
            u -= p - 2
            if p == q:
                u -= p - 2
        top.append((p, q, h, u))
    assert sorted(v[:3] for v in top if v[3] >= P(k, 6) - 4) == [
        (2, 2, 2),
        (3, 2, 1),
        (6, 0, 0),
    ]
    assert 2 * 6 - m(k, 2) + tail(k, 6, 3, 5) == 4
    assert [P(k, i) + P(k, 3 - i) for i in (1, 2)] == [-1, -1]
    assert P(k, 5) == 5 and P(k, 6) == 9
    assert P(k, 1) + 1 + P(k, 5) == 5

    # Each missed length-four evaluation determines a pencil and a canonical section.
    # Count the two-point residual and restore the sections containing a graph.
    fibre2 = e
    stated_pairs = p2 - fibre2 + 3 * fibre2
    paired = 2 * stated_pairs + (5 - 3) * N
    unit = -2 * paired
    # If the functional factors through the fibre it comes from a length-three
    # miss followed by one extra point.
    imprimitive = 4 * e + (3 - 1) * e
    perfect = paired - imprimitive
    assert perfect == 2 * (p2 - e + N)
    # Split lines, with the zero pushouts already removed.
    width = m(k, 2) - m(k, 1) - 3 - 1
    assert width == 3
    assert m(k, 2) - m(k, 1) - 3 == 4
    plane_choices = m(k, 1) - 2
    different = -plane_choices * width * N * (N - 1)
    coincident = -plane_choices * (width + 3 - 5) * N
    assert coincident == -2 * N
    # A marked skew pullback, and the opposite sign at the previous loss.
    skew = -3 * e
    missed3 = -3 * 4
    skew3 = -comb(6, 2) + 4 * 3
    delta3 = missed3 + skew3
    delta4 = unit + skew + different + coincident
    integral = delta4 + e * delta3
    # Reassemble by grouping the old marked pencils and the first perfect defects.
    assert integral == -3 * comb(5, 2) * e - 2 * perfect + different + coincident
    assert integral == -30 * e - 4 * (p2 - e) - 6 * N * N
    b = planar(k, 6, 4)
    assert b[4] == 3 * prim(k)[0][4]
    terms = [
        ("primitive", b[4]),
        ("unit_misses", unit),
        ("marked_skew", skew),
        ("distinct_lines", different),
        ("same_line", coincident),
    ]
    b[3] += delta3
    b[4] += delta4
    assert sum(x for z, x in terms) == b[-1]
    print("X6 degree six", b, "marked difference", integral, flush=True)
    return b, terms, integral


def pencil(src, b, integral):
    k = r = d = 3
    j0 = floor(start(k, r, d))
    assert j0 == 2 and len(profiles(k, r, d, start(k, r, d) + 4)) == 2
    assert not projection_test(k, r, d, 4, either=True)
    assert all(2 * P(k, t) < 3 * t for t in range(1, 6))
    assert 2 * (P(k, 6) - 3) < 3 * 6
    # In the complementary presentation the degree-two support can gain at most one.
    assert 2 * (F(k, 2) - F(d, r)) == 1
    assert support(k, r, 6) - 4 == m(k, 2) - 2 + P(k, 1) + primitive_bound(k, -1)
    assert m(k, 2) - 1 > F(2 * 14, 3) and m(k, 2) - m(k, 1) - 3 < F(14, 3)
    A = {
        int(t["loss"]): int(t["B"])
        for t in read(src / "bmt_constants.csv")
        if t["d"] == "3"
    }
    chosen = {
        key(t): t for t in read(src / "restricted_polar.csv") if key(t)[:2] == (r, d)
    }
    base = planar(k, 6, 4)
    e = MODELS[k][2]
    for i in range(5):
        V = support(k, r, 3)
        W = support(k, r, 6)
        low = sign(V - 1) * (V - i) * sum(A[t] * points(e, i - t) for t in range(i + 1))
        high = (
            sign(W - 1)
            * (W - i)
            * sum((b[t] - base[t]) * points(e, i - t) for t in range(i + 1))
        )
        z = chosen[r, d, j0 + i]
        if i < 4:
            assert low + high == F(z["bar_Omega"])
        else:
            assert not list(covers(k, r, d, j0 + i))
            assert high == 11 * integral
            assert z["status"] == "input" and z["parameter"] == "u_3_6"
            assert F(z["q_power"]) == F(-21, 8)
            print(
                "rank three low",
                low,
                "extra",
                high,
                "candidate",
                low + high,
                flush=True,
            )
            return low, high
    raise AssertionError()


def affected(src, b):
    seeds = {
        int(t["loss"]): int(t["B"])
        for t in read(src / "bmt_seeds.csv")
        if t["d"] == "6"
    }
    assert [seeds[i] for i in range(4)] == b[:4]
    rows = []
    for r in range(6, 11):
        d = 6
        j = floor(start(3, r, d)) + 4
        value = evaluate(
            3,
            r,
            d,
            4,
            (("full", 0, d, 0, 0),),
            {
                (d0, i): (x if d0 else int(i == 0))
                for i, x in enumerate(b)
                for d0 in [0, d]
            },
        )[0]
        u = f"u_{r}_6_{j}"
        assert not list(covers(3, r, d, j))
        branch = "lift" if r <= 7 else "restricted"
        if r >= 8:
            assert single(3, r, d, 4, F(0)) == (("full", 0, d, 0, 0),)
        else:
            assert admitted(3, r, d, 4) == (("full", 0, d, 0, 0),)
        partial = 0
        for t in read(src / f"{branch}_terms.csv"):
            if t["parameter"] != u:
                continue
            c = int(t["coefficient"])
            for z in ("curve", "left", "right"):
                if t.get(z):
                    assert t[z] == "b_6_4"
                    c *= b[4]
            partial += c
        assert partial == value
        rows.append((r, d, j, u, branch, value))
    return rows


def form_vars(src):
    return [
        t["coordinate"]
        for t in read(src / "restricted_coordinates.csv")
        if t["r"] == "3" and t["coordinate"] != "u_3_6"
    ]


def specialize(src, out, c):
    known = read(src / "cubic_two.csv")[0]
    sub = {known["parameter"]: int(known["Omega"]), "u_3_6": c}
    form = read(src / "modular_form_X6.csv")
    combined = {}
    for t in form:
        if t["r"] != "3":
            continue
        p = t["parameter"]
        u = tuple(
            ("constant" if a == "parameter" and p in sub else t[a])
            for a in t
            if a != "coefficient"
        )
        combined[u] = combined.get(u, F(0)) + F(t["coefficient"]) * sub.get(p, 1)
    assert {u[4] for u in combined} == set(form_vars(src)) | {"", "constant"}
    write(
        out / "modular_form_r3_sextic_six.csv",
        list(form[0]),
        ((*u, w) for u, w in combined.items() if w),
    )
    inp = read(src / "X6_r3_j100.csv") + read(src / "X6_r3_extended.csv")
    cubic = {key(v): v for v in read(src / "X6_r3_cubic_two.csv")}
    result = []
    for t in sorted(inp, key=key):
        w = sum(int(t[a]) * n for a, n in sub.items())
        z = {
            a: (F(x) + w if a in ("bar_Omega_constant", "Omega_constant") else x)
            for a, x in t.items()
            if a not in sub
        }
        if key(t) in cubic:
            p = cubic[key(t)]
            assert z["Omega_constant"] == F(p["Omega_constant"]) + int(p["u_3_6"]) * c
        assert z["bar_Omega_constant"] == z["Omega_constant"] + F(z["multicover"])
        assert z["Omega_constant"].denominator == 1
        if key(t) == (3, 3, 6):
            assert z["Omega_constant"] == c and not any(
                int(x) for a, x in z.items() if a.startswith("u_")
            )
        result.append(z)
    assert len(result) == 1005 and sum(a.startswith("u_") for a in result[0]) == 13
    write(out / "X6_r3_sextic_six.csv", list(result[0]), (r.values() for r in result))


def inputs(src, r=10):
    return {z: u for z, u in schema(src, r).items() if z not in ("u_3_6", "b_6_4")}


def apply(src, values, r=10):
    if values.keys() != inputs(src, r).keys():
        raise ValueError("Wrong coordinate list")
    new = dict(values)
    if r >= 3:
        z = read(src / "sextic_six.csv")[0]
        new["u_3_6"] = int(z["Omega"])
        if r >= 6:
            new["b_6_4"] = int(z["B6_4"])
    return lift(src, new, r)


def run(src, out):
    b, terms, integral = from_flags()
    low, high = pencil(src, b, integral)
    rows = [(3, 3, 6, "u_3_6", "two_orientations", low + high), *affected(src, b)]
    write(
        out / "sextic_six.csv",
        "X r d j q_power parameter method B6_4 bar_Omega multicover Omega",
        (
            ("X6", r, d, j, lead(3, r, d) + j, z, g, b[-1], v, 0, v)
            for r, d, j, z, g, v in rows
        ),
    )
    terms.extend([("low", low), ("complement", high)])
    write(
        out / "sextic_six_pieces.csv",
        "target contribution value",
        (("B6_4" if i < 5 else "u_3_6", z, n) for i, (z, n) in enumerate(terms)),
    )
    specialize(src, out, low + high)
    for n in [1, 2]:
        u = lift(
            src,
            {
                z: (
                    {"b_6_4": b[-1], "u_3_6": low + high}.get(
                        z, (n * j + 7 * j * j) % 137 - 70
                    )
                )
                for j, z in enumerate(sorted(schema(src)))
            },
        )
        for r, d, j, z, g, v in rows:
            assert u[z] == v
    print(
        len(rows),
        "new candidates",
        len(inputs(src)),
        "remaining coordinates",
        flush=True,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--dest", type=Path, required=True)
    a = p.parse_args()
    a.dest.mkdir(exist_ok=True, parents=True)
    run(folder("X6"), a.dest)
