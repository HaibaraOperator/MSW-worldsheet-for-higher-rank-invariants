"""Conditional three-mark boundary at degree six on X5, see QUINTIC_SIX.md."""

import argparse
import sys
from collections import Counter
from itertools import product
from math import comb, floor
from pathlib import Path

from ambient import WEIGHTS, relative_points
from common import covers, key, lead, read, write
from incidence import evaluate, signatures
from read_shared import at, elliptic, folder, load

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "fixed_msw"))
from geometry import MODELS, P, lines, m, points, start, support


def projective(q):
    for i in range(3):
        for tail in product(range(q), repeat=2 - i):
            yield (0,) * i + (1,) + tail


def directions():
    """Test punctual conditions on split models. Evaluate counting polynomials at q=1 in the text."""
    for q in (3, 5, 7):
        for degenerate in (0, 1):
            # x f + y g = x z + a y^2. The direction of the line is (0,0,1).
            a = 1 - degenerate
            allowed = 0
            for x, y, z in projective(q):
                allowed += any(
                    (x * b + a * y) % q == 0 and (y * b - z) % q == 0 for b in range(q)
                )
            assert allowed == (1 + degenerate) * q
        # Length-two cyclic quotients on a critical ribbon over the coincident plane.
        for fx, fz in product([0, 1], repeat=2):
            for slope in range(1, q):
                count = 0
                for x, y, z in projective(q):
                    count += int(not x and not y)
                    if y or (fx * x + fz * z) % q:
                        continue
                    count += sum((x * v - slope * z) % q == 0 for v in range(q))
                assert count == 1 + (1 if fz else 0 if fx else q)


def geometry():
    k = 5
    e = MODELS[k][2]
    N = lines(k)
    z = m(k, 1) - 2
    assert (e, N, z) == (-200, 2875, 3)
    assert P(k, 6) == 5 and [d for d in range(1, 7) if 2 * P(k, d) >= d and d < 6] == [
        4,
        5,
    ]
    # The graph Gauss map is a plane quartic with three ordinary nodes.
    degree = 4
    nodes = comb(degree - 1, 2)
    dual = degree * (degree - 1) - 2 * nodes
    flex = 3 * degree * (degree - 2) - 6 * nodes
    bitangent = comb(dual - 1, 2) - flex
    parabolic = 3 * 5
    assert (dual, flex, bitangent, parabolic) == (6, 6, 4, 15)
    c = 2
    c2 = c + 2 * nodes
    E = 2 * (e - 2) + 2 * z
    # Smooth comparison for the family of hyperplanes through the graph tangent at p.
    # Integral of c_3(T(X x P^1)/(H+4h)) times H+4h.
    smooth = (
        degree * e
        + 2 * MODELS[k][1]
        - 2 * degree * MODELS[k][1]
        + 2 * k
        - 4 * k * degree
    )
    tangent = smooth - (2 - (degree + 1) - parabolic) + parabolic + 2 * nodes
    # Another computation uses the dual family of planes through the graph.
    residual = 28 * dual + 6 * 7 + 4 * 40 - parabolic
    common = 2 * 3 - flex - 2 * bitangent
    flex_value = -4 - 2
    second = degree * (e - 2) + 4 - (residual - common) - flex * flex_value
    assert second == tangent
    delta = 2 * 2
    delta2 = delta + 2 + 2 * nodes
    F1 = e + 2
    F2 = relative_points(2, WEIGHTS[0])
    assert F2 == relative_points(2, WEIGHTS[1])
    marked = tangent - 4 + delta2
    incident = F2 - marked + (delta2 - delta) // 2 - parabolic + 2 * (e - 2) + 4
    # Compute the same incidence by integrating Hilb^2 of the plane quintic.
    check = (
        F2
        + 2 * F1
        - marked
        + (6 * z - 5 * delta + delta2) // 2
        + delta
        - parabolic
        - 3 * z
    )
    assert check == incident
    p2 = points(e, 2)
    skew = p2 - 3 - incident
    cyclic = skew + N - 1 + 2 * (2 * F1 - delta)
    disjoint = skew + 2 * (e - 2) + 3
    # For a length-u scheme with a residual graph divisor of length a, I[u,a].
    I = {(0, a): (a + 1) * z for a in range(4)}
    G = E - 2 * z + c
    for a in range(3):
        I[1, a] = (a + 1) * G + a * (2 * z - c)
    I[2, 0] = (
        p2
        + 6
        + incident
        - 2 * E
        + tangent
        + (2 * z - 3 * c + c2) // 2
        - (2 * z - c)
        - 2 * c
        + parabolic
    )
    # Independent primitive two-mark integral, also used in factors.py.
    Q2 = I[2, 0] + I[1, 1] + I[0, 2]
    assert Q2 == p2 + 2 * e + 3 + F2
    I[2, 1] = 2 * I[2, 0] + 2 * (G + z) - (tangent - 2 * c + c2) + c - parabolic
    penalties = {i: sum(a * I[i - a, a] for a in range(1, i + 1)) for i in (1, 2, 3)}
    return {
        "lines": N,
        "tangent": tangent,
        "paired": marked,
        "residual_two": F2,
        "incident": incident,
        "skew": skew,
        "F02": I[2, 0],
        "I21": I[2, 1],
        "I12": I[1, 2],
        "I03": I[0, 3],
        "missed1": penalties[1],
        "missed2": penalties[2],
        "missed3": penalties[3],
        "cyclic": cyclic,
        "disjoint": disjoint,
        "quartic": comb(N - 1, 2),
    }


def run(src, dest):
    directions()
    a = geometry()
    N = a["lines"]
    h = {
        int(x["j"]): int(x["Omega"])
        for x in read(src / "X5_r1_j1000.csv")
        if x["d"] == "1"
    }
    regular = [-(4 - j) * h[1 + j] for j in range(4)]
    extra = [
        0,
        a["missed1"] + 1,
        a["missed2"] + MODELS[5][2],
        a["missed3"] + a["cyclic"] + a["disjoint"] + a["quartic"],
    ]
    b = [x - N * y for x, y in zip(regular, extra, strict=True)]
    old = {
        int(x["loss"]): int(x["B"])
        for x in read(src / "curve_constants.csv")
        if int(x["d"]) == 6
    }
    assert old == dict(enumerate(b[:3]))
    print("B6", b)
    write(dest / "six_graph.csv", list(a), [list(a.values())])
    write(
        dest / "six_factors.csv",
        "curve d loss regular per_line B",
        ([f"b_6_{i}", 6, i, regular[i], extra[i], b[i]] for i in range(4)),
    )
    B = elliptic(src, 10) | {"b_6_3": b[3]}
    _, rows = load(src)
    slots = {
        t["parameter"]: t for t in read(src / "polar.csv") if t["status"] == "free"
    }
    out = []
    for p, v in rows.items():
        active = {q for w, c in v for q in w}
        if "b_6_3" not in active or not active <= B.keys():
            continue
        t = slots[p]
        r, d, j = key(t)
        assert not list(covers(5, r, d, j)) and t["multicover"] == "0"
        val = at(v, B)
        other = [int(q[4:]) for q in active - {"b_6_3"}]
        if not other:
            assert d == 6 and j == floor(start(5, r, 6)) + 3
            sig = signatures(5, r, 6, 3)
            assert sig == (("full", 0, 6, 0, 0),)
            x = {(0, i): int(i == 0) for i in range(4)} | {
                (6, i): n for i, n in enumerate(b)
            }
            y, _ = evaluate(5, r, 6, 3, sig, x)
            assert y == val and support(5, r, 6) - 3 == int(t["chi"])
        else:
            assert "b_5_5" in active
        out.append([r, d, j, lead(5, r, d) + j, p, max(other, default=""), val])
    assert sum(x[5] == "" for x in out) == 5
    write(
        dest / "six_candidates.csv",
        "r d j q_power parameter degree_five_through_loss Omega",
        sorted(out),
    )
    print("X5", len(out), "candidates", sorted(Counter(x[0] for x in out).items()))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--dest", type=Path, required=True)
    run(folder("X5"), p.parse_args().dest)
