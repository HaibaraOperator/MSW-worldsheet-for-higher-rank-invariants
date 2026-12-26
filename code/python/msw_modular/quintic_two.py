"""Two marks on a quintic cubic. All inputs are fixed-polynomial. See QUINTIC_TWO.md."""

import argparse
from math import comb
from pathlib import Path

# isort: off
from common import F, charge, covers, integral, key, lead, read, write
from cubic_pair import profiles, weight, MODELS, lines, m, points
from marked_cubic import flag_polynomial
from projection import sections, reverse
from incidence import P
from minimal_surface import avoid_any
from neutral_frames import factors, ordinary
from restricted import folder


def hulls():
    audit = []
    for slack, B in sorted(profiles(5, 3, 0, 7)):
        D = reverse(B, 6)
        a, b = sections(B, 1), sections(D, 1)
        for (t, u), (s, v) in zip(B, reversed(D), strict=True):
            assert t == s and u + v == -6 * t and not (u >= -t and v >= -t)
        assert a + b - slack >= 4
        audit.append(
            (
                "X5",
                3,
                0,
                7,
                slack,
                " ".join(f"{p}/{r}" for r, p in B),
                a,
                b,
                a + b - slack,
            )
        )
    assert len(audit) == 23
    # A pure degree-five curve within two of P5 has a linear equation.
    # A neutral CM ideal on that hyperplane must then be the unit.
    assert P(5, 5) == 5 and avoid_any(5, 5, 0) < 3
    assert not list(profiles(5, 1, 0, 2))
    # A section of the dual twist on a full cubic cuts out a curve C.
    chi = m(5, 3) - 7 - 3 * 5
    n = 3 * 5
    top = chi - (m(5, 2) + m(5, 1)) + 2 * n
    rem = 4 * 5 - n
    assert (chi, top, rem, top - 2 * (n - rem)) == (13, 23, 5, 3)
    # Possible subcurves of the common linear pencil, and the last exclusion.
    assert [(b, 3 * b - 2 * P(5, b)) for b in range(6) if 3 * b - 2 * P(5, b) <= 7] == [
        (0, 0),
        (1, 5),
        (5, 5),
    ]
    assert chi - 2 == 11 and m(5, 2) - comb(4, 2) == 9
    assert 9 + (3 - 2) < chi - 2
    return audit


def run(out):
    k = 5
    src = folder("X5")
    if out is None:
        out = src
    audit = hulls()
    write(
        out / "frame_profiles.csv",
        "X r d j slack slopes first_twist dual_twist total_lower",
        audit,
    )
    x = 3, 0, 7
    V = m(k, 3)
    e = MODELS[k][2]
    N = lines(k)
    assert charge(k, *x)[-1] == V - 7 == 28 and not list(covers(k, *x))
    weights = {
        kind: integral(weight(kind, arrows=5))
        for kind in ("single", "pair", "jet", "split")
    }
    assert weights["single"] == int(flag_polynomial(5)(1)) == 1204
    assert [weight(t) for t in ["single", "pair", "jet", "split"]] == [
        253,
        420,
        160,
        130,
    ]
    parts = [
        ("point_ideals", V - 7, points(e, 7)),
        ("ordered_lines", V - 7 - 3, N * N * (points(e, 2) + 4 * e + 10)),
        ("two_points", weights["pair"], e * (e - 1) // 2),
        ("jet", weights["jet"], 3 * e),
        ("split", weights["split"], e),
    ]
    # Check the ordinary and line terms with the two-ideal expansion.
    pairs = [("full", b, b, 3 * b - 2 * P(5, b), 0) for b in (0, 1)]
    assert sum(a * c for _, a, c in parts[:2]) == ordinary(
        k, 3, 7, pairs, factors(k, src)
    )
    # The same first-order expression must recover the earlier mark.
    prior = {key(t): t for t in read(src / "dual_polar.csv")}
    assert (V - 6) * points(e, 6) + (V - 9) * N**2 * (e + 4) + e * weights[
        "single"
    ] == int(prior[3, 0, 6]["Omega"])
    val = sum(a * c for _, a, c in parts)
    assert prior[x]["status"] == "input" and prior[x]["parameter"] == "u_0_7"
    assert F(prior[x]["q_power"]) == lead(k, 3, 0) + 7
    write(
        out / "frame_pieces.csv",
        "X r d j term factor euler signed_contribution",
        [("X5", *x, t, a, b, a * b) for t, a, b in parts],
    )
    write(
        out / "frame.csv",
        "X r d j q_power loss parameter constant curve multiplier Omega",
        [("X5", *x, lead(k, 3, 0) + 7, 7, prior[x]["parameter"], val, "", 0, val)],
    )
    print("X5", weights, "Omega", val)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--dest", type=Path)
    run(p.parse_args().dest)
