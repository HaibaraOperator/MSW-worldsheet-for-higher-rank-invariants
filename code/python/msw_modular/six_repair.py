"""Independent correction of the three-mark quintic calculation. See SIX_CONTACT.md."""

import argparse
from collections import Counter
from itertools import product
from pathlib import Path

from ambient import WEIGHTS
from common import read, write
from degree_six import geometry, projective
from restricted import folder


def punctual(q, fx, fz, slope):
    """Directions and initial quotient values, with the common affine lift removed."""
    count = 0
    for x, y, z in projective(q):
        # (U,V)=(0,1).
        count += int(x == y == 0)
        # (U,V)=(1,v).
        if y or (fx * x + fz * z) % q:
            continue
        count += sum((slope * z - x * v) % q == 0 for v in range(q))
    return count


def moving_derivative(q):
    """Normalize the prescribed target value to zero at z=0."""
    jets = Counter()
    for a, b, c, d in product(range(q), repeat=4):
        if not b and d == 1 and (a * d - b * c) % q:
            jets[a] += 1  # (az+b)/(cz+1) has derivative a here.
    assert jets == {i: q for i in range(1, q)}
    checks = 0
    for fx, fz in product(range(2), repeat=2):
        generic = 1 + (1 if fz else 0 if fx else q)
        shapes = [punctual(q, fx, fz, s) for s in range(q)]
        assert shapes == [generic + q * (not fz)] + [generic] * (q - 1)
        # The extra affine coordinate is the first derivative of one target value.
        for moving in range(q):
            total = sum(
                m * q * (shapes[(a - moving) % q] - generic) for a, m in jets.items()
            )
            assert total == (q**3 if moving and not fz else 0)
            checks += 1
    return checks


def line_test(q):
    """Brute force local lifts on F_q[t]/t^m, including nonreduced marks."""
    checks = 0
    for m in (1, 2, 3):
        ring = list(product(range(q), repeat=m))
        for a, b in [(1, x) for x in range(q)] + [(0, 1)]:
            # x=a*t, y=b*t. Enumerate the attainable pairs (f,g).
            possible = {
                (
                    (0,) + tuple(b * v % q for v in w[:-1]),
                    (0,) + tuple(-a * v % q for v in w[:-1]),
                )
                for w in ring
            }
            for f, g in product(ring, repeat=2):
                predicted = not (f[0] or g[0]) and all(
                    (a * u + b * v) % q == 0 for u, v in zip(f, g)
                )
                assert ((f, g) in possible) == predicted
                checks += 1
    return checks


def correction(src, out=None):
    from geometry import conics

    a = geometry()
    N = a["lines"]
    C = conics(WEIGHTS[0])
    assert C == conics(WEIGHTS[1])
    # Z=D.F-q on a line through p, D != R. For Z containing p, only S_p lifts.
    # Integrate the possible q away from p and then at p with multiplicity >= 2.
    p_on_f = 2 * 2
    tangent = 2
    parabolic = 3 * 5
    off = a["paired"] - 12
    repeated = p_on_f - tangent + parabolic
    remove = off + repeated
    collinear = a["cyclic"] - remove
    # Independent split by whether p lies on F and by the hyperplane.
    once = 2 * (-200 + 2) - p_on_f
    at = a["tangent"] - 4 + p_on_f
    incident = 2 * (once - at) + at + (tangent - parabolic)
    assert collinear == a["skew"] + (N - 1) + incident
    assert incident == 2 * once - remove
    # Tangent choices with the matching first jet, including parabolic points.
    jets = tangent
    signed = a["missed3"] + collinear + a["disjoint"] + a["quartic"] - 2 * C + jets
    h = next(
        int(t["Omega"])
        for t in read(src / "X5_r1_j1000.csv")
        if t["d"] == "1" and t["j"] == "4"
    )
    old = -h - N * (a["missed3"] + a["cyclic"] + a["disjoint"] + a["quartic"])
    new = -h - N * signed
    assert new == old + N * (2 * C + remove - jets)
    if out:
        checks = []
        for q in (2, 3, 5, 7, 11):
            checks.append((q, moving_derivative(q), line_test(q) if q <= 5 else ""))
        write(out / "dual_six_local.csv", "field_size jet_cases line_cases", checks)
        write(
            out / "dual_six_contacts.csv",
            "X degree loss lines conics off_point repeated_point delete second_collinear_count corrected_collinear matched_jets signed_per_line ordinary previous B difference",
            [
                (
                    "X5",
                    6,
                    3,
                    N,
                    C,
                    off,
                    repeated,
                    remove,
                    incident,
                    collinear,
                    jets,
                    signed,
                    -h,
                    old,
                    new,
                    new - old,
                )
            ],
        )
    return old, new


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dest", required=True, type=Path)
    args = parser.parse_args()
    args.dest.mkdir(exist_ok=True, parents=True)
    print("X5, degree 6, loss 3:", correction(folder("X5"), args.dest))
