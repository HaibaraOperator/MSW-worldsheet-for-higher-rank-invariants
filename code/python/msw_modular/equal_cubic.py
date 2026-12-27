"""Test coefficient-wise equality of the two rank-three families after specialization."""

import argparse
from collections import Counter
from fractions import Fraction

# isort: off
from common import read
from restricted import folder
from read_cubic_lifts import rows, substitute


def form(src, mode):
    result = Counter()
    for t in read(src / ("modular_form_r3_" + mode + ".csv")):
        assert t["r"] == "3"
        key = tuple(
            t[k] for k in ("role", "eta_denominator", "parameter", "ell", "E4", "E6")
        )
        result[key] += Fraction(t["coefficient"])
    return {k: v for k, v in result.items() if v}


def specialize(src, left, right):
    earlier = {t[2] for t in left}
    later = {t[2] for t in right}
    assert later <= earlier
    known = {
        t["parameter"]: int(t["Omega"])
        for t in read(src / "combined_gv_polar.csv")
        if t["r"] == "3" and t["parameter"] and t["Omega"]
    }
    known.update(
        {
            f"b_{t['degree']}_{t['loss']}": int(t["B"])
            for t in read(src / "dual_gv_curves.csv")
            if t["B"]
        }
    )
    assigned = {x: (known[x], "", 0) for x in sorted(earlier - later)}
    projected = Counter()
    for (role, pow_, x, *indices), c in left.items():
        if x in assigned:
            c *= assigned[x][0]
            x = "constant"
        projected[role, pow_, x, *indices] += c
    return {k: v for k, v in projected.items() if v}, assigned


def check(X, apply_gv=False):
    src = folder(X)
    left, right = (form(src, tag) for tag in ("combined", "combined_gv"))
    assigned = {}
    if apply_gv:
        left, assigned = specialize(src, left, right)
        print(X, "additional substitutions", {u: c[0] for u, c in assigned.items()})
    assert left == right, (X, "modular families differ")
    directions = {t[2] for t in left if t[2] not in ("constant", "")}
    assert all(u.startswith("u_") for u in directions)
    n = 0
    for a, b in zip(rows(X, "combined"), rows(X, "combined_gv"), strict=True):
        if assigned:
            a = substitute(a, assigned)
        assert a == b, (X, a["d"], a["j"])
        n += 1
    assert n == 1001 * {"X5": 8, "X6": 5, "X8": 4}[X]
    print(
        X,
        len(directions),
        "parameters,",
        len(left),
        "form terms and",
        n,
        "folded grades identical",
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("model", choices=("X5", "X6", "X8"))
    p.add_argument(
        "--specialize",
        action="store_true",
        help="First assign parameters that have become numerical in the GV branch",
    )
    args = p.parse_args()
    check(args.model, args.specialize)
