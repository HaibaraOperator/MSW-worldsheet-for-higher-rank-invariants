"""Test coefficient-wise equality of the two rank-three families after specialization."""

import argparse
from collections import Counter
from fractions import Fraction

# isort: off
from common import read
from restricted import folder
from read_cubic_lifts import rows


def form(src, mode):
    result = Counter()
    for t in read(src / ("modular_form_r3_" + mode + ".csv")):
        assert t["r"] == "3"
        key = tuple(
            t[k] for k in ("role", "eta_denominator", "parameter", "ell", "E4", "E6")
        )
        result[key] += Fraction(t["coefficient"])
    return {k: v for k, v in result.items() if v}


def check(X):
    src = folder(X)
    left, right = (form(src, tag) for tag in ("combined", "combined_gv"))
    assert left == right, (X, "modular families differ")
    directions = {t[2] for t in left if t[2] not in ("constant", "")}
    assert all(u.startswith("u_") for u in directions)
    n = 0
    for a, b in zip(rows(X, "combined"), rows(X, "combined_gv"), strict=True):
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
    check(p.parse_args().model)
