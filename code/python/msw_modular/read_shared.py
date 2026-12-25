"""Evaluate the optional cross-rank system from a model's CSV files.

Only the Python standard library is needed. Supply all of either the b or the
pivot u coordinates through a chosen rank. No coordinate has a default value.
"""

import argparse
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

from common import read, write


def load(path, r=10, prefix="curve"):
    root = Path(path)
    pivots = [
        (t["curve"], t["parameter"], int(t["diagonal"]))
        for t in read(root / f"{prefix}_coordinates.csv")
        if int(t["r"]) <= r
    ]
    rows = defaultdict(list)
    for t in read(root / f"{prefix}_terms.csv"):
        if int(t["r"]) <= r:
            rows[t["parameter"]].append(
                (tuple(t[z] for z in ["left", "right"] if t[z]), int(t["coefficient"]))
            )
    return pivots, dict(rows)


def at(row, values, skip=None):
    s = 0
    for q, c in row:
        if q == (skip,):
            continue
        for z in q:
            c *= values[z]
        s += c
    return s


def apply(path, values, r=10, source="b", require_integral=True, prefix="curve"):
    if r < 1 or r > 10 or source not in ("b", "u"):
        raise ValueError((r, source))
    pivots, rows = load(path, r, prefix)
    variables = {p[0 if source == "b" else 1] for p in pivots}
    if set(values) != variables:
        raise ValueError(
            f"Missing {sorted(variables - set(values))}, unexpected {sorted(set(values) - variables)}"
        )
    if require_integral and any(Fraction(z).denominator != 1 for z in values.values()):
        raise ValueError("Nonintegral input")
    if source == "u":
        B = {}
        for z, u, diagonal in pivots:
            n = values[u] - at(rows[u], B, z)
            x = Fraction(n, diagonal)
            if require_integral and x.denominator != 1:
                raise ValueError(
                    f"{u} inconsistent with integral {z}. Residual is {n}, required divisor is {abs(diagonal)}"
                )
            B[z] = int(x) if x.denominator == 1 else x
    else:
        B = dict(values)
    out = {p: at(q, B) for p, q in rows.items()}
    if source == "u" and not all(out[p] == v for p, v in values.items()):
        raise ArithmeticError("A pivot did not reconstruct")
    return B, out


def folder(model):
    root = Path(__file__).resolve().parent
    p = root / "basis" / model
    if (p / "curve_substitutions.csv").exists():
        return p
    return root.parents[2] / "data" / model / "modular"


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("model", choices=["X5", "X6", "X8"])
    p.add_argument("--through", type=int, choices=range(1, 11), default=10)
    p.add_argument("--input", required=True, help="CSV with parameter,value columns")
    p.add_argument("--output", required=True)
    p.add_argument("--source", choices=["b", "u"], default="b")
    p.add_argument("--rational", action="store_true")
    p.add_argument(
        "--bmt",
        action="store_true",
        help="Use the stronger conditional rank-zero test for X6 or X8",
    )
    a = p.parse_args()
    if a.bmt and a.model == "X5":
        p.error("Use the default tables for X5")
    rows = read(a.input)
    x = {t["parameter"]: Fraction(t["value"]) for t in rows}
    if len(rows) != len(x):
        raise ValueError("Duplicate input")
    B, U = apply(
        folder(a.model),
        x,
        a.through,
        a.source,
        not a.rational,
        "bmt" if a.bmt else "curve",
    )
    write(a.output, "parameter value", list(U.items()))
    print(
        a.model,
        len(B),
        "inputs",
        len(U),
        "substitutions. Results depend on the supplied assignment.",
    )
