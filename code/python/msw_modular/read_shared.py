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


def degree_five(path, r):
    active = {z for z, p, w in load(path, r)[0]}
    return {
        f"b_5_{row['loss']}": int(row["B"])
        for row in read(Path(path) / "degree_five.csv")
        if row["B"] and f"b_5_{row['loss']}" in active
    }


def elliptic(path, r):
    fixed = degree_five(path, r)
    if r >= 5:
        [x] = read(Path(path) / "elliptic_geometry.csv")
        fixed[x["curve"]] = int(x["B"])
    return fixed


def six(path, r):
    if r < 6:
        return {}
    [row] = [t for t in read(Path(path) / "six_factors.csv") if t["loss"] == "3"]
    return {row["curve"]: int(row["B"])}


def ten(path, r):
    if r < 7:
        return {}
    [t] = read(Path(path) / "ten_factors.csv")
    return {t["curve"]: int(t["B"])}


def nine(path, r):
    if r < 7:
        return {}
    [t] = read(Path(path) / "nine_factors.csv")
    return {t["curve"]: int(t["B"])}


def scroll(path, r):
    return {
        t["curve"]: int(t["B"])
        for t in read(Path(path) / "scroll.csv")
        if int(t["r"]) <= r
    }


def octic_four(path, r, prefix="curve"):
    active = {z for z, a, d in load(path, r, prefix)[0]}
    return {
        t["curve"]: int(t["B"])
        for t in read(Path(path) / "octic_four.csv")
        if t["curve"] in active
    }


def octic_three(path, r, prefix="curve", max_loss=12):
    active = {z for z, a, d in load(path, r, prefix)[0]}
    return {
        t["curve"]: int(t["B"])
        for t in read(Path(path) / "octic_three.csv")
        if t["curve"] in active and int(t["loss"]) <= max_loss
    }


def apply(
    path, values, r=10, source="b", require_integral=True, prefix="curve", implied=None
):
    if r < 1 or r > 10 or source not in ("b", "u"):
        raise ValueError((r, source))
    pivots, rows = load(path, r, prefix)
    implied = {} if implied is None else implied
    if not set(implied) <= {q for q, p, w in pivots}:
        raise ValueError("Unexpected implied inputs")
    variables = {p[0 if source == "b" else 1] for p in pivots if p[0] not in implied}
    if set(values) != variables:
        raise ValueError(
            f"Missing {sorted(variables - set(values))}, unexpected {sorted(set(values) - variables)}"
        )
    if require_integral and any(Fraction(z).denominator != 1 for z in values.values()):
        raise ValueError("Nonintegral input")
    if source == "u":
        B = dict(implied)
        for z, u, diagonal in pivots:
            if z in implied:
                continue
            n = values[u] - at(rows[u], B, z)
            x = Fraction(n, diagonal)
            if require_integral and x.denominator != 1:
                raise ValueError(
                    f"{u} inconsistent with integral {z}. Residual is {n}, required divisor is {abs(diagonal)}"
                )
            B[z] = int(x) if x.denominator == 1 else x
    else:
        B = dict(values) | implied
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
    p.add_argument(
        "--degree-five",
        action="store_true",
        help="Impose the extra degree-five geometry on X5",
    )
    p.add_argument(
        "--scroll",
        action="store_true",
        help="Include the conditional degree-15 calculation on X5",
    )
    p.add_argument(
        "--elliptic",
        action="store_true",
        help="Include --degree-five and the reduced genus-one plane calculation on X5",
    )
    p.add_argument(
        "--ten",
        action="store_true",
        help="Impose the optional degree-ten calculation on X5",
    )
    p.add_argument(
        "--nine",
        action="store_true",
        help="Impose the conditional degree-nine calculation on X5",
    )
    p.add_argument(
        "--octic-three",
        nargs="?",
        type=int,
        choices=range(3, 13),
        const=12,
        help="Use the X8 degree-three pencil model, optionally through a chosen loss",
    )
    p.add_argument(
        "--six", action="store_true", help="Include the degree-six, loss-three X5 model"
    )
    p.add_argument(
        "--octic-four",
        action="store_true",
        help="Include the X8 degree-four conic calculation at loss three",
    )
    a = p.parse_args()
    if a.octic_four and a.model != "X8":
        p.error("--octic-four applies only to X8")
    if a.six and a.model != "X5":
        p.error("--six applies only to X5")
    if a.octic_three and a.model != "X8":
        p.error("--octic-three applies only to X8")
    if a.ten and a.model != "X5":
        p.error("--ten applies only to X5")
    if a.nine and a.model != "X5":
        p.error("--nine applies only to X5")
    if a.elliptic and a.model != "X5":
        p.error("--elliptic applies only to X5")
    if a.scroll and a.model != "X5":
        p.error("--scroll applies only to X5")
    if a.degree_five and a.model != "X5":
        p.error("--degree-five applies only to X5")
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
        (
            elliptic(folder(a.model), a.through)
            if a.elliptic
            else degree_five(folder(a.model), a.through)
            if a.degree_five
            else {}
        )
        | (scroll(folder(a.model), a.through) if a.scroll else {})
        | (ten(folder(a.model), a.through) if a.ten else {})
        | (nine(folder(a.model), a.through) if a.nine else {})
        | (six(folder(a.model), a.through) if a.six else {})
        | (
            octic_four(folder(a.model), a.through, "bmt" if a.bmt else "curve")
            if a.octic_four
            else {}
        )
        | (
            octic_three(
                folder(a.model), a.through, "bmt" if a.bmt else "curve", a.octic_three
            )
            if a.octic_three
            else {}
        ),
    )
    write(a.output, "parameter value", list(U.items()))
    print(
        a.model,
        len(x),
        "inputs",
        len(U),
        "substitutions. Results depend on the supplied assignment.",
    )
