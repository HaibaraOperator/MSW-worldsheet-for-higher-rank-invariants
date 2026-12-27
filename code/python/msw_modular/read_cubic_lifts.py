"""Specialize the exact affine rank-three family. Read CUBIC_LIFTS.md before use."""

import argparse
import csv
import sys
from collections import defaultdict
from contextlib import nullcontext
from fractions import Fraction
from pathlib import Path

from common import covers, key, lead, name, read, write
from read_thousand import specialization, stream
from restricted import folder


def choices(model):
    return {
        "X5": (
            "fixed",
            "fibre",
            "gv",
            "dual",
            "frame",
            "extended",
            "extended_gv",
            "point",
            "point_gv",
            "alternating",
            "alternating_gv",
            "two_curve",
            "two_curve_gv",
            "two_points",
            "two_points_gv",
            "third_equal",
            "third_equal_gv",
        ),
        "X6": ("fixed", "gv", "dual", "frame", "frame_gv", "extended", "extended_gv"),
        "X8": (
            "fixed",
            "dual",
            "frame",
            "frame_gv",
            "extended",
            "extended_gv",
            "graph_mark",
            "graph_mark_gv",
            "quotients",
            "quotients_gv",
            "middle",
            "middle_gv",
        ),
    }[model] + ("combined", "combined_gv")


def combined_rules(src, mode):
    """Pull back the rank-three affine system to the current combined coordinates."""
    from read_dual import coordinates, pieces

    free = coordinates(src, 3, mode)
    rows = {}
    for t in read(src / f"{mode}_polar.csv"):
        if t["r"] == "3" and t["parameter"] and t["parameter"] not in free:
            assert t["status"] in ("numeric", "polynomial")
            rows[key(t)] = t
    terms = defaultdict(dict)
    for t in pieces(src, 3, mode):
        u = key(t)
        if u not in rows:
            continue
        assert rows[u]["status"] == "polynomial"
        variables = [x for x in (t["left"], t["right"]) if x]
        assert len(variables) <= 1
        a = variables[0] if variables else ""
        assert not a or a in free
        assert a not in terms[u]
        terms[u][a] = int(t["coefficient"])
    result = {}
    for u, t in rows.items():
        if t["status"] == "numeric":
            result[t["parameter"]] = (int(t["Omega"]), "", 0)
            continue
        vals = terms[u]
        result[t["parameter"]] = (
            vals.get("", 0),
            *(entry for a in sorted(vals) if a for entry in (a, vals[a])),
        )
    return result


def replacements(src, model, mode):
    if mode not in choices(model):
        raise ValueError((model, mode))
    if mode in ("combined", "combined_gv"):
        return combined_rules(src, mode)
    replace = {a: (b, "", 0) for a, b in specialization(src).items()}
    frames = {
        "two_curve": ("alternating", "two_curve_frames"),
        "two_points": ("two_curve", "two_points"),
        "third_equal": ("two_points", "third_equal"),
        "graph_mark": ("extended", "graph_mark"),
        "quotients": ("graph_mark", "octic_quotients"),
        "middle": ("quotients", "octic_middle"),
    }
    choice = mode.removesuffix("_gv")
    if choice in frames:
        suffix = mode[len(choice) :]
        previous, file = frames[choice]
        replace = replacements(src, model, previous + suffix)
        (t,) = read(
            src / (f"{file}.csv" if choice == "middle" else f"{file}{suffix}.csv")
        )
        assert t["parameter"] not in replace
        replace[t["parameter"]] = (
            int(t["constant"]),
            t["curve"],
            int(t["multiplier"]),
            t["curve_2"],
            int(t["multiplier_2"]),
        )
    elif mode in ("alternating", "alternating_gv"):
        suffix = mode[len("alternating") :]
        replace = replacements(src, model, "point" + suffix)
        (row,) = read(src / f"alternating{suffix}.csv")
        p = row["parameter"]
        assert p not in replace
        replace[p] = (int(row["constant"]), row["curve"], int(row["multiplier"]))
    elif mode in ("point", "point_gv"):
        suffix = mode[len("point") :]
        replace = replacements(src, model, "extended" + suffix)
        (row,) = read(src / f"pencil_point{suffix}.csv")
        p = row["parameter"]
        assert p not in replace
        replace[p] = (int(row["constant"]), row["curve"], int(row["multiplier"]))
    elif mode in ("extended", "extended_gv"):
        suffix = mode[len("extended") :]
        replace = replacements(
            src, model, "frame" if model == "X5" else "frame" + suffix
        )
        cases = ("degree_four", "commuting_cubic") if model == "X5" else ("degree_two",)
        for row in (t for case in cases for t in read(src / f"{case}{suffix}.csv")):
            p = row["parameter"]
            assert p not in replace
            replace[p] = (int(row["constant"]), row["curve"], int(row["multiplier"]))
    elif mode in ("dual", "frame", "frame_gv"):
        for row in read(src / "dual_polar.csv"):
            if row["source"] != "cubic" or row["r"] != "3":
                continue
            p = row["parameter"]
            assert row["multicover"] == "0" and p not in replace
            replace[p] = (int(row["Omega"]), "", 0)
        if mode != "dual":
            (row,) = read(src / f"{mode}.csv")
            p = row["parameter"]
            assert p not in replace
            replace[p] = (int(row["constant"]), row["curve"], int(row["multiplier"]))
    elif model != "X8":
        for row in read(src / f"cubic_{mode}.csv"):
            p = row["parameter"]
            assert p not in replace
            replace[p] = (int(row["constant"]), row["curve"], int(row["multiplier"]))
    return replace


def linear_terms(replacement):
    """Curve variables need not occur in just one fixed index."""
    return {
        a: b
        for a, b in zip(replacement[1::2], replacement[2::2], strict=True)
        if a and b
    }


def substitute(row, replace):
    constant = 0
    for a, expression in replace.items():
        v = int(row.pop(a))
        constant += v * expression[0]
        for b, q in linear_terms(expression).items():
            row[b] = int(row.get(b, 0)) + v * q
    row["bar_Omega_constant"] = str(Fraction(row["bar_Omega_constant"]) + constant)
    row["Omega_constant"] = str(int(row["Omega_constant"]) + constant)
    return {z: str(v) for z, v in row.items()}


def rows(model, mode, degree=None, grade=None):
    src = folder(model)
    replace = replacements(src, model, mode)
    for t in stream(src, model):
        _, d, j = key(t)
        if (degree is None or degree == d) and (grade is None or grade == j):
            yield substitute(t, replace)


def expressions(model, mode, out):
    src = folder(model)
    changes = replacements(src, model, mode)
    terms = defaultdict(Fraction)
    raw = read(src / f"modular_form_{model}.csv")
    for t in raw:
        if t["r"] != "3":
            continue
        order = tuple(t[a] for a in ("role", "eta_denominator", "ell", "E4", "E6"))
        a = t["parameter"]
        v = Fraction(t["coefficient"])
        if a in changes:
            terms["constant", order] += v * changes[a][0]
            for other, q in linear_terms(changes[a]).items():
                terms[other, order] += v * q
        else:
            terms[a, order] += v
    write(
        out / f"modular_form_r3_{mode}.csv",
        list(raw[0]),
        ([model, 3, u[0], u[1], a, *u[2:], v] for (a, u), v in terms.items() if v),
    )
    return {a for (a, u), v in terms.items() if a not in ("", "constant") and v}


def check(k, mode, out):
    model = name(k)
    src = folder(model)
    names = expressions(model, mode, out)
    expected = {
        "X5": {
            "extended": 31,
            "extended_gv": 29,
            "point": 31,
            "point_gv": 28,
            "alternating": 31,
            "alternating_gv": 27,
            "two_curve": 31,
            "two_curve_gv": 26,
            "two_points": 31,
            "two_points_gv": 25,
            "third_equal": 31,
            "third_equal_gv": 24,
            "dual": 32,
            "frame": 31,
            "gv": 32,
            "fixed": 33,
            "fibre": 33,
        },
        "X6": {
            "extended": 12,
            "extended_gv": 10,
            "frame": 12,
            "frame_gv": 11,
            "dual": 12,
            "gv": 12,
            "fixed": 13,
        },
        "X8": {
            "extended": 10,
            "extended_gv": 8,
            "graph_mark": 10,
            "graph_mark_gv": 7,
            "quotients": 10,
            "quotients_gv": 6,
            "middle": 9,
            "middle_gv": 5,
            "frame": 10,
            "frame_gv": 9,
            "fixed": 10,
            "dual": 10,
        },
    }
    if mode in ("combined", "combined_gv"):
        from read_dual import coordinates, inputs

        assert names == set(coordinates(src, 3, mode))
        rules = combined_rules(src, mode)
        for offset in (0, 3):
            values = {
                a: ((j + offset) ** 2 % 17) - 8 for j, a in enumerate(sorted(names))
            }
            prior = inputs(src, values, 3, mode)
            for a, w in rules.items():
                assert prior[a] == w[0] + sum(
                    b * values[x] for x, b in linear_terms(w).items()
                )
    else:
        assert len(names) == expected[model][mode], (model, mode, len(names))
    replace = replacements(src, model, mode)
    t0 = {key(t): t for t in read(src / "boundary_polar.csv") if t["r"] == "3"}
    prim = {key(t): int(t["Omega"]) for t in read(src / f"{model}_r1_j1000.csv")}
    seen = set()
    count = 0
    pivots = []
    for t in rows(model, mode):
        u = key(t)
        _, d, j = u
        assert (
            u not in seen and u[0] == 3 and Fraction(t["q_power"]) == lead(k, 3, d) + j
        )
        seen.add(u)
        c = sum(Fraction(prim[v], a * a) for v, a in covers(k, *u))
        n = int(t["Omega_constant"])
        assert Fraction(t["multicover"]) == c and n + c == Fraction(
            t["bar_Omega_constant"]
        )
        co = {a: int(v) for a, v in t.items() if a.startswith(("u_", "b_"))}
        assert co.keys() == names
        live = {a: b for a, b in co.items() if b}
        count += int(not live)
        if u not in t0:
            continue
        base = t0[u]
        a = base["parameter"]
        if a in replace:
            assert replace[a][0] == n and live == linear_terms(replace[a])
        elif base["status"] == "numeric":
            assert not live and n == int(base["Omega"])
        elif base["status"] == "input":
            assert live == {a: 1} and n == 0
        else:
            assert base["status"] == "dependent"
            pivots.append((d, j, n))
    assert len(pivots) == 1 and seen == {
        (3, d, j) for d in range(3 * k // 2 + 1) for j in range(1001)
    }
    print(
        model,
        mode,
        len(seen),
        "positions",
        count,
        "constant",
        len(names),
        "directions",
        pivots,
        flush=True,
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("model", choices=("X5", "X6", "X8"))
    p.add_argument(
        "--mode",
        choices=(
            "fixed",
            "fibre",
            "gv",
            "dual",
            "frame",
            "frame_gv",
            "extended",
            "extended_gv",
            "point",
            "point_gv",
            "alternating",
            "alternating_gv",
            "two_curve",
            "two_curve_gv",
            "two_points",
            "two_points_gv",
            "third_equal",
            "third_equal_gv",
            "graph_mark",
            "graph_mark_gv",
            "quotients",
            "quotients_gv",
            "middle",
            "middle_gv",
            "combined",
            "combined_gv",
        ),
        default="fixed",
    )
    p.add_argument("--degree", type=int)
    p.add_argument("--grade", type=int)
    p.add_argument("--output", type=Path)
    p.add_argument("--check-and-export-form", type=Path, metavar="FOLDER")
    a = p.parse_args()
    if a.mode not in choices(a.model):
        p.error("No such specialization on this model")
    if a.check_and_export_form:
        check({"X5": 5, "X6": 3, "X8": 2}[a.model], a.mode, a.check_and_export_form)
        return
    with (
        a.output.open("w", encoding="utf8", newline="")
        if a.output
        else nullcontext(sys.stdout)
    ) as fp:
        writer = None
        for t in rows(a.model, a.mode, a.degree, a.grade):
            if writer is None:
                writer = csv.DictWriter(fp, fieldnames=list(t), lineterminator="\n")
                writer.writeheader()
            writer.writerow(t)
        if writer is None:
            p.error("No such index")


if __name__ == "__main__":
    main()
