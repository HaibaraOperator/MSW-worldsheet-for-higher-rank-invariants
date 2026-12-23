"""Write the X5, X6 and X8 direct tables and primitive expansions.

Run from the repository root with Python >= 3.10:
  python code/python/fixed_msw/build.py --output new-data
An output directory must be specified. No input tables are used.
"""

import argparse
import csv
from fractions import Fraction as Q
from math import ceil, floor
from pathlib import Path

from bounds import check_ground
from coefficients import extension, first_open_test, section_test
from geometry import MODELS, delta, direct_primitive, exact, limit, start
from primitive import expand
from rank_two import constraint_rows

# Grades in these cells depend on additional, explicit local hypotheses.
# A lower-rank conditional input would also qualify the integer index.
QUALIFIED = {
    # For flags S4 and V see the separate resolution and marked-incidence tests.
    "B": "conditional on the boundary stratification and its weights",
    "L2": "conditional on the low-rank local charts and their weights",
    "P": "conditional on pencil residual classification and intersection weights",
    "R": "conditional on quadric residual classification and intersection weights",
    "M": "conditional on complementary presentations, low-row and intersection weights",
    # No sector in the current export needs one of these fallback models.
}


def write(path, rows):
    with path.open("w", newline="", encoding="utf-8") as stream:
        # Preserve the line endings of the original three exports.
        writer = csv.DictWriter(stream, rows[0].keys(), lineterminator="\r\n")
        writer.writeheader()
        writer.writerows(rows)


def charges(k, r, d, j):
    name, c, _, _ = MODELS[k]
    E = delta(k, r, d) + j
    qh = limit(k, r) - E
    q1 = Q(k * r * r, 2) - d
    chi = exact(qh + Q(c * r, 24) + q1 * q1 / (2 * k * r))
    return {
        "X": name,
        "r": r,
        "d": d,
        "mu": (-d) % (k * r),
        "conjugate": d,
        "j": j,
        "E": E,
        "q_power": -qh,
        "qhat0": qh,
        "q1": q1,
        "chi": chi,
    }


def convert(k, row, value, integers, qualified):
    """Remove divisors on the actual shifted charge lattice."""
    r, d, j = row["r"], row["d"], row["j"]
    q1, qh, chi = row["q1"], row["qhat0"], row["chi"]
    correction = Q(0)
    for a in range(2, r + 1):
        if r % a or chi % a:
            continue
        u = r // a
        flux = (Q(k * u * u, 2) - q1 / a) % (k * u)
        if flux.denominator != 1:
            continue
        v = int(min(flux, k * u - flux))
        E2 = limit(k, u) - qh / a
        if E2 < start(k, u, v):
            continue
        idx = exact(E2 - delta(k, u, v))
        # Deliberately fail if a needed constituent is missing.
        if (u, v, idx) in qualified:
            qualified.add((r, d, j))
        correction += Q(integers[u, v, idx], a * a)
    z = exact(value - correction)
    integers[r, d, j] = z
    row.update(Omega=z, multicover=correction, bar_Omega=value)


def primitive_rows(k, grade):
    values = expand(k, grade)
    rows = []
    for d, series in enumerate(values):
        for j, n in enumerate(series):
            v = charges(k, 1, d, j)
            for key in ("E", "q1", "chi"):
                del v[key]
            v.update(Omega=n, multicover=0, bar_Omega=n)
            rows.append(v)
    return values, rows


def calculate(k, grade=1000):
    name = MODELS[k][0]
    h, extra = primitive_rows(k, grade)
    records, coverage, integers, qualified = [], [], {}, set()
    for r in range(1, 11):
        for d in range(1 + k * r // 2):
            shift = delta(k, r, d)
            E0 = start(k, r, d)
            idx = floor(E0)
            polar = ceil(limit(k, r) - shift)
            if idx + shift != E0:
                raise ArithmeticError("Invalid first grade")
            part = []
            reason = ""
            tests = {}
            conditional, incidence = [], []
            for j in range(polar):
                if j < idx:
                    v = 0, "below first allowed level", "Z"
                elif r == 1:
                    v = (
                        direct_primitive(k, d, j),
                        ("surface with points" if d == 0 else "degree-one graph"),
                        "D",
                    )
                else:
                    v, reason = extension(k, r, d, j - idx)
                    if v is None:
                        reason = first_open_test(k, r, d, j - idx, reason)
                        break
                n, kind, flag = v
                row = charges(k, r, d, j)
                if j >= idx:
                    tests[section_test(k, r, d, j - idx)] = None
                if flag in ("Q", "H", "J", "Y", "G", "V"):
                    incidence.append(j)
                if flag in QUALIFIED:
                    qualified.add((r, d, j))
                convert(k, row, n, integers, qualified)
                if r == 1 and h[d][j] != n:
                    raise ArithmeticError("Primitive consistency failure")
                scope = "full coefficient in stated window"
                if (r, d, j) in qualified:
                    scope = QUALIFIED.get(flag, "conditional lower-rank multicover")
                    conditional.append(j)
                row.update(geometry=kind, cell=flag, scope=scope)
                part.append(row)
            if not part or (r > 1 and len(part) <= idx):
                raise ArithmeticError(("No supported term", k, r, d))
            records.extend(part)
            size = len(part)
            zeros = sum(v["bar_Omega"] == 0 for v in part)
            nz = size - zeros
            terms = sum(x != 0 for x in h[d]) if r == 1 else nz
            plain = terms - sum(part[j]["bar_Omega"] != 0 for j in conditional)
            coverage.append(
                {
                    "X": name,
                    "r": r,
                    "d": d,
                    "mu": -d % (k * r),
                    "first_E": E0,
                    "last_E": part[-1]["E"],
                    "last_j": size - 1,
                    "computed": size,
                    "zeros": zeros,
                    "all_polar": polar,
                    "uncomputed": polar - size,
                    "first_uncomputed_j": size if size < polar else "",
                    "first_supported_j": idx,
                    "nonzero_polar": nz,
                    "last_available_j": grade if r == 1 else size - 1,
                    "nonzero_available": terms,
                    "three_terms": "yes" if terms >= 3 else "short",
                    "needed_for_three": max(0, 3 - terms),
                    "nonzero_without_extra_assumptions": plain,
                    "three_without_extra_assumptions": "yes" if plain >= 3 else "short",
                    "qualified_grades": " ".join(map(str, conditional)),
                    "marked_incidence_grades": " ".join(map(str, incidence)),
                    "section_test": " / ".join(tests) or "primitive",
                    "reason": reason
                    if reason
                    else ("primitive expansion" if r == 1 else "end of polar window"),
                }
            )
    return records, coverage, extra


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output", required=True, type=Path)
    p.add_argument("--grade", default=1000, type=int, help="primitive series, inclusive")
    a = p.parse_args()
    if a.grade < 6:
        p.error("For coverage and preview checks use --grade >= 6")
    check_ground()
    for k, (name, *_) in MODELS.items():
        records, coverage, extra = calculate(k, a.grade)
        path = a.output / name
        path.mkdir(exist_ok=True, parents=True)
        write(path / f"{name}.csv", records)
        write(path / f"{name}_coverage.csv", coverage)
        write(path / f"{name}_primitive_j{a.grade}.csv", extra)
        # One-way diagnostic only. Keep the modular predictions out of records.
        audit = constraint_rows(k, records, extra)
        write(path / f"{name}_rank2_constraint.csv", audit)
        zeros, missing, short = (
            sum(row[f] for row in coverage) for f in ("zeros", "uncomputed", "needed_for_three")
        )
        ok = sum(row["three_terms"] == "yes" for row in coverage)
        clean = sum(row["three_without_extra_assumptions"] == "yes" for row in coverage)
        term = "term" if short == 1 else "terms"
        print(
            f"{name} has {len(records)} polar rows ({zeros} zero, {len(records) - zeros} nonzero), "
            f"{missing} open, {ok}/{len(coverage)} series at three terms or more, "
            f"{clean} without extra assumptions. "
            f"{short} further {term} needed. Primitive file has {len(extra)} rows."
        )


if __name__ == "__main__":
    main()
