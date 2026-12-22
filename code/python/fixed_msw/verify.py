"""Independent checks on generated MSW exports. No reference tables required.

Run python code/python/fixed_msw/verify.py --data data from the repository root.
This program never writes into the supplied data directory.
"""

import argparse
import csv
import filecmp
import subprocess
import sys
from collections import Counter, defaultdict
from fractions import Fraction as Q
from math import ceil, floor
from pathlib import Path
from tempfile import TemporaryDirectory

# The first four terms of the original free-field calculation. Used only
# as tests, never in the modular fit or the higher-rank calculation.
PREVIEWS = {
    "X5": (
        (5, -800, 58500, 5817125),
        (0, 8625, -1138500, 3777474000),
        (0, 0, -1218500, 441969250),
    ),
    "X6": ((-4, 612, -40392, 146464860), (0, -15768, 7621020, 10739279916)),
    "X8": ((-4, 888, -86140, 132940136), (0, -59008, 8615168, 21430302976)),
}
PARAMETERS = {"X5": (5, 50), "X6": (3, 42), "X8": (2, 44)}


def require(test, *position):
    if not test:
        raise ValueError(position)


def read(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def match(row, **fields):
    for key, target in fields.items():
        require(
            row[key] == str(target),
            row["X"],
            row["r"],
            row["d"],
            row.get("j"),
            key,
            row[key],
            str(target),
        )


def exponent(k, c, r, d, j):
    return (Q(d * (d + k * r * r), 2 * k * r) % 1) + j - Q(k * r**3 + c * r, 24)


def check_primitive(rows, name, k, c, grade):
    group = defaultdict(list)
    expected = [(1, d, j) for d in range(k // 2 + 1) for j in range(grade + 1)]
    require(len(rows) == len(expected), "primitive size", name)
    for (r, d, j), row in zip(expected, rows):
        q = exponent(k, c, r, d, j)
        coeff = int(row["Omega"])
        match(
            row,
            X=name,
            r=r,
            d=d,
            mu=-d % k,
            conjugate=d,
            j=j,
            q_power=q,
            qhat0=-q,
            Omega=coeff,
            multicover=0,
            bar_Omega=coeff,
        )
        group[d].append(coeff)
    for d, first in enumerate(PREVIEWS[name]):
        require(tuple(group[d][: len(first)]) == first, "free-field preview", name, d)
    return group


def cover_sum(row, k, c, indices):
    """Sum over possible smaller D4 ranks rather than divisors of the shift."""
    r, chi = int(row["r"]), int(row["chi"])
    answer = Q(0)
    for u in range(1, r):
        if r % u or (chi * u) % r:
            continue
        f = Q(k * u * u, 2) - Q(row["q1"]) * u / r
        if f.denominator != 1:
            continue
        d = int(min(f % (k * u), -f % (k * u)))
        j = Q(row["q_power"]) * u / r - exponent(k, c, u, d, 0)
        require(j.denominator == 1, "sublattice", row)
        if j >= 0:
            answer += Q(indices[u, d, int(j)] * u * u, r * r)
    return answer


def check_model(root, name, k, c, grade):
    path = root / name
    h = check_primitive(read(path / f"{name}_primitive_j{grade}.csv"), name, k, c, grade)
    rows = read(path / f"{name}.csv")
    sectors = read(path / f"{name}_coverage.csv")
    series = [(r, d) for r in range(1, 11) for d in range(k * r // 2 + 1)]
    require(len(sectors) == len(series), "sector count", name)
    offset, indices = 0, {}
    for (r, d), cov in zip(series, sectors):
        n = int(cov["computed"])
        first = Q(cov["first_E"])
        polar = ceil(-exponent(k, c, r, d, 0))
        require(0 < n <= polar, "prefix length", cov)
        part = rows[offset : offset + n]
        offset += n
        nz = good = 0
        conditional, marked = [], []
        for j, row in enumerate(part):
            z = int(row["Omega"])
            q = exponent(k, c, r, d, j)
            E = q + Q(k * r**3 + c * r, 24)
            charge = Q(k * r * r, 2) - d
            chi = Q(k * r**3, 6) + Q(c * r, 12) - Q(r * d, 2) + Q(d * d, 2 * k * r) - E
            require(q < 0 and chi.denominator == 1, "lattice", row)
            correction = cover_sum(row, k, c, indices)
            match(
                row,
                X=name,
                r=r,
                d=d,
                mu=-d % (k * r),
                conjugate=d,
                j=j,
                E=E,
                q_power=q,
                qhat0=-q,
                q1=charge,
                chi=chi,
                Omega=z,
                multicover=correction,
                bar_Omega=z + correction,
            )
            indices[r, d, j] = z
            if r == 1:
                require(z == h[d][j], "rank-one overlap", row)
            require((row["cell"] == "Z") == (E < first), "bound", row)
            require(E >= first or (z == 0 and correction == 0), "zero", row)
            if row["cell"] in ("Q", "H"):
                marked.append(str(j))
            cond = row["scope"].startswith("conditional")
            if cond:
                conditional.append(str(j))
            if z + correction:
                nz += 1
                good += int(not cond)
        require(r == 1 or nz > 0, "no supported term", cov)
        available = nz if r > 1 else sum(bool(x) for x in h[d])
        if r == 1:
            good = available
        match(
            cov,
            X=name,
            r=r,
            d=d,
            mu=-d % (k * r),
            last_E=part[-1]["E"],
            last_j=n - 1,
            zeros=n - nz,
            nonzero_polar=nz,
            all_polar=polar,
            uncomputed=polar - n,
            first_uncomputed_j=n if n < polar else "",
            first_supported_j=floor(first),
            last_available_j=n - 1 if r > 1 else grade,
            nonzero_available=available,
            needed_for_three=max(0, 3 - available),
            three_terms="yes" if available >= 3 else "short",
            nonzero_without_extra_assumptions=good,
            three_without_extra_assumptions="yes" if good >= 3 else "short",
            qualified_grades=" ".join(conditional),
            marked_incidence_grades=" ".join(marked),
        )
        require(cov["reason"] and cov["section_test"], "missing reason", cov)
    require(offset == len(rows), "extra rows", name)
    print(
        name,
        len(series),
        "sectors verified.",
        dict(sorted(Counter(row["cell"] for row in rows).items())),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", required=True, type=Path)
    parser.add_argument("--grade", default=1000, type=int)
    args = parser.parse_args()
    for name, (k, c) in PARAMETERS.items():
        check_model(args.data, name, k, c, args.grade)
    with TemporaryDirectory() as folder:
        # Generate in a new process, using no installed packages or input files.
        subprocess.run(
            [
                sys.executable,
                "-B",
                "-S",
                str(Path(__file__).resolve().with_name("build.py")),
                "--grade",
                str(args.grade),
                "--output",
                folder,
            ],
            cwd=folder,
            check=True,
        )
        files = sorted(Path(folder).glob("*/*.csv"))
        require(len(files) == 9, "file count")
        for path in files:
            expected = args.data / path.relative_to(folder)
            require(filecmp.cmp(expected, path, shallow=False), "export mismatch", expected)
    print("All nine CSV files reproduced byte for byte.")


if __name__ == "__main__":
    main()
