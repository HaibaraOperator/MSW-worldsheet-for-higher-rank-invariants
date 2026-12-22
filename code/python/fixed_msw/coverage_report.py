"""Render the per-rank coverage table from the three direct exports."""

import argparse
import csv
from collections import Counter
from pathlib import Path


def read(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def show(rows, predicate, field="d"):
    terms = [x[field] for x in rows if predicate(x)]
    return ", ".join(terms) if terms else "—"


def report(root):
    sections = []
    guide = [
        "# X5, X6 and X8 through rank 10",
        "",
        "[Repository guide](../../../README.md) · [Calculation and assumptions](CALCULATION.md) · [Reproduce](build.py) · [Check](verify.py)",
        "",
        (
            "A sector is a conjugate pair at fixed rank and degree. The target is **three nonzero coefficients** of the rational MSW series. "
            "Proved zero prefixes are retained in the CSVs and contribute nothing toward that target. "
            "The rank-one totals use the longer primitive expansions, with no duplication of their polar terms."
        ),
        "",
        "The first count in each rank table includes conditional predictions. The second excludes every grade listed in "
        + "@qualified_grades@. The next two columns give the degrees still short, including all predictions. "
        "The final column lists additional degrees that drop below three if those predictions are removed. "
        "A dash means the set is empty. Open grades have no assigned number.",
        "",
        "| Model | Total sectors | At least three | Without extra assumptions | Still short | Further terms for three | Conditional polar rows |",
        "|---|---:|---:|---:|---:|---:|---:|",
    ]
    sums = [0] * 6
    for name in ("X5", "X6", "X8"):
        folder = root / name
        cov = read(folder / f"{name}_coverage.csv")
        data = read(folder / f"{name}.csv")
        tally = Counter(row["cell"] for row in data)
        yes = sum(x["three_terms"] == "yes" for x in cov)
        clean = sum(x["three_without_extra_assumptions"] == "yes" for x in cov)
        qual = sum(len(x["qualified_grades"].split()) for x in cov)
        missing = sum(int(x["needed_for_three"]) for x in cov)
        vals = [len(cov), yes, clean, len(cov) - yes, missing, qual]
        sums = [a + b for a, b in zip(sums, vals)]
        guide.append(f"| [{name}](#{name.lower()}) | " + " | ".join(map(str, vals)) + " |")
        known = len(data) - tally["Z"]
        prefix = "../../../data/" + name + "/" + name
        sections.extend(
            [
                "",
                f"## {name}",
                "",
                (
                    f"[Polar data]({prefix}.csv) · [Exact grades and first obstruction]({prefix}_coverage.csv) · "
                    f"[Primitive series through grade 1,000]({prefix}_primitive_j1000.csv)"
                ),
                "",
                (
                    f"Of the {len(data):,} polar rows, {tally['Z']:,} are below the support threshold, "
                    f"{known - qual:,} use the direct calculation without extra local assumptions and "
                    f"{qual:,} are conditional. The number of open polar grades is {sum(int(x['uncomputed']) for x in cov):,}."
                ),
                "",
                "| Rank | ≥3 with predictions | ≥3 without predictions | One term at degrees | Two terms at degrees | Need predictions for three at degrees |",
                "|---:|---:|---:|---|---|---|",
            ]
        )
        for rank in range(1, 11):
            subset = [x for x in cov if int(x["r"]) == rank]
            y = sum(x["three_terms"] == "yes" for x in subset)
            c = sum(x["three_without_extra_assumptions"] == "yes" for x in subset)
            one = show(subset, lambda x: int(x["nonzero_available"]) == 1)
            two = show(subset, lambda x: int(x["nonzero_available"]) == 2)
            dependent = show(
                subset,
                lambda x: (
                    x["three_terms"] == "yes" and x["three_without_extra_assumptions"] == "short"
                ),
            )
            sections.append(
                f"| {rank} | {y}/{len(subset)} | {c}/{len(subset)} | {one} | {two} | {dependent} |"
            )
        sections.extend(
            [
                "",
                "| Calculation flag | " + " | ".join(f"@{x}@" for x in sorted(tally)) + " |",
                "|---|" + "---:|" * len(tally),
                "| Polar rows | " + " | ".join(str(tally[x]) for x in sorted(tally)) + " |",
            ]
        )
    guide.append("| **All** | " + " | ".join(f"**{n}**" for n in sums) + " |")
    sections.extend(
        [
            "",
            "## How to audit a sector",
            "",
            (
                "For a given @(X,r,d)@ read @first_supported_j@, @last_j@ and @first_uncomputed_j@ in coverage. "
                "The first two bound the supported polar part when that interval is nonempty. "
                "@last_available_j@ includes the rank-one file. @reason@ explains the first open step. "
                "The @cell@ and @scope@ columns in the polar table give the status of each coefficient. "
                "For a conservative subset select only @scope@ beginning with @full coefficient@. "
                "To isolate the additional incidence arguments (Q, H, J, Y, G), see @marked_incidence_grades@."
            ),
            "",
            (
                "The arithmetic checks verify the charge lattice, the multicover sum, the row flags, "
                "the rank-one overlap and reproducibility. They cannot establish the geometric hypotheses."
            ),
        ]
    )
    return "\n".join(guide + sections).replace("@", chr(96)) + "\n"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(report(args.data), encoding="utf-8", newline="\n")
