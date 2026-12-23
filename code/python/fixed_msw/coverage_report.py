"""Render coverage and the first three MSW coefficients from the direct exports."""

import argparse
import csv
from collections import Counter
from fractions import Fraction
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
        "[Repository guide](../../../README.md) · [First three coefficients](FIRST_TERMS.md) · [Calculation and assumptions](CALCULATION.md) · [Reproduce](build.py) · [Check](verify.py)",
        "",
        (
            "A sector is a conjugate pair at fixed rank and degree. The target is **three nonzero coefficients** of the rational MSW series. "
            "Proved zero prefixes are retained in the CSVs and contribute nothing toward that target. "
            "The rank-one totals use the longer primitive expansions, with no duplication of their polar terms."
        ),
        "",
        (
            "Each rank table gives the number of sectors meeting the target without extra local hypotheses, "
            "the range of nonzero counts across the rank, and the degrees still short. A dash means the set is empty. "
            "The grade tables give the inclusive interval from @first_supported_j@ through @last_available_j@. "
            "Grades below it are computed zeros. Grades beyond it are open unless covered by a separate formula. "
            "A bold interval covers every polar grade. The rank-one intervals also include nonpolar grades."
        ),
        "",
        "The [rank-two modular test](RANK_TWO.md) predicts the remaining neutral polar terms on X6 and X8 and gives one relation among four gaps on X5. It assumes the rank-two MSW modular anomaly. The direct counts and open grades below exclude these conditional predictions.",
        "",
        (
            "These are research calculations. The [geometric arguments](CALCULATION.md), including the "
            "[rank-two quintic term](QUADRIC.md), [neutral cubics](CUBIC.md), [neutral quartics](QUARTIC.md), [neutral pencil pairs on X8](OCTIC_PENCILS.md), [X8 at rank seven](OCTIC_SEVEN.md), [six marks in rank ten](SIX.md), [degree 23 on X5](TWO.md), [one point on a graph presentation](GRAPH_POINT.md), [two points on X5](GRAPH_TWO.md), [space cubics on X8](OCTIC_CUBICS.md), [longer complementary graph matrices](LONGER_GRAPHS.md), [residual lines on X5](QUINTIC_FLAGS.md), [three marks at the rank-two middle degree](THREE.md), [two degree-three sectors on X8](OCTIC.md), [the neutral terms at grade r + 3](NEUTRAL.md), [the longer neutral prefixes](PAIR_PROJECTION.md), [degree-two pairs at zero charge](TWO_PAIRS.md), [the longer degree-one series](CHARGED_PAIRS.md), [the degree-two ribbon cases](RIBBON_PAIRS.md), [the next quintic intervals](QUINTIC_PAIRS.md), [elliptic and pencil pairs on X6](SEXTIC_PAIRS.md), [rank-ten graph poles on X8](OCTIC_PAIRS.md), [marked pencil poles on both covers](MARKED_POLES.md), [skew pairs on X5](SKEW_PAIRS.md), [the sextic ribbon pole](SEXTIC_RIBBON.md), [longer octic pencil poles](OCTIC_POLES.md) and [the moving pencils on X6 and X8](RESIDUAL.md), still require independent mathematical review."
        ),
        "",
        "| Model | Total sectors | At least three | Without extra assumptions | Still short | Further terms for three | Conditional polar rows |",
        "|---|---:|---:|---:|---:|---:|---:|",
    ]
    sums = [0] * 6
    pending = []
    for name in ("X5", "X6", "X8"):
        folder = root / name
        cov = read(folder / f"{name}_coverage.csv")
        data = read(folder / f"{name}.csv")
        tally = Counter(row["cell"] for row in data)
        pending.append(
            Counter(x["reason"].split(" / ", 2)[1] for x in cov if x["first_uncomputed_j"])
        )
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
                    f"[Primitive series through grade 1,000]({prefix}_primitive_j1000.csv) · "
                    f"[Separate rank-two constraint]({prefix}_rank2_constraint.csv)"
                ),
                "",
                (
                    f"Of the {len(data):,} polar rows, {tally['Z']:,} are below the support threshold, "
                    f"{known - qual:,} use the direct calculation without extra local assumptions and "
                    f"{qual:,} are conditional. The number of open polar grades is {sum(int(x['uncomputed']) for x in cov):,}."
                ),
                "",
                "| Rank | Degrees | ≥3 without extra hypotheses | Nonzero terms per sector | Short degrees | Complete polar degrees | Open polar grades |",
                "|---:|---|---:|---:|---|---|---:|",
            ]
        )
        intervals = {}
        for rank in range(1, 11):
            subset = [x for x in cov if int(x["r"]) == rank]
            degrees = [int(x["d"]) for x in subset]
            if sorted(degrees) != list(range(len(subset))):
                raise ValueError((name, rank, "missing or duplicate charge sector"))
            c = sum(x["three_without_extra_assumptions"] == "yes" for x in subset)
            counts = [int(x["nonzero_without_extra_assumptions"]) for x in subset]
            nterms = f"{min(counts):,}"
            if min(counts) != max(counts):
                nterms += f"–{max(counts):,}"
            short = show(subset, lambda x: x["three_without_extra_assumptions"] == "short")
            complete = show(subset, lambda x: x["first_uncomputed_j"] == "")
            remaining = sum(int(x["uncomputed"]) for x in subset)
            sections.append(
                f"| {rank} | 0–{max(degrees)} | {c}/{len(subset)} | {nterms} | {short} | {complete} | {remaining:,} |"
            )
            for x in subset:
                lo = int(x["first_supported_j"])
                hi = int(x["last_available_j"])
                span = f"{lo}–{hi}" if lo <= hi else "none"
                if not x["first_uncomputed_j"]:
                    span = f"**{span}**"
                intervals[rank, int(x["d"])] = span
        sections.extend(
            [
                "",
                f"### {name} Fourier grades by rank and degree",
                "",
                "| Degree | " + " | ".join(f"r={r}" for r in range(1, 11)) + " |",
                "|---:|" + "---:|" * 10,
            ]
        )
        for d in range(1 + max(d for r, d in intervals)):
            row = [intervals.get((r, d), "") for r in range(1, 11)]
            sections.append(f"| {d} | " + " | ".join(row) + " |")
        sections.extend(
            [
                "",
                "| Calculation flag | " + " | ".join(f"@{x}@" for x in sorted(tally)) + " |",
                "|---|" + "---:|" * len(tally),
                "| Polar rows | " + " | ".join(str(tally[x]) for x in sorted(tally)) + " |",
            ]
        )
    guide.append("| **All** | " + " | ".join(f"**{n}**" for n in sums) + " |")
    guide.extend(
        [
            "",
            "## First open polar grade",
            "",
            (
                "Each unfinished sector appears once, grouped by one unresolved step for its next coefficient. "
                "These are sufficient tests. A failed test does not establish that the missing configurations exist or that the coefficient vanishes. "
                "Where several tests are inconclusive, the table prioritizes the specialized calculation already used in that sector."
            ),
            "",
            "| Calculation needed next | X5 | X6 | X8 | Total sectors |",
            "|---|---:|---:|---:|---:|",
        ]
    )
    labels = {
        "genus": "Sharpen the genus bound or count curves off a hyperplane",
        "support": "Determine the supporting surface or resolve competing maps",
        "two curve ideals": "Count additional curve pairs, modifications or missed evaluations",
        "graph and pencil": "Extend the graph and pencil calculation beyond two marks",
        "pencil": "Resolve the next curve or point strata on the pencil",
        "low rank": "Classify the remaining low-rank presentations and local weights",
        "degree four": "Count the next quintic quartic families and their marks",
        "degree seven": "Extend the quintic degree-seven calculation beyond two marks",
        "stability": "Check stability at the middle degree",
        "evaluation": "Establish evaluation for the modified primitive kernels",
    }

    def issue_row(label, vals):
        guide.append(f"| {label} | " + " | ".join(map(str, vals + [sum(vals)])) + " |")

    for key, label in labels.items():
        vals = [issues.get(key, 0) for issues in pending]
        if sum(vals):
            issue_row(label, vals)
    if any(set(x) - labels.keys() for x in pending):
        raise ArithmeticError("Unknown first-open category")
    issue_row("**Total unfinished**", [sum(x.values()) for x in pending])
    guide.extend(
        [
            "",
            (
                "For each series the coverage CSV gives @first_uncomputed_j@. Its @reason@ records the loss "
                "@i = first_uncomputed_j - first_supported_j@, the category and the specific test. "
                "At low rank, slack measures the unused Euler allowance in a surviving plane projection profile. "
                "Each such profile is only a numerical possibility. "
                "Additional unresolved tests can occur at the same grade."
            ),
        ]
    )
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
                "The coverage field @qualified_grades@ flags any additional assumptions. "
                "For the marked incidence calculations (Q, H, J, Y, G, V), see @marked_incidence_grades@."
            ),
            "",
            (
                "The arithmetic checks verify the charge lattice, the multicover sum, the row flags, "
                "the rank-one overlap and reproducibility. They cannot establish the geometric hypotheses."
            ),
        ]
    )
    return "\n".join(guide + sections).replace("@", chr(96)) + "\n"


def first_terms(root, grade=1000):
    """List the first three coefficients with an exact rational check."""
    models = (("X5", 5, 50), ("X6", 3, 42), ("X8", 2, 44))
    links = []
    tables = []
    adjustments = []
    nseries = 0
    for name, k, c in models:
        directory = root / name
        base = "../../../data/" + name + "/" + name
        coverage = read(directory / f"{name}_coverage.csv")
        by_key = {(int(v["r"]), int(v["d"])): v for v in coverage}
        expected = {(r, d) for r in range(1, 11) for d in range(k * r // 2 + 1)}
        if len(by_key) != len(coverage) or set(by_key) != expected:
            raise ValueError((name, "charge representatives"))
        rows = {}
        for suffix in ("", f"_primitive_j{grade}"):
            seen = set()
            for item in read(directory / f"{name}{suffix}.csv"):
                r, d, j = (int(item[t]) for t in ("r", "d", "j"))
                key = (r, d, j)
                if item["X"] != name or (r, d) not in expected or (suffix and r != 1):
                    raise ValueError((name, key, "unexpected row"))
                data = tuple(
                    Fraction(item[t]) for t in ("q_power", "bar_Omega", "multicover", "Omega")
                )
                if key in seen or (key in rows and rows[key] != data):
                    raise ValueError((name, key, "overlap or duplicate"))
                seen.add(key)
                rows[key] = data
        links.append(
            f"| [{name}](#{name.lower()}) | "
            + " | ".join(f"[d=0–{k * r // 2}](#{name.lower()}-rank-{r})" for r in range(1, 11))
            + " |"
        )
        tables.extend(
            [
                "",
                f"## {name}",
                "",
                (
                    f"[Polar entries]({base}.csv) · [Rank one]({base}_primitive_j{grade}.csv) · "
                    f"[Grade intervals]({base}_coverage.csv)"
                ),
            ]
        )
        for r in range(1, 11):
            tables.extend(
                [
                    "",
                    f"### {name} rank {r}",
                    "",
                    "| $d$ | $j_0$ | $\\alpha$ | $c_0$ | $c_1$ | $c_2$ |",
                    "|---:|---:|---:|---:|---:|---:|",
                ]
            )
            for d in range(k * r // 2 + 1):
                cv = by_key[r, d]
                j0 = int(cv["first_supported_j"])
                if any(rows[r, d, j][1] for j in range(j0)):
                    raise ValueError((name, r, d, "earlier nonzero term"))
                offset = (Fraction(d * d, 2 * k * r) - Fraction(r * d, 2)) % 1
                alpha = j0 + offset - Fraction(k * r**3 + c * r, 24)
                terms = []
                for j in range(j0, j0 + 3):
                    power, value, cover, integer = rows[r, d, j]
                    if (
                        not value
                        or power != alpha + j - j0
                        or not integer
                        or integer.denominator != 1
                    ):
                        raise ValueError((name, r, d, j, "term, grade or integer"))
                    if integer + cover != value or str(j) in cv["qualified_grades"].split():
                        raise ValueError((name, r, d, j, "multicover or conditional term"))
                    terms.append(value)
                    if cover:
                        adjustments.append(
                            f"| [{name}](#{name.lower()}-rank-{r}) | {r} | {d} | "
                            f"{j} | {power} | {value} | {cover} | {integer} |"
                        )
                tables.append("| " + " | ".join(map(str, (d, j0, alpha, *terms))) + " |")
                nseries += 1
    guide = [
        "# First three nonzero MSW coefficients",
        "",
        (
            "[Repository](../../../README.md) · [All grade intervals](COVERAGE.md) · "
            "[Calculation and assumptions](CALCULATION.md) · [Multicover adjustments](#multicover-adjustments)"
        ),
        "",
        (
            f"Each of the {nseries} charge sectors has three consecutive nonzero terms. "
            "With the representative $\\mu=-d\\bmod(\\kappa r)$, read each row as"
        ),
        "",
        "$$",
        "h_{r,-d}(q)=q^{\\alpha}\\big(c_0+c_1q+c_2q^2+\\cdots\\big).",
        "$$",
        "",
        (
            "$j_0$ is the first nonzero Fourier grade and $\\alpha$ its exact power of $q$. "
            "Thus $c_0,c_1,c_2$ are the rational @bar_Omega@ entries at grades $j_0,j_0+1,j_0+2$. "
            "The rank-one files supply any nonpolar terms. The omitted higher terms may be known or open. "
            "The separate modular predictions for rank two are excluded."
        ),
        "",
        "| Model | " + " | ".join(f"r={r}" for r in range(1, 11)) + " |",
        "|---|" + "---:|" * 10,
        *links,
        "",
        "## Multicover adjustments",
        "",
        (
            f"Only {len(adjustments)} of these {3 * nseries} terms differ from the integer @Omega@. "
            "For them @Omega = bar_Omega - multicover@. All other displayed coefficients are already equal to the integer index."
        ),
        "",
        "| Model | $r$ | $d$ | $j$ | Power of $q$ | @bar_Omega@ | @multicover@ | @Omega@ |",
        "|---|---:|---:|---:|---:|---:|---:|---:|",
        *adjustments,
    ]
    return "\n".join(guide + tables).replace("@", chr(96)) + "\n"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--terms", type=Path, help="also write the first three terms per sector")
    args = parser.parse_args()
    if args.terms:
        args.terms.write_text(first_terms(args.data), encoding="utf-8", newline="\n")
    args.output.write_text(report(args.data), encoding="utf-8", newline="\n")
