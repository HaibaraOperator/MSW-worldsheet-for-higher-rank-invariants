"""Check the numerical MSW tables in the accompanying Markdown against the CSVs.

The generator does not read these tables. Revision tables test the arithmetic
of the change and compare the revised column, preserving the historical value.
The rank-two predictions are checked only against the separate modular files.
"""

import csv
import re
from fractions import Fraction
from pathlib import Path


def number(x):
    return Fraction(x.replace("−", "-").replace(r"\,", "").replace(",", "").strip("$ "))


def read_tables(path):
    heading = ""
    labels = []
    for line_no, line in enumerate(path.read_text(encoding="utf8").splitlines(), 1):
        if line.startswith("#"):
            heading = line.lstrip("# ")
        if not line.startswith("|"):
            labels = []
            continue
        cells = [s.strip().replace("$", "") for s in line.strip("|").split("|")]
        if not labels:
            labels = cells
        elif not re.fullmatch("[-: ]+", cells[0]) and (
            any(r"\Omega" in s for s in labels)
            or labels[-1] in ("Original coefficient", "Integers in order")
        ):
            yield line_no, heading, dict(zip(labels, cells, strict=True))


def get(row, *aliases, default=None):
    return next((row[key] for key in aliases if key in row), default)


def entries(note, heading, row, starts):
    """Recover the charge and fields from a single row, including grouped grades."""
    model = get(row, "Model", "Threefold", "Data")
    if model is not None:
        model = re.search(r"X[568]", model).group()
    elif note in ("QUINTIC_FLAGS", "GRAPH_TWO") or "X5" in heading:
        model = "X5"
    elif note.startswith("OCTIC") or "double octic" in heading:
        model = "X8"
    elif "X6" in heading:
        model = "X6"
    else:
        raise ValueError(heading)

    if "(r,d,j)" in row:
        r, d, j = row["(r,d,j)"].strip("()").split(",")
    else:
        r = get(row, "r", "Rank")
        if r is None:
            if heading.startswith("Rank-three"):
                r = 3
            elif "rank ten" in heading:
                r = 10
            elif note == "RANK_TWO" or heading.startswith(("Rank-two", "Rank two")):
                r = 2
            else:
                raise ValueError(heading)
        d = get(row, "d", "Degree", "d=k", default=12 if note == "SIX" else 0)
        j = get(row, "j", "Absolute grade", "Grade j", "Grade", "CSV grades", "Grades")
    key = (model, int(r), int(d))
    losses = get(row, "i", "Loss", "Losses", "Losses used here")
    if j is None and ("Low term at i=2" in row or heading.startswith("Rank-two residual")):
        losses = "2"
    if losses is not None:
        expected = [starts[key] + int(i) for i in losses.split(",")]
        if j is not None and list(map(int, j.split(","))) != expected:
            raise ValueError((key, "grades from losses", expected, j))
        grades = expected
    else:
        grades = list(map(int, j.split(",")))

    if "Grades" in row or "CSV grades" in row:
        for grade, value in zip(grades, list(row.values())[-1].split(","), strict=True):
            yield key + (grade,), {"bar_Omega": number(value)}
        return
    (grade,) = grades
    fields = {}
    for label, value in row.items():
        if label in ("Power of q", "q power"):
            fields["q_power"] = number(value)
        elif label.startswith(r"\chi"):
            fields["chi"] = number(value)
        elif label == "Multicover":
            fields["multicover"] = number(value)
        elif label == "Original coefficient":
            fields["bar_Omega"] = number(value)
        elif r"\Omega" in label and not label.startswith("Previous"):
            if r"\overline" in label:
                fields["bar_Omega"] = number(value)
            if r"\overline" not in label or "=" in label:
                fields["Omega"] = number(value)
    first = get(
        row,
        "Ordinary contribution",
        "Ordinary part",
        "Low term at i=2",
        "Low term",
        "Regular low calculation",
        "Ordinary term",
        r"Previous \overline\Omega",
        "Previous prediction",
    )
    if first is not None:
        second = get(
            row,
            "Correction",
            "Change",
            "Difference",
            "Extra contribution",
            "Additional term",
            "Additional contribution",
            "Additional part",
            "Complementary correction",
            "Matrix correction",
        )
        if number(first) + number(second) != fields["bar_Omega"]:
            raise ValueError((key, "summands", first, second, fields))
    yield key + (grade,), fields


def check(data, folder=None):
    folder = Path(folder or Path(__file__).resolve().parent)
    starts = {}
    series = {}
    predictions = {}
    for name in ("X5", "X6", "X8"):
        for suffix in ("_coverage", "", "_rank2_constraint"):
            file = Path(data) / name / (name + suffix + ".csv")
            with file.open(encoding="utf8", newline="") as f:
                for row in csv.DictReader(f):
                    key = (name, int(row["r"]), int(row["d"]))
                    if suffix == "_coverage":
                        starts[key] = int(row["first_supported_j"])
                    elif not suffix:
                        series[key + (int(row["j"]),)] = row
                    elif row["bar_Omega_modular"]:
                        predictions[key + (int(row["j"]),)] = dict(
                            row, Omega=row["Omega_modular"], bar_Omega=row["bar_Omega_modular"]
                        )

    total = 0
    keys = set()
    issues = []
    for path in sorted(folder.glob("*.md")):
        source = predictions if path.stem == "RANK_TWO" else series
        for line_no, heading, row in read_tables(path):
            try:
                for key, fields in entries(path.stem, heading, row, starts):
                    if not {"Omega", "bar_Omega"}.intersection(fields):
                        raise ValueError("missing index")
                    for name, value in fields.items():
                        if value != Fraction(source[key][name]):
                            issues.append(
                                f"{path.name}:{line_no} {key} {name} {value} vs {source[key][name]}"
                            )
                    keys.add(key)
                    total += 1
            except (KeyError, ValueError, TypeError) as exc:
                raise ValueError((path.name, line_no, heading, row)) from exc
    if issues:
        raise ValueError("\n".join(issues))
    if not predictions.keys() <= keys or predictions.keys() & series.keys() or total < 100:
        raise ValueError("check direct and conditional table coverage")
    return total, len(keys)


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", required=True, type=Path)
    print(check(parser.parse_args().data))
