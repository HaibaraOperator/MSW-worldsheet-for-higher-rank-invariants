"""Evaluate rank-three through rank-eight coefficient families using the standard library.

An assignment is a coordinate choice. Only a row independent of every parameter
in the given index convention is determined by the underlying hypotheses.
"""

import argparse
import csv
from fractions import Fraction as Q
from pathlib import Path

from common import key


def records(names):
    for file in names:
        with file.open(encoding="utf-8-sig", newline="") as f:
            yield from csv.DictReader(f)


def columns(path, model, rank, extended=False):
    stem = f"{model}_r{rank}_"
    tail = {
        3: "j100",
        4: "first10",
        5: "first7",
        6: "first4",
        7: "first4",
        8: {"X8": "first2", "X6": "first3", "X5": "leading"}[model],
    }[rank]
    files = [path / f"{stem}{tail}.csv"]
    products = [path / f"r{rank}_products.csv"] if rank >= 6 else []
    covers = [path / f"r{rank}_covers.csv"] if rank in (6, 8) else []
    if extended:
        if rank not in (3, 4, 5, 6) and not (rank == 7 and model in ("X6", "X8")):
            raise ValueError("No separate extension for this model and rank")
        files.append(path / f"{stem}extended.csv")
        if rank in (6, 7):
            products.append(path / f"{stem}more_products.csv")
        if rank == 6:
            covers.append(path / f"{stem}more_covers.csv")
    return files, products, covers


def evaluate(folder, model, inputs, rank=6, extended=False):
    path = Path(folder)
    files, products, covers = columns(path, model, rank, extended)
    if rank == 8 and model == "X5" and not files[0].is_file():
        raise ValueError(
            "The X5 rank-eight leading coefficients have not been expanded here"
        )
    first = next(records([files[0]]))
    cols = [a for a in first if a.startswith("u_")]
    unknown = set(inputs) - set(cols)
    if unknown:
        raise ValueError(f"Unknown inputs {sorted(unknown)}")
    if any(type(v) is not int for v in inputs.values()):
        raise TypeError("Parameters are integer indices")
    x = {a: inputs.get(a, 0) for a in cols}
    rows = {}
    cover = {}
    for t in records(files):
        if t["X"] != model or int(t["r"]) != rank:
            raise ValueError("Incorrect family")
        u = key(t)
        assert u not in rows
        c = Q(t["multicover_constant" if rank >= 6 else "multicover"])
        a = int(t["Omega_constant"])
        assert a + c == Q(t["bar_Omega_constant"])
        y = {z: int(t[z]) for z in cols if t[z] != "0"}
        rows[u] = [
            t["X"],
            *u,
            t["mu"],
            t["q_power"],
            a + sum(x[z] * w for z, w in y.items()),
            c,
            bool(y),
            False,
        ]
        cover[u] = dict(y)
    for t in records(products):
        u = key(t)
        z = rows[u]
        a, b = t["left"], t["right"]
        if t["factor"] == "product":
            assert a != b
            y = x[a] * x[b]
        else:
            assert t["factor"] == "binomial2" and a == b
            y = x[a] * (x[a] - 1) // 2
        z[6] += int(t["coefficient"]) * y
        z[8] = z[9] = True
    for t in records(covers):
        u = key(t)
        a = t["parameter"]
        w = Q(t["coefficient"])
        rows[u][7] += w * x[a]
        cover[u][a] = cover[u].get(a, 0) + w
    for u, v in sorted(rows.items()):
        v[9] = v[9] or any(cover[u].values())
        yield [
            *v[:8],
            v[6] + v[7],
            *("assigned" if t else "fixed_under_assumptions" for t in v[8:]),
        ]


def locate(model):
    root = Path(__file__).resolve().parent
    published = root.parents[2] / "data" / model / "modular"
    if (root / "basis" / model / f"{model}_r6_first4.csv").is_file():
        return root / "basis" / model
    return published


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("model", choices=["X5", "X6", "X8"])
    p.add_argument("--rank", type=int, default=6, choices=range(3, 9))
    p.add_argument(
        "--extended",
        action="store_true",
        help="Include extra grades at ranks three through six and at rank seven on X6 and X8",
    )
    p.add_argument("--folder", type=Path)
    p.add_argument("--set", nargs="*", default=[], metavar="u_d_j=value")
    p.add_argument("--output", type=Path, required=True)
    a = p.parse_args()
    values = {z: int(v) for z, v in (t.split("=", 1) for t in a.set)}
    if len(values) != len(a.set):
        p.error("Duplicate parameter")
    rows = list(
        evaluate(a.folder or locate(a.model), a.model, values, a.rank, a.extended)
    )
    with a.output.open("x", encoding="utf-8", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(
            [
                "X",
                "r",
                "d",
                "j",
                "mu",
                "q_power",
                "Omega",
                "multicover",
                "bar_Omega",
                "Omega_status",
                "bar_status",
            ]
        )
        w.writerows(rows)
    print(a.model, len(rows), "rows. Unspecified free inputs were evaluated at zero.")
