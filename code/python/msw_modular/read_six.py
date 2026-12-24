"""Evaluate a rank-six family with Python's standard library.

An assignment is a coordinate choice. Only a row independent of every parameter
in the given index convention is determined by the underlying hypotheses.
"""

import argparse
import csv
from fractions import Fraction as Q
from pathlib import Path

from common import key, read


def evaluate(folder, model, inputs):
    path = Path(folder)
    full = read(path / f"{model}_r6_first4.csv")
    cols = [a for a in full[0] if a.startswith("u_")]
    unknown = set(inputs) - set(cols)
    if unknown:
        raise ValueError(f"Unknown inputs {sorted(unknown)}")
    if any(type(v) is not int for v in inputs.values()):
        raise TypeError("Parameters are integer indices")
    x = {a: inputs.get(a, 0) for a in cols}
    rows = {}
    cover = {}
    for t in full:
        u = key(t)
        assert u not in rows
        c = Q(t["multicover_constant"])
        a = int(t["Omega_constant"])
        assert a + c == Q(t["bar_Omega_constant"])
        y = {z: int(t[z]) for z in cols if int(t[z])}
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
    for t in read(path / "r6_products.csv"):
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
    for t in read(path / "r6_covers.csv"):
        u = key(t)
        a = t["parameter"]
        w = Q(t["coefficient"])
        rows[u][7] += w * x[a]
        cover[u][a] = cover[u].get(a, 0) + w
    for u, v in rows.items():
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
    p.add_argument("--folder", type=Path)
    p.add_argument("--set", nargs="*", default=[], metavar="u_d_j=value")
    p.add_argument("--output", type=Path, required=True)
    a = p.parse_args()
    values = {z: int(v) for z, v in (t.split("=", 1) for t in a.set)}
    if len(values) != len(a.set):
        p.error("Duplicate parameter")
    rows = list(evaluate(a.folder or locate(a.model), a.model, values))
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
