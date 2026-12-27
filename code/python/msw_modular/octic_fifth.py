"""Degree-four curves on the double octic, fifth loss. See OCTIC_FIFTH.md."""

import argparse
from collections import Counter
from math import comb
from pathlib import Path

# isort: off
from common import read, write
from incidence import P
from geometry import MODELS, lines, m, points
from branch_lines import graph_conics, incidence_series, strata, curve_marks
from ambient import WEIGHTS
from restricted import folder
from surface_flags import primitive

STEM = "octic_fifth"


def horizontal(a, j):
    """Punctual horizontal Euler number over a root of order a, with a=0 off branch."""
    if j <= a:
        return 1
    return 2 if a % 2 == 0 else 0


def marked(p, e):
    h = curve_marks(p, 5)
    v = [
        h[i] - (2 * h[i - 2] if i >= 2 else 0) + (h[i - 4] if i >= 4 else 0)
        for i in range(6)
    ]
    sup = noncart = 0
    D = Counter(p)
    D[0] = 2 - len(p)
    for a, c in D.items():
        # Divide out the punctual choice at one specified point of the base line.
        g = [1]
        for i in range(1, 5):
            g.append(v[i] - sum(horizontal(a, j) * g[i - j] for j in range(1, i + 1)))
        sup += c * (v[4] - g[4])
        if a > 1:
            noncart += c * sum(horizontal(a, j + 1) * g[4 - j] for j in range(1, 5))
    contained = 4 * (v[3] + v[5])
    residual = (e - h[1]) * v[4] + 2 * sup - noncart
    return h[1], h[2], sum(a > 1 for a in p), *v[3:], sup, noncart, contained, residual


def data():
    e = MODELS[2][2]
    N = lines(2)
    C = graph_conics(WEIGHTS[0][:4])[2]
    U = comb(N, 2) - N // 2
    b = 8 - e
    A = incidence_series(5)
    assert m(2, 1) == 4 and P(2, 4) - 5 == 1
    records = [
        (" ".join(map(str, p)), w, *marked(p, e)) for p, w in sorted(strata().items())
    ]
    # Base tuples over the same projected point have weight two off branch per entry.
    s2 = 2 * e**2 + 4 * (4 - b) + b
    s3 = e**3 + sum(t[1] * t[2] ** 3 for t in records) - 8 * (4 - b) - b
    sr = sum(t[1] * t[2] * t[4] for t in records) - b
    F3 = points(e, 3) + A[3]
    assert (s3 + 3 * s2) % 2 == 0 and A[1] == 3 * e

    def integral(i):
        return sum(t[1] * t[i] for t in records)

    pieces = {
        "plane_regular": (-primitive(2)[0, 5], 1),
        "one_fibre_three_marks": (F3, 3),
        "one_fibre_two_marks": ((s3 + 3 * s2) // 2 + sr, 1),
        "one_fibre_one_mark": (A[1], 3),
        "double_fibre": (A[1], 2 * (3 + 1)),
        "collinear": (integral(-2), 1),
        "four_on_line": (integral(-1), 1),
        "plane_graph_conic": (C, -(2 * (46 - 1) + 2 * (1 + 2) + 1)),
        "skew_three_on_one": (A[3], 1),
        "skew_two_and_one": (sum(t[1] * t[3] * (e - t[2]) for t in records), 1),
        "conic_incident_marked": (C, -2 * (e - 46 + 2 + 1)),
        "conic_disjoint": (C, -1),
        "graph_pair_marked": (U, e + 2 * 4 + 2 * 4),
        "graph_pair_new": (U, 2 * 2),
        "one_line_diagonal": (N, 2 * 2 + 2 - 4),
        "one_line_mixed": (N, 4),
        "moving_ribbon": (N, 2 * 2 + 4),
    }
    return pieces, records


def run(dest, gv):
    X = "X8"
    src = folder(X)
    out = src if dest is None else dest / X
    out.mkdir(parents=True, exist_ok=True)
    contributions, counts = data()
    B = sum(a * b for a, b in contributions.values())
    reg = contributions["plane_regular"][0]
    write(
        out / (STEM + "_marks.csv"),
        "partition Euler h H2 multiple horizontal3 horizontal4 horizontal5 support noncartier contained residual",
        counts,
    )
    write(
        out / (STEM + "_pieces.csv"),
        "X degree loss locus base weight contribution",
        [(X, 4, 5, label, a, b, a * b) for label, (a, b) in contributions.items()],
    )
    write(
        out / (STEM + ".csv"),
        "X degree loss regular correction B",
        [(X, 4, 5, reg, B - reg, B)],
    )
    header = "X degree loss factor coefficient"
    write(out / (STEM + "_terms.csv"), header, [(X, 4, 5, "", B)])
    print(X, "degree four, fifth loss", B, "net correction", B - reg, flush=True)
    if gv:
        (row,) = (
            r
            for r in read(src / "dual_gv_curves.csv")
            if (r["degree"], r["loss"]) == ("4", "5")
        )
        assert row["status"] == "series" and B == int(row["B"])
        write(
            out / (STEM + "_checks.csv"),
            "X degree loss geometry series difference",
            [(X, 4, 5, B, row["B"], 0)],
        )
        write(out / (STEM + "_gv_terms.csv"), header, [])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--dest", type=Path)
    p.add_argument("--gv", action="store_true")
    a = p.parse_args()
    run(a.dest, a.gv)
