"""The fourth loss of degree four on X8. See OCTIC_FOURTH.md."""

import argparse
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

STEM = "octic_fourth"


def data():
    e = MODELS[2][2]
    N = lines(2)
    C = graph_conics(WEIGHTS[0][:4])[2]
    A = incidence_series(4)
    assert [b for b in range(1, 4) if P(2, b) >= b] == [2]
    assert [b for b in range(1, 4) if P(2, b) + P(2, 4 - b) >= 2] == [2]
    assert m(2, 1) == 4 and P(2, 4) - 4 == 2
    # Double-plane fibres over one ordered pair of marked points.
    branch = 2 * 4 - e
    pair = 4 * (4 - branch) + branch
    F = 2 * points(e, 2) + 4
    squares = 2 * e * e + pair
    assert A[0] == 6 and A[1] == 3 * e and A[2] == points(e, 2) + 8
    vertical = 3 * F + squares + 4 * 3
    double = 4 * 3 * 2
    line_images = 2 * (A[4] - 2 * A[2] + 6)
    skew_same = A[2]
    skew_different = e * e - pair
    skew_graphs = comb(N, 2) - N // 2
    pieces = {
        "plane_regular": (-primitive(2)[0, 4], 2),
        "one_vertical": (vertical, 1),
        "two_vertical_same_base": (double, 1),
        "separated_collinear": (line_images // 2, 2),
        "plane_conic": (C, -2),
        "skew_marks_same": (skew_same, 1),
        "skew_marks_different": (skew_different, 1),
        "transverse_conic": (C, -2),
        "skew_graphs": (skew_graphs, 4),
        "one_projected_line": (N // 2, 4),
    }
    return pieces


def checks(src, extra):
    e = MODELS[2][2]
    N = lines(2)
    C = graph_conics(WEIGHTS[1][:4])[2]
    B = 2 * 4 - e
    # Count the four-mark line stratum over all actual contact partitions.
    records = []
    line = 0
    for p, w in sorted(strata((1, 11, 131, 1511)).items()):
        H = curve_marks(p, 4)
        # Finitely many vertical fibres cannot be distinguished by quadrics.
        # Multiply by (1-q^2)^2 to retain the schemes with no full fibre.
        valid = H[4] - 2 * H[2] + H[0]
        records.append((" ".join(map(str, p)), w, H[2], H[4], valid, w * valid))
        line += w * valid
    assert line == extra["separated_collinear"][0]
    assert 2 * next(x[1] for x in records if x[0] == "2 2 2 2") == N
    assert C == extra["plane_conic"][0] == extra["transverse_conic"][0]
    first = 4 * (4 - B) + B
    assert first == 2 * e - B
    # Count all length-two marks on one plane by support.
    different = (e * e - first) // 2
    same_projection = (e - B) // 2
    tangent = 3 * e
    H2 = different * 2 + same_projection * 3 + tangent * 2 + B
    assert H2 == 2 * points(e, 2) + 4
    H11 = different * 4 + first * 3
    assert extra["one_vertical"] == (3 * H2 + H11 + 12, 1)
    assert extra["skew_marks_different"] == (2 * different, 1)
    # A length-two quotient at a point of a specified ramified fibre has
    # one semisimple quotient, projective directions and one extra vertical lift.
    for tangent_rank in (2, 3):
        H = (1, 1, tangent_rank)
        Q = (1, 2, 1 + tangent_rank + 1)
        assert Q[2] - H[2] - (Q[1] - H[1]) == 1
    prior = read(src / "octic_four.csv")
    for j, (defect, skew) in enumerate(((0, 0), (0, 0), (12, 3), (12 * e, 3 * e))):
        a = prior[j]
        assert int(a["regular"]) == -(6 - j) * primitive(2)[0, j]
        assert int(a["regular"]) + defect + skew == int(a["B"])
    return records


def run(dest, gv):
    X = "X8"
    src = folder(X)
    out = src if dest is None else dest / X
    out.mkdir(parents=True, exist_ok=True)
    contributions = data()
    counts = checks(src, contributions)
    B = sum(a * b for a, b in contributions.values())
    write(
        out / (STEM + "_marks.csv"),
        "partition Euler length_two length_four separated contribution",
        counts,
    )
    write(
        out / (STEM + "_pieces.csv"),
        "X degree loss locus base weight contribution",
        [(X, 4, 4, label, a, b, a * b) for label, (a, b) in contributions.items()],
    )
    write(
        out / (STEM + ".csv"),
        "X degree loss regular correction B",
        [(X, 4, 4, -2 * primitive(2)[0, 4], B + 2 * primitive(2)[0, 4], B)],
    )
    header = "X degree loss factor coefficient"
    write(out / (STEM + "_terms.csv"), header, [(X, 4, 4, "", B)])
    print(X, "fourth loss", B, "rank-three index", -10 * B - 2283495475748, flush=True)
    if gv:
        (row,) = (
            r
            for r in read(src / "dual_gv_curves.csv")
            if (r["degree"], r["loss"]) == ("4", "4")
        )
        assert row["status"] == "series" and B == int(row["B"])
        write(
            out / (STEM + "_checks.csv"),
            "X degree loss geometry series difference",
            [(X, 4, 4, B, row["B"], 0)],
        )
        write(out / (STEM + "_gv_terms.csv"), header, [])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--dest", type=Path)
    p.add_argument("--gv", action="store_true")
    a = p.parse_args()
    run(a.dest, a.gv)
