"""Cross-check the rank-seven boundary with the polynomial and GV assignments."""

import argparse
from collections import Counter
from math import comb
from pathlib import Path

# isort: off
from common import F, key, name, read
from incidence import P
from geometry import MODELS, m, sign
from restricted import folder
from read_dual import pieces


def run(k, src):
    frame = {key(t): t for t in read(src / "septic_frame.csv")}
    old = {key(t): t for t in read(src / "twist_gv_review.csv")}
    values = {key(t): t for t in read(src / "septic_gv.csv")}
    maps = {key(t): t for t in read(src / "septic_maps.csv")}
    C = {key(t): t for t in read(src / "combined_polar.csv")}
    B = {key(t): t for t in read(src / "combined_gv_polar.csv")}
    assert (
        frame.keys()
        == old.keys()
        == values.keys()
        == maps.keys()
        == {uid for uid, t in C.items() if t["source"] == "septic_frame"}
        == {uid for uid, t in B.items() if t["source"] == "septic_frame"}
    )
    P0 = read(src / "septic_pencils.csv")
    hist = read(src / "combined_review_terms.csv")
    data = list(pieces(src, 10, "combined", folder(name(k))))
    h, s, g, z = (m(k, a) for a in range(1, 5))
    for uid, t in frame.items():
        j = int(t["mark"])
        r, d, _grade = uid
        assert (r, d) == (7, 2 * k)
        M = maps[uid]
        assert int(M["n"]) == 9 * k and int(M["M"]) == 27 * k - j
        assert int(M["first_upper"]) == int(M["second_upper"]) == 27 * k
        assert all(
            2 * P(k, x) < p * x
            for a, p in [("pole", 5), ("dual_pole", 4)]
            for x in range(1, int(M[a]) + 1)
        )
        a, b = F(M["u"]), F(M["Q"])
        assert b == a * a - 18 and b > (a % 1) * (-a % 1)
        assert 2 * int(M["n"]) * a < 3 * int(M["M"])
        assert 9 * b < a * a <= 25 * b
        assert int(t["width"]) == 2 * z - h
        # Direct column/row decomposition by dimension of the common divisor.
        A = h * (s - h)
        Y = s * (g - h)
        T1, T2 = comb(h, 2), comb(s, 2)
        D = A * T2 + (Y - h * A) * T1
        L = 2 * z - h
        total = (g - 1) ** 2 * (L - 1) if j else comb(g, 2) * L
        if j:
            A1 = (h - 1) * (s - h - 1)
            Y1 = (s - 1) * (g - h - 1)
            # Rank-one evaluation removes one covector. Rank zero removes two.
            singles = (A - A1) * (T2 - comb(s - 1, 2) - T1 + comb(h - 1, 2)) + (
                Y - Y1
            ) * (T1 - comb(h - 1, 2))
            D = 2 * D - singles
        assert (int(t["open"]), int(t["deleted"]), int(t["restored"])) == (
            total - D,
            D,
            total,
        )
        e = MODELS[k][2] if j else 1
        S = sign(h + 1) * e
        assert int(t["open_index"]) == S * (total - D)
        delta = int(t["delta_Omega"])
        assert delta == total * S and int(t["flag_delta"]) == S * D
        pencils = [row for row in P0 if key(row) == uid]
        assert len(pencils) == (8 if j else 2)
        assert sum(int(v["contribution"]) for v in pencils) == D
        for row in pencils:
            multiplicity = int(row["columns"]) * int(row["rows"])
            change = 1 + int(bool(int(row["point_column"]) or int(row["point_row"])))
            assert int(row["lifted_tensor"]) - int(row["old_tensor"]) == change
            assert int(row["contribution"]) == change * multiplicity
        value = int(old[uid]["Omega"])
        new = values[uid]
        assert int(new["earlier"]) == value and int(new["open_only"]) == value + S * (
            total - D
        )
        assert (
            int(new["Omega"])
            == int(new["bar_Omega"])
            == value + delta
            == int(B[uid]["Omega"])
        )
        assert C[uid]["status"] == "polynomial" and B[uid]["status"] == "numeric"
        assert C[uid]["multicover"] == B[uid]["multicover"] == "0"
        p = Counter()
        for rows, mul in ((hist, -1), (data, 1)):
            for v in rows:
                if key(v) == uid:
                    p[v["left"], v["right"]] += mul * int(v["coefficient"])
        assert p == Counter({("", ""): delta})
        print(name(k), uid, delta, value + delta, flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--dest", type=Path)
    args = ap.parse_args()
    for k in (2, 3, 5):
        run(k, folder(name(k)) if args.dest is None else args.dest / name(k))
