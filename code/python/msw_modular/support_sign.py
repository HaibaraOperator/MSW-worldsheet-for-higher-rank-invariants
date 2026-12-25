"""Compare the intrinsic and curve-factor conventions for the quintic residual flags."""

import sys
from math import floor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "fixed_msw"))
from geometry import P, conics, lines, m, points, sign, start, support
from quintic_flags import conic_and_line, ordered_complement, plane_boundary, two_lines

from common import covers, key, read, write
from read_shared import folder


def audit(path, dest):
    k = 5
    h = {
        (int(x["d"]), int(x["j"])): int(x["Omega"])
        for x in read(path / "X5_r1_j1000.csv")
    }
    base = {key(t): t for t in read(path / "polar.csv")}
    n, c = lines(k), conics()
    cases = [(13, 3, 6), (17, 3, 7), (14, 4, 9), (18, 4, 9), (22, 4, 9)]
    out = []
    for d, i, first in cases:
        ell = min(d % 5, (-d) % 5)
        off = floor(start(k, 1, ell))
        L = m(k, 1) + P(k, d) - d
        l = L - i
        # Signed intrinsic contributions in the indicated dimensions.
        if d in (13, 14):
            f = sign(l) * 2 * l * n * c
            g = sign(10) * 35 * c if d == 13 else sign(13) * (3 * 35 - 1) * n
            raw = f + g
            assert raw == plane_boundary(10, i)
        elif d == 18:
            raw = sign(22) * 44 * n * c
            assert raw == conic_and_line(10)
        else:
            raw = sign(l + 1) * 3 * l * n * n
            assert raw == two_lines(10, i)
        reg = sum(
            points(-200, i - a) * sign(L - 1) * (L - a) * h[ell, off + a]
            for a in range(i + 1)
        )
        for r in range(first, 11):
            j = floor(start(k, r, d)) + i
            t = base[r, d, j]
            assert not list(covers(k, r, d, j))
            V = support(k, r, d)
            w = V - i
            assert w == int(t["chi"])
            other = ordered_complement(i) if (r, d) == (6, 13) else 0
            main = sign(V - 1) * w * reg + other
            old = main + sign(V - 1) * w * raw
            adjusted = main + sign(w - 1) * w * raw
            assert old == int(t["Omega"]) and ((adjusted == old) == (i % 2 == 0))
            out.append(
                [
                    "X5",
                    r,
                    d,
                    j,
                    t["q_power"],
                    i,
                    V,
                    w,
                    raw,
                    other,
                    sign(V - 1),
                    sign(w - 1),
                    old,
                    adjusted,
                    adjusted - old,
                ]
            )
    write(
        dest / "support_sign_audit.csv",
        "X r d j q_power loss V width intrinsic separate_matrix stored_sign fibre_sign stored_Omega fibre_Omega difference",
        out,
    )
    print(len(out), "rows,", sum(x[-1] != 0 for x in out), "sign-sensitive")


if __name__ == "__main__":
    import argparse

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--dest", type=Path, required=True)
    audit(folder("X5"), p.parse_args().dest)
