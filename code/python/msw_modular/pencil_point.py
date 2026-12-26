"""One finite quotient on the exceptional quintic pencil. See PENCIL_POINT.md."""

import argparse
from collections import Counter
from math import comb, floor
from pathlib import Path

# isort: off
from common import covers, key, lead, name, read, write
from cubic_commuting import exclusions
from cubic_lifts import charge, lines, m, MODELS
from incidence import start
from neutral_frames import factors
from restricted import folder


def pencil(out):
    k = 5
    NX = MODELS[k][2]
    lines_count = lines(k)
    w = 3 * m(k, 2) - (m(k, 3) - 4)
    y = 2 * NX
    c = 2
    assert (w, lines_count, y) == (14, 2875, -400)
    # The two marked incidences are projective lines of sections and
    # two-planes of sections, constrained by the same linear functional.
    a = w - 1
    info = []
    for j in (1, 2):
        normal = (y - c) * comb(a, j)
        exceptional = c * comb(w, j)
        total = normal + exceptional
        dim = 4 + j * (a - j)
        assert dim % 2 == 0
        # s in P^2, and a j-plane of linear factors in H^0(O_X(1)).
        zero = NX + 2
        live = 3 * NX - zero
        deleted = 2 * zero * comb(5, j) + live * (comb(5, j) + comb(4, j))
        info.append((j, dim, normal, exceptional, total, total - deleted, deleted))
    one, two = [t[4] for t in info]
    assert (one, two) == (-5198, -31174)
    shift = two - a * one
    assert shift == -comb(w, 2) * y
    assert comb(w, 2) - a * w == comb(a, 2) - a * a
    write(
        out / "pencil_point_incidence.csv",
        "columns dimension regular exceptional total open deleted",
        info,
    )
    return a, lines_count * shift


def solve(src, out, gv, width, shift):
    k, d, i = 5, 1, 5
    model = name(k)
    j0 = floor(start(k, 3, d))
    u = 3, d, j0 + i
    src_rows = {key(t): t for t in read(src / "dual_polar.csv")}
    assert not list(covers(k, *u))
    assert src_rows[u]["status"] == "input"
    B = factors(k, src, gv)
    for j in range(i):
        (lo, _, _, hi, var, _, _), _, _ = charge(k, d, j, B)
        assert not var and lo + hi == int(src_rows[3, d, j0 + j]["Omega"])
    (low, w, diff, high, var, _, _), parts, detail = charge(
        k, d, i, B, before_marked_correction=True
    )
    assert low == sum(t[-1] for t in parts)
    assert w == -width and high == w * diff
    assert var == ("" if gv else "b_14_5")
    ans = low + high + shift
    mult = w if var else 0
    tag = "pencil_point_gv" if gv else "pencil_point"
    write(
        out / f"{tag}.csv",
        "X r d j q_power loss parameter ordinary width difference_constant complementary_before_correction pencil_shift constant curve multiplier Omega",
        [
            (
                model,
                *u,
                lead(k, 3, d) + u[2],
                i,
                src_rows[u]["parameter"],
                low,
                w,
                diff,
                high,
                shift,
                ans,
                var,
                mult,
                ans if not var else "",
            )
        ],
    )
    write(
        out / f"{tag}_overlap.csv",
        "X r d j degree loss curve common points difference",
        [(model, *u, 3 * k - d, *z) for z in detail],
    )
    if not gv:
        write(
            out / "pencil_point_pairs.csv",
            "X r d j x y threshold loss_left width contribution",
            [(model, *u, *t) for t in parts],
        )
    print(model, u, ans, mult, var, flush=True)
    return ans, mult, B.get((14, 5))


def run(dest, gv):
    src = folder("X5")
    out = src if dest is None else dest / "X5"
    cases = list(exclusions(5, 1, 5))
    assert Counter(t[3] for t in cases) == {"dual": 22, "forward": 1, "reverse": 1}
    write(
        out / "pencil_point_profiles.csv",
        "X r d j allowance slopes dual_cost reason layers",
        (("X5", 3, 1, 7, *t) for t in cases),
    )
    width, shift = pencil(out)
    a, b, x = solve(src, out, False, width, shift)
    assert x is None
    if gv:
        c, q, x = solve(src, out, True, width, shift)
        assert q == 0 and c == a + b * x


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--dest", type=Path)
    p.add_argument("--gv", action="store_true")
    args = p.parse_args()
    run(args.dest, args.gv)
