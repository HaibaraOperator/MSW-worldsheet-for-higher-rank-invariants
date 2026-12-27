"""The residual graph above degree 3k, with at most one mark. See OUTER_GRAPH.md."""

import argparse
from collections import defaultdict
from math import comb
from pathlib import Path

# isort: off
from common import name, read, write
from surface_flags import parts
from geometry import lines, points
from neutral_frames import factors
from prefix_cuts import compare, tables, weights
from quadric_cuts import bridge
from quadric_cuts_height import entered, small
from quadric_frames import top, section
from quadric_interval import profile
from quadric_overlap import MODELS, P, avoid, m, reverse, semistable, sign, splits, tail
from restricted import folder

STEM = "outer_graph"


def support(k, n, j, logs):
    v = top(k, n) - j
    i = P(k, n) - v
    assert 2 <= j <= 3 and n == 3 * k + 1 and i == k + 1 + j
    assert v == 2 * m(k, 3) - 3 * m(k, 2) + 1 - j
    assert all(reverse(k, n, l, k, ideal=True) for l in range(k + 1))
    assert not bridge(k, n, i) and entered(k, n, i) == (0,)
    assert 8 * n - m(k, 8) + tail(k, n, 9, n) < v
    assert all(avoid(k, n, a, k) < v for a in range(4, 9))
    assert all(
        not tie and l + c * x + r < v
        for a in [2, 3]
        for b, c, x, l, r, tie in splits(k, n, a, k)
    )
    assert semistable(k, n, 3) >= v and small(k, 3, 1, 1)

    def keep(h, slack):
        if h[0] == (3, 0):
            assert slack == 8 * (j - 2)
            return "square"
        assert k in (3, 5) and j == 3 and h[0] == (2, 0) and not slack
        return "two_sections_assumed_restored"

    profile(k, 3, n, v, 1, logs, "first_cubic", keep)
    nlists = sum(1 for r in logs["exception"] if r[2] == i)
    assert nlists == 2 + (j - 2) * {2: 0, 3: 3, 5: 1}[k]
    return v


def chart(k, logs):
    X = name(k)
    N = lines(k)
    e = MODELS[k][2]
    n = 3 * k + 1
    w = 3 * m(k, 1) - 4
    b = comb(w, 2)
    c = comb(w - 1, 2)
    # Virtual target ranks. No external series enters this list.
    v = 0 if k == 5 else (4 if k == 2 else e)
    values = [
        (2, "quadratic", 1, b),
        (3, "marked_off_graph", e - 2, 3 * c),
        (3, "marked_graph", 2, 4 * c),
        (3, "point_reduction", -e, b),
        (3, "cubic_hyperplanes", 4 - 2, c),
    ]
    if v:
        values.append((3, "vertical", v, 3 * (w - 1)))
    out = defaultdict(int)
    for j, label, size, count in values:
        z = N * sign(k + 1) * size * count
        logs["pieces"].append(
            (X, n, k + 1 + j, w, label, size, count, sign(k + 1) * N, z)
        )
        out[j] += z
    return out


def run(k, dest, gv):
    X = name(k)
    src = folder(X)
    out = src if dest is None else dest / X
    out.mkdir(parents=True, exist_ok=True)
    logs = defaultdict(list)
    A = factors(k, src, False)
    n = 3 * k + 1
    t = k - 1
    f = k + 1
    e = MODELS[k][2]
    terms, flags = [], []
    candidates = {}
    add = chart(k, logs)
    for j in (2, 3):
        i = f + j
        b = support(k, n, j, logs)
        width = m(k, 2) - 2 * t + P(k, t) - j
        one, detail = section(k, n, j)
        assert detail[6] == width
        row = weights(k, n, i, terms, flags, limit=0)
        assert row == {(0, 0): one}
        marked = sum(A[t, r] * points(e, j - r) for r in range(j + 1))
        subtraction = sign(f) * comb(width + 1, 2) * marked
        logs["balance"].append(
            (
                X,
                n,
                i,
                b,
                t,
                j,
                width,
                one,
                marked,
                subtraction,
                one - subtraction,
                add[j],
                one - subtraction + add[j],
            )
        )
        if k == 3 and j == 3:
            # The sextic still has extra two-section possibilities. This trial
            # is kept out of both substitution tables, including without --gv.
            H = sum(r[-1] for r in parts(k, n, i, k, A))
            trial = H + one - subtraction + add[j]
            series = delta = ""
            if gv:
                (series,) = (
                    int(a["B"])
                    for a in read(src / "dual_gv_curves.csv")
                    if (a["degree"], a["loss"], a["status"])
                    == (str(n), str(i), "series")
                )
                delta = series - trial
                assert delta and delta % lines(k) == 0
            write(
                out / (STEM + "_trial.csv"),
                "X degree loss plane trial series series_minus_trial status",
                [(X, n, i, H, trial, series, delta, "excluded")],
            )
            continue
        candidates[n, i] = k, row, add[j] - subtraction, "passed"
    for tag, header in {
        "pieces": "X degree loss W locus euler flags signed_graphs contribution",
        "balance": "X degree loss genus_minus_one residual extra virtual sections marked subtraction quadric_net cubic total",
        "exception": "X degree loss a twist slack rank_degree chart",
    }.items():
        write(out / (STEM + "_" + tag + ".csv"), header, logs.pop(tag))
    tables(out, STEM, logs, terms, flags)
    compare(k, src, out, STEM, candidates, gv)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--dest", type=Path)
    p.add_argument("--gv", action="store_true")
    args = p.parse_args()
    for k in (2, 3, 5):
        run(k, args.dest, args.gv)
