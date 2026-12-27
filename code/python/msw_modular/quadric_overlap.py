"""Correct one-quadric section counts on the locus of pencils. See QUADRIC_OVERLAP.md."""

import argparse
from collections import defaultdict
from math import comb
from pathlib import Path

# isort: off
from common import name, write
from hyperplane_rank2 import full_section
from incidence import MODELS, sign
from lift import P, m, tail
from minimal_surface import avoid, semistable
from neutral_frames import factors
from prefix_cuts import compare, tables, weights
from prefix_height import layers, obstruction
from projection import reverse as dual
from quadric_cuts import bridge
from quadric_cuts_height import entered, small
from quadric_frames import top, section
from quadric_interval import profile
from residual_pencils import splits
from restricted import folder
from surface_flags import reverse

STEM = "quadric_overlap"
THROUGH = {2: (3, 1), 3: (4, 2, 1), 5: (4, 3, 2, 1, 1)}


def special(k, n, v, h, w):
    """Numerical conditions in the exceptional cases of the cubic exclusion."""
    if k == 3:
        assert (n, v, w) == (11, 17, 0)
        assert h == ((3, 0), (1, -1), (2, -4), (1, -3), (2, -8))
        assert m(k, 3) + v - 3 * n == 8
        return "sextic_degree_two"
    assert k == 5
    if n == 19:
        assert (v, w) == (32, 8)
        assert h == ((4, 0), (3, -3), (3, -6), (3, -9), (2, -8))
        assert 2 * n < 8 * k and 4 * m(k, 1) - 15 == 5 and 4 * m(k, 2) - 36 < 25
        return "four_generators"
    assert n in (17, 18) and not w
    other = dual(h, 6)
    if other[0] == (2, -4):
        assert other[1][0] * (-3) == other[1][1]
        return "dual_pair"
    assert (n, v) == (18, 29)
    assert h == ((3, 0), (4, -4), (2, -4), (4, -12), (2, -7))
    tests = [L for L in layers(k, 3, n, h, 1) if not obstruction(k, L)]
    assert tests and all(L[:2] == (3, 3) for L in tests)
    assert 3 * m(k, 1) - (m(k, 3) + v - 3 * n) == 5
    assert P(k, 3) == 0 and all(P(k, t) < 0 for t in (1, 2))
    return "three_columns"


def support(k, n, j, logs):
    e = (n - k - 1) // 2
    f = n - 2 * k
    v = top(k, n) - j
    i = f + j
    assert i == P(k, n) - v and e >= k and 3 * k < n <= 4 * k
    assert all(reverse(k, n, l, e, ideal=True) for l in range(f))
    assert not bridge(k, n, i)
    assert 8 * n - m(k, 8) + tail(k, n, 9, n) < v
    xs = entered(k, n, i)
    assert xs == (0,) or (xs == (0, 1) and k == 5 and n in (19, 20))
    for a in range(2, 9):
        if avoid(k, n, a, e) < v:
            continue
        for b, c, x, l, r, tie in splits(k, n, a, e):
            if tie or l + c * x + r < v:
                continue
            assert (k, a, b, c, x) == (5, 3, 1, 2, 1) and n in (19, 20)
            assert (
                l + c * x + r == v
                and r == top(k, n - x)
                and full_section(k, 4 * k - n + x, 0)
            )
            assert n - x > 3 * k and e - x >= k
            logs["line"].append((name(k), n, i, x, l, n - x, r, 4 * k - n + x))
        if a == 2 or semistable(k, n, a) < v:
            continue
        g = n - k * a
        assert a in (3, 4) and 0 <= g <= e and 2 * g < k * a
        if not small(k, a, 1, g):
            assert a == 3 and g == k and small(k, 3, 1, g - 1)
            assert semistable(k, n, 3) - 6 * k - g < P(k, g)

        def last(h, w, a=a):
            assert a == 3
            return special(k, n, v, h, w)

        profile(k, a, n, v, 1, logs, "first_surface", last)
    logs["height"].append((name(k), n, i, v, e, " ".join(map(str, xs))))
    return e


def points(e):
    """Logarithmic derivative of the Hilbert scheme point factor."""
    p = [1]
    for j in range(1, 5):
        c = e * sum(
            p[j - a] * sum(d * d for d in range(1, a + 1) if a % d == 0)
            for a in range(1, j + 1)
        )
        assert not c % j
        p.append(c // j)
    return p


def run(k, dest, gv):
    X = name(k)
    src = folder(X)
    out = src if dest is None else dest / X
    out.mkdir(parents=True, exist_ok=True)
    A = factors(k, src, False)
    p = points(MODELS[k][2])
    logs = defaultdict(list)
    terms = []
    flags = []
    candidates = {}
    for t, end in enumerate(THROUGH[k]):
        n = 4 * k - t
        f = n - 2 * k
        assert small(k, 2, 0, t)
        for j in range(end + 1):
            i = f + j
            width = m(k, 2) - 2 * t + P(k, t) - j
            one, row = section(k, n, j)
            assert row[6] == width and width >= 2
            lower = not j or full_section(k, t, j)
            marked = 0
            for r in range(j + 1):
                val = A[t, r] * p[j - r]
                marked += val
                logs["marks"].append((X, n, i, t, j, r, A[t, r], j - r, p[j - r], val))
            correction = sign(f) * comb(width + 1, 2) * marked
            pencil = sign(f) * comb(width, 2) * marked
            if lower:
                assert one - correction == pencil
            else:
                e = support(k, n, j, logs)
                row = weights(k, n, i, terms, flags, limit=0)
                assert row == {(0, 0): one}
                candidates[n, i] = e, row, -correction, "passed"
            logs["balance"].append(
                (
                    X,
                    n,
                    i,
                    t,
                    j,
                    width,
                    one,
                    marked,
                    correction,
                    one - correction,
                    pencil,
                    one - correction - pencil,
                    "control" if lower else "new",
                )
            )
    for tag, header in {
        "marks": "X degree loss residual extra residual_loss B point_count point_Euler contribution",
        "balance": "X degree loss residual extra virtual sections marked subtraction total ordinary difference status",
        "height": "X degree loss genus_minus_one plane_cut allowed_residuals",
        "line": "X degree loss line_degree line_bound quotient_degree quotient_bound linked_degree",
        "exception": "X degree loss a twist slack rank_degree exclusion",
    }.items():
        rows = logs.pop(tag, [])
        if rows:
            write(out / f"{STEM}_{tag}.csv", header, rows)
    tables(out, STEM, logs, terms, flags)
    compare(k, src, out, STEM, candidates, gv)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--dest", type=Path)
    p.add_argument("--gv", action="store_true")
    a = p.parse_args()
    for k in (2, 3, 5):
        run(k, a.dest, a.gv)
