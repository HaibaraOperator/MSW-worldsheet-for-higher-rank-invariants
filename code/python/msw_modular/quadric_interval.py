"""Marked pencils and unique quadric presentations. See QUADRIC_INTERVAL.md."""

import argparse
from collections import defaultdict
from math import comb
from pathlib import Path

# isort: off
from common import name, write
from incidence import sign
from bounds import refined_ch2
from geometry import MODELS
from hyperplane_rank2 import full_section
from lift import m, P, tail
from minimal_surface import avoid, semistable, surplus
from near_quadric import exclude, quadratic_limit, splits as basic_splits
from neutral_frames import factors
from prefix_cuts import compare, tables, weights
from prefix_height import layers, obstruction, reverse as dual
from projection_height import possible
from quadric_cuts import bridge
from quadric_cuts_height import entered, small
from quadric_frames import top
from residual_pencils import splits, rule_out
from restricted import folder
from section_axes import sections
from surface_flags import reverse

STEM = "quadric_interval"
# Positive offsets count degrees from 4k. Each value specifies the last extra loss tested.
RANGE = {2: (0, 1, 1), 3: (0, 1, 2, 2, 1), 5: (0, 0, 1, 2, 3, 3, 3, 3, 3)}


def profile(k, a, n, v, twist, logs, method, last=None, one=False):
    def filter_(k, a, n, h, w):
        if rule_out(k, n, v, logs)(k, a, n, h, w):
            return True
        if last is None:
            return False
        how = last(h, w)
        if not how:
            return False
        code = " ".join(f"{r}/{d}" for r, d in h)
        logs["exception"].append((name(k), n, P(k, n) - v, a, twist, w, code, how))
        return True

    ok, count = possible(
        k,
        a,
        n,
        twist,
        v,
        rank_three=True,
        commuting=True,
        unit=True,
        one_only=one,
        kernel=filter_,
    )
    logs["profiles"].append((name(k), n, P(k, n) - v, a, twist, v, method, count))
    assert not ok, (k, n, a, v, twist, method)


def mark_limit(k, n, v, e, logs):
    for a in range(3, 9):
        if avoid(k, n, a, e) < v:
            continue
        assert all(
            l + c * x + r < v for b, c, x, l, r, tie in splits(k, n, a, e) if not tie
        )
        if semistable(k, n, a) < v:
            continue
        g = n - k * a
        assert 0 <= g <= e and 2 * g < k * a
        if not small(k, a, 1, g):
            assert (k, a, g) == (5, 3, 5) and small(k, a, 1, g - 1)
            assert semistable(k, n, a) - 6 * k - g < P(k, g)

        def last(h, w, a=a):
            assert (k, n, a) == (5, 19, 3) and not w
            assert dual(h, a + 3)[:2] == ((2, -4), (3, -9))
            return "dual_pair"

        profile(k, a, n, v, 1, logs, "short_plane", last)
    assert 8 * n - m(k, 8) + tail(k, n, 9, n) < v


def marked(k, src, logs):
    A = factors(k, src, False)
    euler = MODELS[k][2]
    points = (
        1,
        euler,
        euler * (euler + 5) // 2,
        euler * (euler * euler + 15 * euler + 20) // 6,
    )
    candidates = {}
    for t in range(k):
        n = 4 * k - t
        e = (n - k - 1) // 2
        f = n - 2 * k
        h = m(k, 2) - 2 * t + P(k, t)
        assert f == P(k, n) - top(k, n)
        for j in range(1, 5):
            if not full_section(k, t, j):
                break
            assert j <= 3 and j + t <= k and (k == 5 or j + t <= k - 1)
            assert t <= 2 and (k == 5 or t <= 1)
            v = top(k, n) - j
            assert all(reverse(k, n, i, e, ideal=True) for i in range(f))
            assert not bridge(k, n, f + j)
            mark_limit(k, n, v, e, logs)
            assert all(
                l + c * x + r < v
                for b, c, x, l, r, tie in splits(k, n, 2, e)
                if not tie
            )
            coefficient = 0
            for z in range(j + 1):
                projective = comb(h - j, 2)
                value = sign(f) * A[t, z] * points[j - z] * projective
                logs["marks"].append(
                    (
                        name(k),
                        n,
                        f + j,
                        t,
                        j,
                        z,
                        A[t, z],
                        j - z,
                        points[j - z],
                        h - j,
                        projective,
                        sign(f),
                        value,
                    )
                )
                coefficient += value
            candidates[n, f + j] = e, {}, coefficient, "passed"
    return candidates


def small_first(k, g, required, e):
    z = g - 2 * k
    if not 0 <= z < k or z > e:
        return False
    if any(
        l + c * x + r >= required
        for b, c, x, l, r, tie in splits(k, g, 2, e)
        if not tie
    ):
        return False
    j = top(k, g) - required
    return j < 0 or full_section(k, z, j)


def split_test(n, a, v, detail, k, e, t, refine):
    if a != 3:
        return basic_splits(n, a, v, detail, k, e, t, refine)
    q = quadratic_limit(n, v, k, e, t)
    for b, c, x, l, r, tie in splits(k, n, 3, e):
        original = l + c * x + r
        if tie or original < v:
            continue
        cap = ""
        if x < q:
            why = "two_planes" if c == 1 else "quadric"
        elif c == 1:
            cap = min(l, avoid(k, x, b, q - 1)) + x + r
            why = "two_planes"
            if cap >= v:
                assert small_first(k, x, v - x - r, q - 1), (k, n, v, x, q, r)
                why = "short_kernel"
                cap = v - 1
        else:
            assert n == 4 * k + x and x in (1, 2) and q == x and t == 0
            assert original == v and l == P(k, x) and r == 8 * k
            assert e - x >= k and not any(
                ll + cc * y + rr >= r
                for bb, cc, y, ll, rr, equal in splits(k, 4 * k, 2, e - x)
                if not equal
            )
            why = "pencil_relation"
            cap = v - 1
        detail.append((name(k), n, P(k, n) - v, a, b, c, x, original, q, why, cap))
    return True


def lifts(k, a, n, v, q, logs):
    e = (n - k - 1) // 2
    g = n - k * a
    i = P(k, n) - v
    if k == 5 and a == 4 and n in (26, 27, 28, 29):
        assert 2 * g < k * a and g <= e and small(k, a, 1, g)
        return 1, False
    if a != 3 or n not in (11, 16, 26, 27, 28):
        return None
    required = v - 6 * k - g
    h = (g - k - 1) // 2
    if not (
        h < q
        and small(k, a, 2, h)
        and avoid(k, g, 3, h) < required
        and 3 * g - m(k, 3) + tail(k, g, 4, g) < required
        and small_first(k, g, required, h)
    ):
        return None
    assert g < 3 * k
    for x in range((2 * g - 3 * k) // 3 + 1):
        if not small(k, 2, 0, x):
            return None
    logs["lifts"].append((name(k), n, i, g, required, h, q))
    return 2, True


def evaluation(n, h, w):
    # Evaluate four independent sections of D, one of them the unit.
    assert n in (27, 28) and surplus(h, 0) - w // 8 >= 4
    assert 40 - n > max(
        5 * refined_ch2(5, 4, -4), 5 * (refined_ch2(5, 3, -2) + refined_ch2(5, 1, -2))
    )
    assert n < 30
    assert 3 * (2 * (n - 20) - 20) < -8
    assert small(5, 4, 1, n - 19) and n - 19 <= (n - 6) // 2
    return "four_sections"


def cubic_section(k, n, v, q, h, w, logs):
    if k == 3:
        assert n == 16 and w == 8 and h[:2] == ((2, 2), (1, 0))
        seq = list(layers(k, 3, n, h, 1))
        assert seq and all(sum(L) == 9 for L in seq)
        return "weighted_pair"
    assert k == 5
    if h[0] == (2, 2):
        assert h[1][1] == 0
        seq = [z for z in layers(k, 3, n, h, 1) if not obstruction(k, z)]
        if seq and all(z[1] <= 3 for z in seq):
            return "linear_relation"
        assert w == 8
        return "vanishing_at_point"
    assert n == 27 and h[:3] == ((1, 1), (5, 0), (2, -2)) and w == 0
    assert surplus(h, 0) == 8 and q >= 5
    for x in range(3):
        assert small(k, 2, 2, x) and sections(k, 7 - x) == 4
    return "three_relations"


def high(k, n, i, logs):
    v = P(k, n) - i
    e = (n - k - 1) // 2
    f = P(k, n) - top(k, n)
    candidates = entered(k, n, i)
    assert 0 in candidates and all(reverse(k, n, j, e, ideal=True) for j in range(f))
    if n - 4 * k in (1, 2) and i == f:
        t = 0
    else:
        t = max(candidates)
    assert n - 2 * t > 4 * k and k + 2 * t <= e and t <= 5
    q = quadratic_limit(n, v, k, e, t)
    assert 10 * n - m(k, 10) + tail(k, n, 11, n) < v
    for a in range(3, 11):
        if avoid(k, n, a, e) < v:
            continue
        assert split_test(n, a, v, logs["splits"], k, e, t, None)
        if semistable(k, n, a) < v:
            continue
        z = lifts(k, a, n, v, q, logs)
        if z is None:
            assert exclude(
                n,
                v,
                a,
                [],
                logs["profiles"],
                k=k,
                e=e,
                through=t,
                kernel=rule_out(k, n, v, logs),
                split_test=split_test,
            ), (k, n, i, a)
            continue
        b, one = z
        if b == 2:
            profile(k, a, n, v, 1, logs, "no_section")

        def last(h, w, a=a):
            if a == 3:
                return cubic_section(k, n, v, q, h, w, logs)
            return evaluation(n, h, w)

        profile(k, a, n, v, b, logs, "one_section" if one else "short_plane", last, one)
    logs["height"].append(
        (name(k), n, i, v, e, q, " ".join(str(x) for x in candidates if x <= t))
    )
    return t


def run(k, dest, gv):
    X = name(k)
    src = folder(X)
    out = src if dest is None else dest / X
    out.mkdir(exist_ok=True, parents=True)
    logs = defaultdict(list)
    terms = []
    flags = []
    candidates = marked(k, src, logs)
    print(X, "marked", len(candidates), flush=True)
    for delta, end in enumerate(RANGE[k], 1):
        n = 4 * k + delta
        e = (n - k - 1) // 2
        f = P(k, n) - top(k, n)
        for j in range(end + 1):
            t = high(k, n, f + j, logs)
            row = weights(k, n, f + j, terms, flags, limit=t)
            candidates[n, f + j] = e, row, 0, "passed"
        print(X, n, "through", f + end, flush=True)
    for tag, header in {
        "height": "X degree loss genus_minus_one plane_cut q short_residuals",
        "marks": "X degree loss residual extra residual_loss B point_count point_Euler quadrics pencil_Euler sign contribution",
        "lifts": "X degree loss degree_W minimum_genus_minus_one_W plane_cut_W q",
        "exception": "X degree loss a twist slack rank_degree exclusion",
    }.items():
        rows = logs.pop(tag, [])
        if rows:
            write(out / f"{STEM}_{tag}.csv", header, rows)
    tables(out, STEM, logs, terms, flags)
    compare(k, src, out, STEM, candidates, gv)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--k", type=int, nargs="+", choices=[2, 3, 5], default=[2, 3, 5])
    p.add_argument("--dest", type=Path)
    p.add_argument("--gv", action="store_true")
    a = p.parse_args()
    for k in a.k:
        run(k, a.dest, a.gv)
