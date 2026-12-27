"""Pencils with short residuals on quadrics and cubics. See RESIDUAL_PENCILS.md."""

import argparse
from collections import defaultdict
from math import ceil, comb
from pathlib import Path

# isort: off
from common import F, name, write
from incidence import P, sign, start
from lift import gap, m, tail
from minimal_surface import IMPOSSIBLE, avoid, semistable, surplus
from prefix_cuts import compare, support, tables, weights
from prefix_height import kernel, layers, obstruction
from projection import profiles, projection_test
from projection_height import possible
from quadric_cuts import bridge, width
from quadric_cuts_height import cubic, relations, small
from quadric_frames import top
from restricted import folder
from section_axes import sections
from surface_flags import factors, reverse, threshold

STEM = "residual_pencils"


def splits(k, n, a, e):
    """Include endpoints so the equal-slope cubic is tested separately."""
    for b in range(1, a):
        c = a - b
        cap = F(b * n, a) - F(k * b * c, 2)
        for x in range(1, int(cap) + 1):
            left = avoid(k, x, b, max(-1, e - n + x))
            right = avoid(k, n - x, c, max(-1, e - x))
            yield b, c, x, left, right, x == cap


def rule_out(k, n, v, logs):
    def prune(k, a, n, h, w):
        i = P(k, n) - v
        return relations(k, a, n, h, w, logs["layers"], i) or kernel(
            k, a, n, h, w, logs, i
        )

    return prune


def first_three(k, n, v, e, logs):
    """No first cubic with all plane residual degrees greater than e."""
    assert (k, n) in ((5, 16), (5, 17), (5, 18))
    g = n - 3 * k
    assert v <= semistable(k, n, 3) and 2 * g < 3 * k and g <= e and small(k, 3, 1, g)
    trial = [l + c * x + r for b, c, x, l, r, tie in splits(k, n, 3, e) if not tie]
    assert max(trial, default=v - 1) < v
    ok, count = possible(
        k,
        3,
        n,
        1,
        v,
        rank_three=True,
        commuting=True,
        unit=True,
        kernel=rule_out(k, n, v, logs),
    )
    assert not ok
    logs["short"].append(
        (
            name(k),
            n,
            P(k, n) - v,
            v,
            e,
            g,
            max(
                (
                    l + c * x + r
                    for b, c, x, l, r, tie in splits(k, n, 3, e)
                    if not tie and IMPOSSIBLE not in (l, r)
                ),
                default="",
            ),
            count,
        )
    )


def refine(k, n, v, b, x, q, right, logs):
    if (k, n, b, x) != (5, 38, 3, 18):
        return None
    assert q in (5, 8) and v - x - right == 31
    first_three(k, x, 31, q - 1, logs)
    return 30


def pencil(k, a, u, logs):
    n = a * a * k - u
    i = (P(k, n) - top(k, n)) if a == 2 else cubic(k, n)
    v = P(k, n) - i
    assert v == a * (n - u) + P(k, u)
    assert small(k, a, 0, u)
    if a == 2:
        assert 0 <= u < k
    else:
        assert 0 < u * 2 <= 3 * k
    if (k, a, u) in ((5, 3, 6), (5, 3, 7)):
        rows = profiles(k, a, u, start(k, a, u))
        assert len(rows) == {6: 7, 7: 14}[u]
        for w, h in rows:
            assert kernel(k, a, u, h, 8 * w, logs, 0)
    else:
        assert not projection_test(k, a, u, 0)
    h = m(k, a) - a * u + P(k, u)
    B = factors(k)[u, 0] if u else 1
    assert B and h > 1
    extra = sign(i) * B * comb(h, 2)
    logs["pencils"].append((name(k), n, i, a, u, P(k, u), B, h, sign(i), extra))
    return extra


def quadrics(k, logs):
    candidates = {}
    for t in range(k - 1, 0, -1):
        n = 4 * k - t
        e = (n - k - 1) // 2
        v = top(k, n)
        f = P(k, n) - v
        assert f == n - 2 * k
        assert all(reverse(k, n, i, e, ideal=True) for i in range(f))
        assert all(
            l + c * x + r < v for b, c, x, l, r, tie in splits(k, n, 2, e) if not tie
        )
        assert 8 * n - m(k, 8) + tail(k, n, 9, n) < v
        for a in range(3, 9):
            if avoid(k, n, a, e) >= v:
                assert a == 3
                first_three(k, n, v, e, logs)
        w = pencil(k, 2, t, logs)
        for i in range(f + 1):
            assert not bridge(k, n, i)
            candidates[n, i] = e, {}, w if i == f else 0, "passed"
    return candidates


def proper(k, a, n, h, w, logs, i):
    assert a == 4 and (k, n) in ((5, 38), (5, 39), (3, 23))
    terms = [z for z in logs["sections"] if z[3] == a]
    assert terms[0][-1] == "full" and all(z[-1] != "open" for z in terms)
    parts = [(z[5], z[6]) for z in terms if z[-1] == "one"]
    assert {s for s, x in parts} == {3}
    g = h[0][0]
    assert h[0][1] == g and w % 8 == 0
    B = surplus(h, 0) - w // 8
    action = ""
    if g == 2 and w == 8:
        assert h[1][1] == 0
        if k == 3:
            # Multiplication by the other linear coordinate stays in the first block.
            seq = list(layers(k, a, n, h, 1))
            assert seq and all(sum(z) == 12 for z in seq)
        action = "vanishing_at_point"
    else:
        assert k == 5
        r = n - 30
        assert P(k, n) - i == 75 + 2 * r + P(k, r) and gap(k, r) > 0
        for s, x in parts:
            if small(k, s, 2, x):
                continue
            assert x in (4, 5)
            upper = m(k, 1) + int(x == 5) + sections(k, r - x)
            if B > upper:
                continue
            if n == 39 and x == 4:
                assert B == upper == 9 and sections(k, 0) == 1
                # Four sections of a degree-five primitive force the unit twist.
                assert m(k, 4) + P(k, n) - i - 5 * n + 50 == 29
                assert m(k, 3) - P(k, 4) - 8 + m(k, 1) > 29
                action = "primitive_unit"
                continue
            assert n == 38 and g == 2 and w == 24 and B == upper == 7
            seq = [z for z in layers(k, a, n, h, 1) if not obstruction(k, z)]
            assert seq and all(z[1] == 3 for z in seq)
            action = "linear_relation"
        if not action:
            action = "section_bound"
    code = " ".join(f"{r}/{d}" for r, d in h)
    logs["proper"].append((name(k), n, i, a, w, code, B, action))
    return True


def cubics(k, logs):
    candidates = {}
    terms = []
    flags = []
    for u in range(k + 1, 3 * k // 2 + 1):
        n = 9 * k - u
        e = (n - k - 1) // 2
        i = cubic(k, n)
        v = P(k, n) - i
        if k == 5:
            ok, count = possible(
                k,
                4,
                n,
                1,
                v,
                rank_three=True,
                commuting=True,
                unit=True,
                kernel=rule_out(k, n, v, logs),
            )
            assert not ok
            logs["profiles"].append((name(k), n, i, 4, 1, v, "no_section", count))
        why, q = support(
            k, n, i, logs, linked=True, extra_test=proper, kernel_bound=refine
        )
        assert why == "passed" and q == n - 6 * k
        link = pencil(k, 3, u, logs)
        restore = 0
        found = []
        for b, c, x, l, r, tie in splits(k, n, 3, e):
            if l + c * x + r < v or x < q:
                continue
            if c == 1:
                l = min(l, avoid(k, x, b, q - 1))
            if l + c * x + r < v:
                continue
            assert l + c * x + r == v
            delta = ""
            if tie:
                assert (k, n) == (2, 15)
                # Three times the rank-normalized constant difference times b.
                delta = 3 * (m(k, b) + k * b * c * (b + c) // 2 + l + c * x) - b * (
                    m(k, 3) + v
                )
                assert (x, delta) in ((3, -4), (8, 4))
                if delta < 0:
                    logs["planes"].append(
                        (name(k), n, i, q, b, c, x, l, r, delta, "", "", "")
                    )
                    continue
            assert c == 1 and 4 * k - x in (0, u - k)
            found.append(x)
            assert l == top(k, x) and r == P(k, n - x)
            assert threshold(k, n, x) + P(k, x) - l == i
            assert ceil(F(x - k, 2)) <= q
            V = pencil(k, 2, 4 * k - x, logs)
            W = width(k, n, x, 0)
            restore += W * V
            logs["planes"].append((name(k), n, i, q, b, c, x, l, r, delta, W, V, W * V))
        assert found == [n - 4 * k, 4 * k]
        row = weights(k, n, i, terms, flags)
        logs["totals"].append((name(k), n, i, v, e, q, link, restore, restore + link))
        candidates[n, i] = e, row, link + restore, "passed"
    return candidates, terms, flags


def run(k, dest, gv):
    src = folder(name(k))
    out = src if dest is None else dest / name(k)
    out.mkdir(exist_ok=True, parents=True)
    logs = defaultdict(list)
    candidates = quadrics(k, logs)
    new, terms, flags = cubics(k, logs)
    candidates.update(new)
    for label, header in {
        "pencils": "X degree loss a residual genus_minus_one ground h sign pencil",
        "planes": "X degree loss q b c kernel_degree kernel_genus_minus_one plane_genus_minus_one equal_slope_difference width pencil contribution",
        "totals": "X degree loss genus_minus_one plane_cut q cubic quadric adjustment",
        "short": "X degree loss genus_minus_one plane_cut gain split_bound excluded",
        "proper": "X degree loss a slack rank_degree section_lower_bound exclusion",
    }.items():
        rows = list(dict.fromkeys(logs.pop(label, [])))
        if rows:
            write(out / f"{STEM}_{label}.csv", header, rows)
    tables(out, STEM, logs, terms, flags)
    compare(k, src, out, STEM, candidates, gv)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--k", type=int, choices=[2, 3, 5], nargs="+", default=[2, 3, 5])
    p.add_argument("--dest", type=Path)
    p.add_argument("--gv", action="store_true")
    args = p.parse_args()
    for k in args.k:
        run(k, args.dest, args.gv)
