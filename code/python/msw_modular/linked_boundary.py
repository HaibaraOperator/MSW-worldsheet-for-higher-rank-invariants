"""One mark on a cubic pencil with empty or linear residual on X6 and X8."""

import argparse
from collections import defaultdict
from functools import partial
from math import comb
from pathlib import Path

# isort: off
from common import name, read, write
from charged import load
from dual_curves import atom, hyp, lin_sum, lin_value
from geometry import MODELS
from incidence import P, sign
from lift import m, tail
from minimal_surface import avoid
from near_quadric import exclude, quadratic_limit, splits as first_split
from prefix_cuts import tables, weights
from prefix_height import kernel
from projection import projection_test
from quadric_cuts import bridge, width
from quadric_cuts_height import cubic, entered, onset, relations, sharpen
from quadric_line_height import quartic
from residual_pencils import splits
from restricted import folder
from shared import curve
from surface_flags import reverse, threshold

STEM = "linked_boundary"
CASES = {2: (18,), 3: (26, 27)}


def support(k, n, logs, audit):
    i = cubic(k, n) + 1
    e = (n - k - 1) // 2
    v = P(k, n) - i
    u = 9 * k - n
    xs = entered(k, n, i)
    assert u in (0, 1) and v == 3 * (n - u) + P(k, u) - 1 and max(xs) == k
    assert k + 2 * max(xs) <= e and n - 2 * k > 4 * k
    q = quadratic_limit(n, v, k, e, k)
    assert q == 2 * k
    assert 10 * n - m(k, 10) + tail(k, n, 11, n) < v
    assert all(reverse(k, n, z, e, ideal=True) for z in range(onset(k, n, 0)))
    assert not projection_test(k, 3, u, 1) and not projection_test(k, 2, 0, 1)
    retained = []
    for b, c, x, l, r, tie in splits(k, n, 3, e):
        total = l + c * x + r
        if total < v:
            continue
        why = "quadric" if c == 2 else "two_planes"
        upper = ""
        if x >= q:
            if c == 1:
                l = min(l, avoid(k, x, b, q - 1))
            upper = l + c * x + r
            if upper >= v:
                if tie:
                    assert n == 9 * k and b == 1 and x == 2 * k
                    assert (
                        3 * (m(k, b) + 3 * k + l + c * x) - (m(k, 3) + v) == 1 - k < 0
                    )
                    why = "tie_below"
                else:
                    why = "pencil"
                    retained.append((b, c, x, l, r))
        logs["splits"].append((name(k), n, i, 3, b, c, x, total, q, why, upper))
    assert retained == [(2, 1, 4 * k, 8 * k, P(k, n - 4 * k))]
    assert threshold(k, n, 4 * k) + P(k, 4 * k) - 8 * k == i - 1

    def old(k, n, v, b):
        return quartic(k, n, v, b, logs["quartics"])

    def check(k, n, a, v, b, one_only):
        return sharpen(k, n, a, v, b, one_only, q, logs["sections"], weighted=True)

    def prune(k, a, n, h, w):
        return relations(k, a, n, h, w, logs["layers"], i) or kernel(
            k, a, n, h, w, logs, i
        )

    start = len(logs["prefix"])
    pos = len(audit)
    for a in range(4, 11):
        assert exclude(
            n,
            v,
            a,
            logs["splits"],
            logs["profiles"],
            k=k,
            e=e,
            through=k,
            quartic=old,
            kernel=prune,
            section_test=check,
            split_test=partial(first_split, first_piece=audit),
        )
    assert len(audit) > pos
    return (
        name(k),
        n,
        i,
        v,
        e,
        q,
        " ".join(map(str, xs)),
        len(logs["prefix"]) - start,
        len(audit) - pos,
    )


def reference(src, k, n, i, known):
    if (n, i) in known:
        return known[n, i]
    assert (k, n, i) == (3, 27, 55)
    B = next(
        int(t["B"])
        for t in read(src / "cubic_cap_gv.csv")
        if t["degree"] == "27" and t["loss"] == "54"
    )
    rules = {
        t["factor"]: int(t["coefficient"])
        for t in read(src / "gv_affine_terms.csv")
        if t["degree"] == "27" and t["loss"] == "55"
    }
    assert set(rules) == {"", "b_27_54"}
    return rules[""] + rules["b_27_54"] * B


def run(k, dest, gv):
    X = name(k)
    src = folder(X)
    out = dest / X if dest else src
    out.mkdir(exist_ok=True, parents=True)
    logs = defaultdict(list)
    audit, terms, flags, heights = [], [], [], []
    prepared = {}
    for n in CASES[k]:
        h = support(k, n, logs, audit)
        heights.append(h)
        prepared[n] = (h[2], h[4], weights(k, n, h[2], terms, flags, limit=k))
    tables(out, STEM, logs, terms, flags)
    write(
        out / "linked_boundary_height.csv",
        "X degree loss genus_minus_one plane_cut min_residual residuals prefixes refinements",
        heights,
    )
    write(
        out / "linked_boundary_kernel.csv",
        "X degree loss a b x previous_left semistable_left right target",
        audit,
    )
    e = MODELS[k][2]
    t = m(k, 2)
    predictions = {}
    for series in [False, True] if gv else [False]:
        known, rules = load(k, src, series)
        rows, eq = [], []
        for n, (i, cut, w) in prepared.items():
            u = 9 * k - n
            h = m(k, 3) - 3 * u + P(k, u)
            B = known[1, 0] if u else 1
            split = width(k, n, 4 * k, 0) * e * comb(t - 1, 2) + width(
                k, n, 4 * k, 1
            ) * comb(t, 2)
            link = sign(i - 1) * B * (e + 2 * u) * comb(h - 1, 2)
            H = hyp(k, n, i, cut, rules)
            Q = lin_sum((v, atom(z, rules)) for z, v in w.items())
            J = lin_sum((v, atom(z, rules)) for z, v in bridge(k, n, i).items())
            assert not (Q.keys() | J.keys()) - {None}
            result = lin_sum([(1, H), (1, Q), (1, J), (1, {None: split + link})])
            a = result[None]
            if not series:
                predictions[n] = result
                for z, v in sorted(result.items(), key=lambda t: t[0] or (-1, -1)):
                    assert z is None or z[0] <= cut
                    eq.append((X, n, i, curve(*z) if z else "", v))
                ref = diff = ""
            else:
                ref = reference(src, k, n, i, known)
                assert result == {None: lin_value(predictions[n], known)} == {None: ref}
                diff = a - ref
            rows.append(
                (
                    X,
                    n,
                    i,
                    u,
                    h,
                    B,
                    H.get(None, 0),
                    Q.get(None, 0),
                    J.get(None, 0),
                    split,
                    link,
                    a,
                    len(result) - 1,
                    a if len(result) == 1 else "",
                    ref,
                    diff,
                )
            )
            print(X, n, i, series, len(result) - 1, ref, flush=True)
        label = STEM + ("_gv" if series else "")
        write(
            out / (label + ".csv"),
            "X degree loss residual h residual_count plane_constant quadric nested split link constant unresolved B reference difference",
            rows,
        )
        if eq:
            write(
                out / "linked_boundary_terms.csv",
                "X degree loss factor coefficient",
                eq,
            )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--dest", type=Path)
    p.add_argument("--gv", action="store_true")
    a = p.parse_args()
    for k in CASES:
        run(k, a.dest, a.gv)
