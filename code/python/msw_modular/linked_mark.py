"""A point on the residual cubic pencil at degree 8k. See LINKED_MARK.md."""

import argparse
from collections import defaultdict
from math import comb
from pathlib import Path

# isort: off
from common import F, name, write
from charged import load
from dual_curves import atom, hyp, lin_sum, lin_value
from geometry import MODELS
from incidence import P
from lift import m, tail
from minimal_surface import avoid
from near_quadric import exclude, quadratic_limit
from prefix_cuts import tables, weights
from prefix_height import kernel, layers, obstruction
from projection import projection_test
from quadric_cuts import bridge, width
from quadric_cuts_height import cubic, entered, onset, relations, sharpen
from quadric_line_height import quartic
from residual_pencils import splits
from restricted import folder
from shared import curve
from surface_flags import reverse, threshold

STEM = "linked_mark"


def support(k, logs, special):
    n = 8 * k
    i = 14 * k + 1
    e = (n - k - 1) // 2
    v = P(k, n) - i
    xs = entered(k, n, i)
    assert i == cubic(k, n) + 1 and v == 22 * k - 1 and max(xs) == k
    assert k + 2 * max(xs) <= e and n - 2 * k > 4 * k
    q = quadratic_limit(n, v, k, e, k)
    assert q == 2 * k
    assert 10 * n - m(k, 10) + tail(k, n, 11, n) < v
    assert all(reverse(k, n, z, e, ideal=True) for z in range(onset(k, n, 0)))
    assert not projection_test(k, 3, k, 1) and not projection_test(k, 2, 0, 1)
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
                why = "pencil"
                retained.append((b, c, x, l, r, tie))
        logs["splits"].append((name(k), n, i, 3, b, c, x, total, q, why, upper))
    assert retained == [(2, 1, 4 * k, 8 * k, 10 * k, False)]
    assert threshold(k, n, 4 * k) + P(k, 4 * k) - 8 * k == i - 1
    assert F(4 * k - k, 2) < q

    def old(k, n, v, b):
        return quartic(k, n, v, b, logs["quartics"])

    def check(k, n, a, v, b, one_only):
        return sharpen(k, n, a, v, b, one_only, q, logs["sections"], weighted=True)

    def prune(k, a, n, h, w):
        if relations(k, a, n, h, w, logs["layers"], i) or kernel(
            k, a, n, h, w, logs, i
        ):
            return True
        assert (k, n, a) == (5, 40, 4)
        L = [z for z in logs["sections"] if z[3] == 4]
        assert L[0][-1] == "full" and all(z[-1] != "open" for z in L)
        assert {z[5] for z in L if z[-1] == "one"} == {2, 3}
        assert (h[:2], w) in ((((3, 3), (3, 0)), 16), (((2, 2), (5, 0)), 8))
        admissible = 0
        for H in sorted(layers(k, a, n, h, 1)):
            if obstruction(k, H):
                why = "invariant"
            else:
                admissible += 1
                assert H[1:3] == (3, 4) and sum(H) == 20
                why = "line" if h[0][0] == 3 else "point"
            special.append(
                (
                    name(k),
                    n,
                    i,
                    a,
                    w,
                    " ".join(f"{r}/{p}" for r, p in h),
                    " ".join(map(str, H)),
                    why,
                )
            )
        assert admissible == 4 - h[0][0]
        return True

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
        )
    assert len(special) == (11 if k == 5 else 0)
    return (
        name(k),
        n,
        i,
        v,
        e,
        q,
        " ".join(map(str, xs)),
        len(logs["prefix"]),
        len(special),
    )


def incidence(k):
    n = 8 * k
    s, t, h = m(k, 1), m(k, 2), m(k, 3) - 2 * k
    e = MODELS[k][2]
    G, A = comb(s, 2), comb(s - 1, 2)
    p = comb(h - 1, 2)
    interior = comb(h, 2) - 1 + comb(h - 2, 2)
    assert interior == 2 * p
    W0, W1 = [width(k, n, 4 * k, z) for z in (0, 1)]
    ground = comb(t, 2)
    marked = e * comb(t - 1, 2)
    J2 = W0 * marked + W1 * ground
    J3 = e * ((G - A) * p + A * interior)
    return (
        name(k),
        n,
        14 * k + 1,
        s,
        t,
        h,
        e,
        G,
        A,
        p,
        interior,
        W0,
        W1,
        ground,
        marked,
        J2,
        J3,
    )


def run(k, dest, gv):
    X = name(k)
    src = folder(X)
    out = dest / X if dest else src
    out.mkdir(exist_ok=True, parents=True)
    n = 8 * k
    i = 14 * k + 1
    logs = defaultdict(list)
    special, terms, flags = [], [], []
    header = support(k, logs, special)
    w = weights(k, n, i, terms, flags, limit=k)
    tables(out, STEM, logs, terms, flags)
    write(
        out / "linked_mark_height.csv",
        "X degree loss genus_minus_one plane_cut min_residual residuals prefixes extra_vectors",
        [header],
    )
    if special:
        write(
            out / "linked_mark_special.csv",
            "X degree loss a slack profile layers reason",
            special,
        )
    data = incidence(k)
    write(
        out / "linked_mark_incidence.csv",
        "X degree loss s t h e bases through_point outside inside width_0 width_1 ground_quadric marked_quadric split link",
        [data],
    )
    for series in [False, True] if gv else [False]:
        known, rules = load(k, src, series)
        H = hyp(k, n, i, header[4], rules)
        Q = lin_sum((v, atom(z, rules)) for z, v in w.items())
        J = lin_sum((v, atom(z, rules)) for z, v in bridge(k, n, i).items())
        assert not (Q.keys() | J.keys()) - {None}
        row = lin_sum([(1, H), (1, Q), (1, J), (1, {None: sum(data[-2:])})])
        if not series:
            geom = row
        else:
            assert row == {None: lin_value(geom, known)}
        label = STEM + ("_gv" if series else "")
        a = row.get(None, 0)
        count = len(row.keys() - {None})
        ref = known.get((n, i))
        if ref is not None:
            assert k != 5 and series and ref == a
        else:
            assert not series or k == 5
            eq = []
            for z, v in sorted(row.items(), key=lambda t: t[0] or (-1, -1)):
                assert z is None or z[0] <= header[4]
                eq.append((X, n, i, curve(*z) if z else "", v))
            write(out / (label + "_terms.csv"), "X degree loss factor coefficient", eq)
        write(
            out / (label + ".csv"),
            "X degree loss plane_constant quadric nested split link constant unresolved B reference difference",
            [
                (
                    X,
                    n,
                    i,
                    H.get(None, 0),
                    Q.get(None, 0),
                    J.get(None, 0),
                    *data[-2:],
                    a,
                    count,
                    a if not count else "",
                    ref if ref is not None else "",
                    a - ref if ref is not None else "",
                )
            ],
        )
        print(X, label, count, a, ref, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--dest", type=Path)
    p.add_argument("--gv", action="store_true")
    p.add_argument("--k", type=int, nargs="+", choices=(2, 3, 5), default=(2, 3, 5))
    a = p.parse_args()
    for k in a.k:
        run(k, a.dest, a.gv)
