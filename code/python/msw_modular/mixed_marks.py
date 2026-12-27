"""One and two marks at the mixed cubic. See MIXED_MARKS.md."""

import argparse
from collections import defaultdict
from math import ceil, comb
from pathlib import Path

# isort: off
from common import F, name, read, write
from charged import load
from dual_curves import atom, hyp, lin_sum, lin_value
from geometry import MODELS
from incidence import P, sign
from lift import m, tail
from minimal_surface import avoid
from near_quadric import exclude, quadratic_limit
from prefix_cuts import tables, weights
from prefix_height import kernel
from projection import projection_test
from quadric_cuts import bridge, width
from quadric_cuts_height import cubic, entered, onset, relations, sharpen
from quadric_line_height import quartic
from restricted import folder
from shared import curve
from surface_flags import reverse

STEM = "mixed_marks"


def support(k, j, logs):
    n = 7 * k
    i = cubic(k, n) + j
    v = P(k, n) - i
    e = 3 * k - 1
    xs = entered(k, n, i)
    assert i == 10 * k + j and v == 18 * k - j
    assert 0 in xs and max(xs) == k and k + 2 * max(xs) == e + 1
    q = quadratic_limit(n, v, k, e, k)
    assert q > k and 10 * n - m(k, 10) + tail(k, n, 11, n) < v
    assert all(reverse(k, n, l, e, ideal=True) for l in range(onset(k, n, 0)))
    survivors = []
    for b in (1, 2):
        c = 3 - b
        for x in range(1, ceil(F(b * n, 3) - F(k * b * c, 2))):
            left = avoid(k, x, b, max(-1, e - n + x))
            right = avoid(k, n - x, c, max(-1, e - x))
            total = left + c * x + right
            if total < v:
                continue
            why = "two_planes" if c == 1 else "quadric"
            bound = ""
            if x >= q:
                if c == 1:
                    left = min(left, avoid(k, x, b, q - 1))
                bound = left + c * x + right
                if bound >= v:
                    why = "net"
                    survivors.append((b, c, x, left, right))
            logs["splits"].append((name(k), n, i, 3, b, c, x, total, q, why, bound))
    assert survivors == [(2, 1, 3 * k, 5 * k, 10 * k)]
    extra = projection_test(k, 3, k, j)
    assert extra == (["complementary curve"] if (k, j) == (2, 2) else [])

    def old(k, n, v, b):
        return quartic(k, n, v, b, logs["quartics"])

    def check(k, n, a, v, b, one_only):
        return sharpen(k, n, a, v, b, one_only, q, logs["sections"], weighted=True)

    def prune(k, a, n, h, w):
        return relations(k, a, n, h, w, logs["layers"], i) or kernel(
            k, a, n, h, w, logs, i
        )

    start = len(logs["prefix"])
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
    return (
        name(k),
        n,
        i,
        v,
        e,
        q,
        " ".join(map(str, xs)),
        len(logs["prefix"]) - start,
        " ".join(extra) or "passed",
    )


def matrix(k, j):
    s, t, e = m(k, 1), m(k, 2), MODELS[k][2]
    G, A, B = [comb(s - i, 3) for i in range(3)]
    R = 3 * t - s
    eps = sign(2 * s + 3 * t - 10)
    one = (G - A) * (R - 2) + A * (2 * R - 3)
    D = (G - 2 * A + B) * (R - 4) + 2 * (A - B) * (2 * R - 7) + B * (4 * R - 12)
    T = (G - B) * (R - 4) + B * (2 * R - 6)
    S = A * (R - 3)
    v = {2: 4, 3: e, 5: 0}[k]
    V = (A - B) * (R - 2) + (2 * (G - A) + 3 * A if k == 2 else 0)
    # A separate sum over coordinate triples for the generic strata.
    from itertools import combinations

    check = [0] * 4
    for I in combinations(range(s), 3):
        check[0] += R - 2 if 0 in I else 2 * R - 3
        check[1] += {2: R - 4, 1: 2 * R - 7, 0: 4 * R - 12}[len(set(I) & {0, 1})]
        check[2] += R - 4 if set(I) & {0, 1} else 2 * R - 6
        check[3] += 0 if 0 in I else R - 3
    assert check == [one, D, T, S]
    pieces = (
        (e * one, 0, 0, 0, 0)
        if j == 1
        else (0, e * (e - 1) // 2 * D, 3 * e * T, e * S, v * V)
    )
    return (name(k), j, s, t, e, G, A, B, R, v, eps, *pieces, eps * sum(pieces))


def run(k, dest, gv):
    X = name(k)
    src = folder(X)
    out = dest / X if dest else src
    out.mkdir(exist_ok=True, parents=True)
    logs = defaultdict(list)
    tags, matrices, terms, flags, parts = [], [], [], [], []
    n = 7 * k
    delta = {
        int(t["loss"]): int(t["additional"]) for t in read(src / "marked_nets.csv")
    }
    prepared = {}
    for j in (1, 2):
        tags.append(support(k, j, logs))
        i = 10 * k + j
        matrices.append(matrix(k, j))
        w = weights(k, n, i, terms, flags, limit=k)
        ordered = bridge(k, n, i)
        net = 0
        for l in range(j + 1):
            W = width(k, n, 3 * k, l)
            a = delta[k + j - l]
            parts.append((X, n, i, l, W, k + j - l, a, W * a))
            net += W * a
        prepared[i] = w, ordered, net, matrices[-1][-1], tags[-1][-1]
    tables(out, STEM, logs, terms, flags)
    write(
        out / "mixed_marks_height.csv",
        "X degree loss genus_minus_one plane_cut min_residual residuals prefixes projection",
        tags,
    )
    write(
        out / "mixed_marks_matrix.csv",
        "X marks s t e bases points pairs fibre_rank vertical_base sign one distinct tangent split vertical signed",
        matrices,
    )
    write(
        out / "mixed_marks_net.csv",
        "X degree loss outer_loss width net_loss net product",
        parts,
    )
    geom = {}
    for series in [False, True] if gv else [False]:
        known, rules = load(k, src, series)
        rows, eq = [], []
        for i, (w, ordered, net, mat, test) in prepared.items():
            H = hyp(k, n, i, 3 * k - 1, rules)
            Q = lin_sum((v, atom(z, rules)) for z, v in w.items())
            J = lin_sum((v, atom(z, rules)) for z, v in ordered.items())
            assert not (Q.keys() | J.keys()) - {None}
            row = lin_sum([(1, H), (1, Q), (1, J), (1, {None: net + mat})])
            a = row.get(None, 0)
            count = len(row.keys() - {None})
            if not series:
                geom[i] = row
            else:
                assert row == {None: lin_value(geom[i], known)}
            val = known.get((n, i))
            residual = val - a if val is not None and not count else ""
            status = (
                "open"
                if test != "passed"
                else ("compare" if series and k != 5 else "new")
            )
            if series and k != 5:
                assert val is not None and ((residual == 0) == (test == "passed"))
            if status == "new":
                assert val is None and test == "passed"
                for z, v in sorted(row.items(), key=lambda item: item[0] or (-1, -1)):
                    assert z is None or z[0] <= 3 * k - 1
                    eq.append((X, n, i, curve(*z) if z else "", v))
            rows.append(
                (
                    X,
                    n,
                    i,
                    H.get(None, 0),
                    Q.get(None, 0),
                    J.get(None, 0),
                    net,
                    mat,
                    a,
                    count,
                    a if not count and status != "open" else "",
                    val if val is not None else "",
                    residual,
                    status,
                )
            )
            print(X, i, series, count, status, residual, flush=True)
        label = STEM + ("_gv" if series else "")
        write(
            out / (label + ".csv"),
            "X degree loss plane_constant quadric nested net matrix constant unresolved B reference reference_minus_prediction status",
            rows,
        )
        if eq:
            write(out / (label + "_terms.csv"), "X degree loss factor coefficient", eq)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--gv", action="store_true")
    p.add_argument("--dest", type=Path)
    p.add_argument("--k", type=int, nargs="+", choices=(2, 3, 5), default=(5, 3, 2))
    args = p.parse_args()
    for k in args.k:
        run(k, args.dest, args.gv)
