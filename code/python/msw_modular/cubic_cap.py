"""Conditional cubic boundary terms at fixed charge. See CUBIC_CAP.md."""

import argparse
from collections import Counter
from math import comb
from pathlib import Path

from charged import load
from common import name, read, write
from cubic_cap_height import support
from dual_curves import atom, hyp, lin_sum, lin_value
from incidence import P
from lift import m
from neutral_frames import factors
from quadric_cuts import HEADERS, bridge, nested, width
from quadric_cuts_height import cubic, onset
from quadric_line import coefficient
from restricted import folder
from shared import curve


def adjustment(k, n, i, method):
    """Additional fixed-polynomial contributions beyond the short flags."""
    if method == "quadrics":
        return 0, 0, 0
    if method == "Pfaffian":
        assert (k, n, i) == (5, 34, 46)
        s = m(k, 1)
        t = m(k, 2)
        all_nets = 3 * t - s
        quadric = 3 * t
        linear = s * ((3 * s - 1) - 3 * s)
        assert (all_nets, quadric, linear) == (40, 45, -5)
        return all_nets - quadric - linear, 0, 0
    assert method == "pencils" and n == 9 * k and i == 18 * k
    s = m(k, 1)
    w = width(k, n, 4 * k, 0)
    assert w == s * (s + 6 * k) and i % 2 == 0
    return 0, comb(m(k, 3), 2), w * comb(m(k, 2), 2)


def prepare(k, out):
    model = name(k)
    heads = HEADERS | {"prefix": "X degree loss a slack rank_degree lower upper"}
    logs = {t: [] for t in heads}
    proofs, terms, flags = [], [], []
    candidates = {}
    for n in [*range(6 * k + 1, 7 * k), 9 * k]:
        i = cubic(k, n)
        e, q, xs, method, status = support(k, n, logs)
        if status != "passed":
            assert (k, n) in {(5, 32), (5, 33)}
        pf, cub, qua = adjustment(k, n, i, method)
        proofs.append(
            (
                model,
                n,
                i,
                P(k, n) - i,
                e,
                q,
                " ".join(map(str, xs)),
                method,
                status,
                pf,
                cub,
                qua,
            )
        )
        weights = Counter()
        for x in xs:
            f = onset(k, n, x)
            for c in range(i - f + 1):
                l = i - f - c
                if l and not x:
                    continue
                value, record = coefficient(k, n, x, c, limit=max(xs))
                weights[x, l] += value
                terms.append((model, n, i, l, *record))
        for term in nested(k, n, i):
            assert term[0] in xs
            flags.append((model, n, i, *term))
        candidates[n, i] = (e, weights, pf + cub + qua, status)
        print(model, n, i, status, pf + cub + qua, flush=True)
    for key, rows in logs.items():
        if rows:
            write(out / f"cubic_cap_{key}.csv", heads[key], rows)
    write(
        out / "cubic_cap_height.csv",
        "X degree loss genus_minus_one plane_cut min_residual residuals method support pfaffian cubic_pencil quadric_pencil",
        proofs,
    )
    write(
        out / "cubic_cap_weights.csv",
        "X degree loss residual_loss x onset c d grade width index projective primitive pairs coefficient",
        terms,
    )
    write(
        out / "cubic_cap_nested.csv",
        "X degree loss x w z onset outer_loss inner_loss residual_loss outer inner coefficient",
        flags,
    )
    return candidates


def emit(k, src, out, candidates, gv, *, stem="cubic_cap"):
    model = name(k)
    _, known = load(k, src, gv)
    results = {}
    rows = []
    terms = []
    for (n, i), (e, weights, add, status) in candidates.items():
        plane = hyp(k, n, i, e, known)
        quadric = lin_sum((v, atom(z, known)) for z, v in weights.items())
        extra = lin_sum((v, atom(z, known)) for z, v in bridge(k, n, i).items())
        row = lin_sum([(1, plane), (1, quadric), (1, extra), (add, {None: 1})])
        results[n, i] = row
        unknown = len(row.keys() - {None})
        assert not gv or not unknown
        if (n, i) in known:
            assert row == known[n, i]
            use = "check"
        else:
            use = "new"
        if status != "passed":
            use = "comparison_only"
        rows.append(
            (
                model,
                n,
                i,
                plane.get(None, 0),
                quadric.get(None, 0),
                extra.get(None, 0),
                add,
                unknown,
                row.get(None, 0) if not unknown else "",
                use,
            )
        )
        if use != "new":
            continue
        for w, c in sorted(row.items(), key=lambda z: z[0] or (-1, -1)):
            assert w is None or (w[0] <= e and w not in known)
            terms.append((model, n, i, curve(*w) if w else "", c))
    tag = stem + ("_gv" if gv else "")
    write(
        out / (tag + ".csv"),
        "X degree loss plane_constant quadric_constant nested_constant additional unresolved B status",
        rows,
    )
    write(out / (tag + "_terms.csv"), "X degree loss factor coefficient", terms)
    return results


def run(k, dest, gv):
    model = name(k)
    src = folder(model)
    out = src if dest is None else dest / model
    candidates = prepare(k, out)
    geom = emit(k, src, out, candidates, False)
    if gv:
        known = factors(k, src, True)
        numeric = emit(k, src, out, candidates, True)
        checks = []
        series = {
            (int(t["degree"]), int(t["loss"])): int(t["B"])
            for t in read(src / "dual_gv_curves.csv")
            if t["status"] == "series"
        }
        for z, row in geom.items():
            v = lin_value(row, known)
            assert v == numeric[z].get(None, 0)
            if z in known:
                assert v == known[z] == series[z]
                checks.append((model, *z, candidates[z][-1], v, known[z], v - known[z]))
        assert len(checks) == {2: 2, 3: 2, 5: 3}[k]
        write(
            out / "cubic_cap_checks.csv",
            "X degree loss support formula series difference",
            checks,
        )
        print(model, "checked", len(checks), "of", len(geom), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--k", type=int, nargs="+", choices=[2, 3, 5], default=[2, 3, 5])
    p.add_argument("--dest", type=Path)
    p.add_argument("--gv", action="store_true")
    args = p.parse_args()
    for k in args.k:
        run(k, args.dest, args.gv)
