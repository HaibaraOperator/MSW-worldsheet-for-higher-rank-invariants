"""Extend the fixed quadric equations where the short residual is unique. See QUADRIC_CUTS.md."""

import argparse
from collections import Counter
from math import floor
from pathlib import Path

from charged import load
from common import name, read, write
from dual_curves import atom, flag, hyp, lin_sum
from incidence import P, sign, start
from lift import m
from neutral_frames import factors
from quadric_cuts_height import entered, onset, test
from quadric_line import coefficient
from restricted import folder
from shared import curve
from surface_flags import primitive, threshold

HEADERS = {
    "splits": "X degree loss a b c x original first_possible method upper",
    "profiles": "X degree loss a twist upper method rejected",
    "quartics": "X degree loss part gain required primitive_bound required_sections upper method",
    "sections": "X degree loss a min_residual part cutoff_or_gain required bound method",
    "layers": "X degree loss a slack rank_degree growth",
}


def width(k, n, x, j):
    f = threshold(k, n, x)
    d = n - x
    u = min(d % k, (-d) % k)
    a = floor(start(k, 1, u))
    L = m(k, 1) + P(k, d) - d
    assert L - x - j > 0
    return sign(f + L - x - 1) * (L - x - j) * primitive(k)[u, a + j]


def nested(k, n, i):
    """Only an outer residual above the hyperplane cutoff is missing."""
    e = (n - k - 1) // 2
    for x in range(1, (n - 3 * k - 1) // 3 + 1):
        for w in range(max(k + x + 1, e + 1 - x), (n - x - k - 1) // 2 + 1):
            a = x + w
            assert a > e and w > x + k and n - a > w + k
            f = threshold(k, n, a) + threshold(k, a, x)
            assert f == P(k, n) - P(k, x) - P(k, w) - P(k, n - a) - 2 * x - w
            for j in range(i - f + 1):
                L = width(k, n, a, j)
                for h in range(i - f - j + 1):
                    M = width(k, a, x, h)
                    yield (x, w, n - a, f, j, h, i - f - j - h, L, M, L * M)


def bridge(k, n, i):
    row = Counter()
    for x, w, z, f, j, h, l, L, M, c in nested(k, n, i):
        row[x, l] += c
    return row


def supports(k, src, out):
    model = name(k)
    previous = {
        int(t["degree"]): int(t["first_untested"])
        for t in read(src / "quadric_line_limits.csv")
    }
    accepted = {}
    stops, terms, flags = [], [], []
    for t in read(src / "quadric_line.csv"):
        n, i = int(t["degree"]), int(t["loss"])
        if bridge(k, n, i):
            previous[n] = min(previous[n], i)
    logs = {x: [] for x in HEADERS}
    for n in range(6 * k, 10 * k + 1):
        first = previous.get(
            n, min(onset(k, n, x) for x in range(1, (n - 2 * k - 1) // 2 + 1))
        )
        i = first
        while True:
            reason, work = test(k, n, i)
            xs = entered(k, n, i)
            if reason != "ok":
                break
            assert 0 in xs and 0 <= max(xs) <= 5
            for tag, rows in zip(logs, work, strict=True):
                logs[tag].extend(rows)
            # Check every positive width before evaluating any curve factor.
            flag(k, n, i, (n - k - 1) // 2)
            weights = Counter()
            for x in xs:
                f = onset(k, n, x)
                for c in range(i - f + 1):
                    l = i - f - c
                    if not x and l:
                        continue
                    value, record = coefficient(k, n, x, c, limit=max(xs))
                    weights[x, l] += value
                    terms.append((model, n, i, l, *record))
            for item in nested(k, n, i):
                assert item[0] in xs
                flags.append((model, n, i, *item))
            accepted[n, i] = weights
            i += 1
        stops.append((model, n, first, i, reason, " ".join(map(str, xs))))
        if i != first:
            print(model, n, first, i, reason, flush=True)
    write(
        out / "quadric_cuts_limits.csv",
        "X degree first_loss stop_loss reason entered_at_stop",
        stops,
    )
    for tag, rows in logs.items():
        if rows:
            write(out / f"quadric_cuts_{tag}.csv", HEADERS[tag], rows)
    write(
        out / "quadric_cuts_weights.csv",
        "X degree loss residual_loss x onset c d grade width index projective primitive pairs coefficient",
        terms,
    )
    write(
        out / "quadric_cuts_nested.csv",
        "X degree loss x w z onset outer_loss inner_loss residual_loss outer inner coefficient",
        flags,
    )
    return accepted


def emit(k, src, out, accepted, gv):
    tag = "quadric_cuts_gv" if gv else "quadric_cuts"
    model = name(k)
    _, known = load(k, src, gv)
    rows, terms = [], []
    results = {}
    old = {
        (int(t["degree"]), int(t["loss"])): t
        for t in read(src / ("quadric_line_gv.csv" if gv else "quadric_line.csv"))
    }
    for (n, i), weights in accepted.items():
        e = (n - k - 1) // 2
        plane = hyp(k, n, i, e, known)
        extra = lin_sum((w, atom(z, known)) for z, w in weights.items())
        corr = lin_sum((w, atom(z, known)) for z, w in bridge(k, n, i).items())
        assert not (corr.keys() - {None})
        row = lin_sum([(1, plane), (1, extra), (1, corr)])
        unfilled = len(row.keys() - {None})
        assert not gv or not unfilled
        status = "new"
        if (n, i) in old:
            previous = old[n, i]
            assert int(previous["hyperplane_constant"]) == plane.get(None, 0)
            assert int(previous["x0"]) + int(previous["x1"]) == extra.get(None, 0)
            assert int(previous["unresolved"]) == unfilled
            if gv:
                assert int(previous["B"]) + corr.get(None, 0) == row.get(None, 0)
            status = "revision" if corr else "repeat"
        if (n, i) in known:
            assert known[n, i] == row
            status = "check"
        results[n, i] = row
        xs = " ".join(map(str, entered(k, n, i)))
        rows.append(
            (
                model,
                n,
                i,
                e,
                xs,
                plane.get(None, 0),
                extra.get(None, 0),
                len(extra.keys() - {None}),
                corr.get(None, 0),
                unfilled,
                row.get(None, 0) if not unfilled else "",
                status,
            )
        )
        for w, c in sorted(row.items(), key=lambda t: t[0] or (-1, -1)):
            assert w is None or (w[0] <= e and w not in known)
            terms.append((model, n, i, curve(*w) if w else "", c))
    write(
        out / (tag + ".csv"),
        "X degree loss plane_cut residuals plane_constant quadric_constant quadric_unresolved nested unresolved B status",
        rows,
    )
    write(out / (tag + "_terms.csv"), "X degree loss factor coefficient", terms)
    return results


def run(k, dest, gv):
    src = folder(name(k))
    out = src if dest is None else dest / name(k)
    accepted = supports(k, src, out)
    results = emit(k, src, out, accepted, False)
    if gv:
        known = factors(k, src, True)
        numeric = emit(k, src, out, accepted, True)
        checks = []
        series = {
            (int(t["degree"]), int(t["loss"])): int(t["B"])
            for t in read(src / "dual_gv_curves.csv")
            if t["status"] == "series"
        }
        for z, row in results.items():
            total = sum(c * (known[w] if w else 1) for w, c in row.items())
            assert total == numeric[z].get(None, 0)
            if z in known:
                assert total == known[z] == series[z]
                checks.append((name(k), *z, total, known[z], total - known[z]))
        if checks:
            write(
                out / "quadric_cuts_checks.csv",
                "X degree loss formula series difference",
                checks,
            )
        print(name(k), "agree", len(numeric), "series checks", len(checks), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--k", type=int, nargs="+", choices=[2, 3, 5], default=[2, 3, 5])
    p.add_argument("--dest", type=Path)
    p.add_argument("--gv", action="store_true")
    args = p.parse_args()
    for k in args.k:
        run(k, args.dest, args.gv)
