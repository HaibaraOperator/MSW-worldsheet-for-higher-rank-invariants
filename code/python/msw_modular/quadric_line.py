"""Conditional quadric-section model with residual degree zero or one. See QUADRIC_LINE.md."""

import argparse
from collections import Counter
from math import floor
from pathlib import Path

from charged import load
from common import F, integral, name, read, write
from dual_curves import hyp, lin_sum, second
from incidence import P, sign, start
from lift import energy, m
from neutral_frames import factors
from quadric_frames import section, top
from quadric_line_height import test
from restricted import folder
from shared import curve
from surface_flags import primitive, threshold


def coefficient(k, n, x, c, *, limit=1):
    """Projective term and unordered primitive pairs at the same reduced degree."""
    e = n - x
    assert 0 <= x <= limit <= 5
    f = P(k, n) - top(k, e) - P(k, x) - 2 * x
    L = m(k, 2) + top(k, e) - 2 * e
    width = L - c - 2 * x
    assert width > 0
    d = min(e % (2 * k), (-e) % (2 * k))
    grade = floor(energy(k, 2, e)) + c
    h = second(k)[d, grade]
    direct = sign(f + L - 1) * width * h
    seq = []
    if (e - k) % 2 == 0:
        w = (e - k) // 2
        a = threshold(k, e, w) - P(k, e) + top(k, e)
        head = m(k, 1) + P(k, w) - w
        assert a >= 0 and 2 * head == L - a
        u = min(w % k, (-w) % k)
        base = floor(start(k, 1, u))
        for j in range(c - a + 1):
            assert head - x - j > 0
            seq.append((head - x - j) * primitive(k)[u, base + j])
    pair = sign(f + L) * F(sum(s * t for s, t in zip(seq, reversed(seq))), 2)
    if len(seq) % 2:
        j = (len(seq) - 1) // 2
        assert width % 2 == 0 and (h - F(seq[j], 2 * width)).denominator == 1
    else:
        assert h.denominator == 1
    total = integral(direct + pair)
    if x == 0:
        assert total == section(k, n, c)[0]
    return total, (
        x,
        f,
        c,
        d,
        grade,
        width,
        h,
        direct,
        " ".join(map(str, seq)),
        pair,
        total,
    )


def candidates(k):
    for n in range(6 * k, 10 * k):
        first = P(k, n) - top(k, n - 1) - P(k, 1) - 2
        stop = min(
            P(k, n) - top(k, n - x) - P(k, x) - 2 * x
            for x in range(2, (n - 2 * k - 1) // 2 + 1)
        )
        if first < stop:
            yield n, first, stop


def supports(k, out):
    model = name(k)
    details, planes, bounds, stops = [], [], [], []
    accepted = {}
    terms = []
    for n, first, stop in candidates(k):
        reason = "second_residual"
        i = first
        while i < stop:
            ok, msg, s, p, b = test(k, n, i)
            if not ok:
                reason = msg
                break
            details.extend(s)
            planes.extend(p)
            bounds.extend(b)
            weights = Counter()
            for x in (0, 1):
                f = P(k, n) - top(k, n - x) - P(k, x) - 2 * x
                for c in range(i - f + 1):
                    coeff, record = coefficient(k, n, x, c)
                    loss = i - f - c
                    if x == 0 and loss:
                        continue
                    weights[x, loss] += coeff
                    terms.append((model, n, i, loss, *record))
            accepted[n, i] = weights
            i += 1
        stops.append((model, n, first, stop, i, reason))
        print(model, n, first, i, reason, flush=True)
    write(
        out / "quadric_line_limits.csv",
        "X degree first second_residual first_untested reason",
        stops,
    )
    write(
        out / "quadric_line_splits.csv",
        "X degree loss a b c x original first_possible method upper",
        details,
    )
    write(
        out / "quadric_line_profiles.csv",
        "X degree loss a twist upper method rejected",
        planes,
    )
    write(
        out / "quadric_line_quartics.csv",
        "X degree loss part gain required primitive_bound required_sections upper method",
        bounds,
    )
    write(
        out / "quadric_line_sections.csv",
        "X degree loss residual_loss x onset c d grade width index projective primitive pairs coefficient",
        terms,
    )
    return accepted


def emit(k, src, out, accepted, gv):
    label = "quadric_line_gv" if gv else "quadric_line"
    model = name(k)
    _, rules = load(k, src, gv)
    rows, terms = [], []
    values = {}
    for (n, i), weights in accepted.items():
        col = Counter()
        for (x, l), c in weights.items():
            if not x:
                if not l:
                    col[x] += c
            else:
                row = rules[x, l]
                assert not (row.keys() - {None})
                col[x] += row.get(None, 0) * c
        e = (n - k - 1) // 2
        plain = hyp(k, n, i, e, rules)
        row = lin_sum([(1, plain), (sum(col.values()), {None: 1})])
        unknown = len(row.keys() - {None})
        assert not gv or not unknown
        agrees = "new"
        if (n, i) in rules:
            assert row == rules[n, i]
            agrees = "check"
        values[n, i] = row
        rows.append(
            (
                model,
                n,
                i,
                e,
                plain.get(None, 0),
                col[0],
                col[1],
                unknown,
                row.get(None, 0) if not unknown else "",
                agrees,
            )
        )
        for w, c in sorted(row.items(), key=lambda t: t[0] or (-1, -1)):
            assert w is None or (w[0] <= e and w not in rules)
            terms.append((model, n, i, curve(*w) if w else "", c))
    write(
        out / (label + ".csv"),
        "X degree loss plane_cut hyperplane_constant x0 x1 unresolved B status",
        rows,
    )
    write(out / (label + "_terms.csv"), "X degree loss factor coefficient", terms)
    return values


def run(k, dest, gv):
    src = folder(name(k))
    out = src if dest is None else dest / name(k)
    accepted = supports(k, out)
    values = emit(k, src, out, accepted, False)
    if gv:
        known = factors(k, src, True)
        result = emit(k, src, out, accepted, True)
        tests = []
        series = {
            (int(t["degree"]), int(t["loss"])): int(t["B"])
            for t in read(src / "dual_gv_curves.csv")
            if t["status"] == "series"
        }
        for z, row in values.items():
            total = sum(c * (known[w] if w else 1) for w, c in row.items())
            assert total == result[z].get(None, 0)
            if z in known:
                assert total == known[z] == series[z]
                tests.append((name(k), *z, total, known[z], total - known[z]))
        write(
            out / "quadric_line_checks.csv",
            "X degree loss formula series difference",
            tests,
        )
        print(name(k), "agree", len(result), "series checks", len(tests), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--k", type=int, nargs="+", choices=[2, 3, 5], default=[2, 3, 5])
    p.add_argument("--gv", action="store_true")
    p.add_argument("--dest", type=Path)
    args = p.parse_args()
    for k in args.k:
        run(k, args.dest, args.gv)
