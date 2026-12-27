"""One more pair of presentations at the original polynomial. See LINE_AXES.md."""

import argparse
from collections import Counter, defaultdict
from math import ceil, floor
from pathlib import Path

# isort: off
from charged import load
from common import F, MODELS, key, name, read, write, lead, covers
from dual_curves import atom, hyp, lin_sum
from dual_poly import dual, expand, combine
from dual_release import pieces, constant
from dual_tests import inspect
from geometry import m, sign
from incidence import P, support, points, start
from minimal_surface import avoid_any
from restricted import folder
from surface_flags import threshold


def extra(k, r, d, depth=1, *, terminal=False):
    H = F((r - 1) * (k * r - 2 * d), 2 * r)
    assert H > 0
    h = ceil(H) - 1
    pairs = [
        v
        for t in range(1, depth + 1)
        for v in [("ordinary", d, h + t, t - 1), ("complement", k * r - d, t, h + t)]
    ]
    return pairs[:-1] if terminal else pairs


def check_pair(k, r, q, i, x, v, label, H):
    """Check a single orientation before taking the flag difference."""
    n = q + x
    loss = i - r * x - P(k, q) + P(k, n) + P(k, x)
    if loss < 0:
        return "ok"
    if n > 13 * k:
        return "degree"
    if 2 * v >= n - k:
        return "two_cuts_" + label
    if support(k, r, q) - r * x <= i:
        return "width_" + label
    for s in range(1, r):
        max_pole = n - (v + 1 if s == 1 else 0)
        margin = k * r * s * (r - s) - 2 * (r * max_pole - s * q)
        if margin < 0 or (
            margin == 0
            and not (label == "complement" and s == 1 and H.denominator == 1)
        ):
            return "support_" + label
    for b in range(1, n + 1):
        if 2 * P(k, b) < r * b:
            continue
        bound = v - n + b
        if bound < 0 or 2 * avoid_any(k, b, bound) >= r * b:
            return "pole_" + label
    for b in range(v + 1):
        f = threshold(k, n, b)
        if f <= loss and m(k, 1) + P(k, n - b) - n - loss + f <= 0:
            return "flag_" + label
    return "ok"


def inspect_line(
    k,
    r,
    d,
    i,
    depth=None,
    *,
    restriction=None,
    empty=None,
    discard=None,
    terminal=False,
):
    """Sufficient charge, support, genus and width tests for the extra two summands."""
    H = F((r - 1) * (k * r - 2 * d), 2 * r)
    if H <= 0 or d <= 1:
        return [], [], "outside"
    for label, q, x, v in extra(k, r, d, depth or 1, terminal=terminal):
        reason = check_pair(k, r, q, i, x, v, label, H)
        if reason != "ok" and (
            empty is None or not empty(k, r, d, i, label, q, x, v, reason)
        ):
            return [], [], reason
    return inspect(
        k,
        r,
        d,
        i,
        slices=True,
        line=True,
        depth=depth,
        restriction=restriction,
        discard=discard,
        terminal=terminal,
    )


def front(k, src):
    earlier = {
        (int(t["r"]), int(t["d"])): int(t["first_untested_loss"])
        for t in read(src / "charged_sectors.csv")
    }
    for t in read(src / "dual_sectors.csv"):
        r, d, j0 = map(int, [t["r"], t["d"], t["start_j"]])
        if d < 2 or k * r == 2 * d:
            continue
        i = earlier.get((r, d), int(t["first_untested_loss"]))
        assert floor(start(k, r, d)) == j0
        yield r, d, j0, i


def cases(k, src, out):
    model = name(k)
    summary = []
    checks = []
    result = []
    for r, d, j0, i in front(k, src):
        j = i
        accepted = []
        stop = "end"
        while j < ceil(-lead(k, r, d)) - j0:
            E, L, stop = inspect_line(k, r, d, j)
            if stop != "ok":
                break
            u = r, d, j0 + j
            checks.extend((model, *u, j, *z) for z in L)
            accepted.append((u, j, E, L, False))
            j += 1
            stop = "end"
        if not accepted:
            continue
        E, L, why = inspect_line(k, r, d, i - 1)
        assert i > 0 and why == "ok", (r, d, i, why)
        result.append(((r, d, j0 + i - 1), i - 1, E, L, True))
        result.extend(accepted)
        summary.append((model, r, d, j0 + i, j0 + j - 1, i, j, stop))
    write(
        out / "line_axes_sectors.csv",
        "X r d first_j last_j first_loss first_untested_loss reason",
        summary,
    )
    write(
        out / "line_axes_tests.csv",
        "X r d j loss test x y cost budget residual bound",
        checks,
    )
    return result


def axis(k, r, q, i, x, v, rules):
    """Same two-ideal sign for every retained signature after the cut subtraction."""
    n = q + x
    f = r * x + P(k, q) - P(k, n) - P(k, x)
    b = i - f
    if b < 0:
        return {}, (q, x, n, v, f, b, 0, "", "")
    e = MODELS[k][2]
    width = support(k, r, q) - r * x - i
    assert width > 0
    weight = sign(width + b - 1) * width
    result = Counter()
    changes = []
    for j in range(b + 1):
        diff = lin_sum([(1, atom((n, j), rules)), (-1, hyp(k, n, j, v, rules))])
        if not diff:
            continue
        changes.append(j)
        left = lin_sum(
            (points(e, b - j - l), atom((x, l), rules)) for l in range(b - j + 1)
        )
        for a, c in left.items():
            for h, t in diff.items():
                result[tuple(sorted(u for u in (a, h) if u is not None))] += (
                    c * t * weight
                )
    return combine(result), (
        q,
        x,
        n,
        v,
        f,
        b,
        weight,
        min(changes, default=""),
        len(changes),
    )


def extra_height(k, rules, gv, out):
    """Three earlier quintic thresholds with the improved degree-four and degree-five tests."""
    if k != 5:
        return
    from projection_height import test
    from surface_flags import reverse, cap2

    n = 28
    height = 65
    cut = 11
    assert P(k, n) - 25 == height > n + cap2(k, n)
    assert 2 * cut < n - k
    good, cert = test(k, n, height, cut, rank_three=True, commuting=True)
    assert good and [(t[2], t[4]) for t in cert] == [(4, 59), (5, 46)]
    rows = []
    for i in (23, 24, 25):
        assert reverse(k, n, i, cut, ideal=True)
        row = hyp(k, n, i, cut, rules)
        assert row == hyp(k, n, i, 9, rules) and row.keys() == {None}
        if gv:
            assert rules[n, i] == row
        else:
            assert (n, i) not in rules
            rules[n, i] = row
        rows.append((name(k), n, i, cut, P(k, n) - i, row[None]))
    if not gv:
        write(
            out / "line_axes_height.csv", "X degree loss cutoff genus_minus_one B", rows
        )
        write(
            out / "line_axes_height_tests.csv",
            "X degree genus_minus_one first_degree old_bound split_bound twist removed survives",
            [(name(k), *e) for e in cert],
        )


def calculate(k, src, out, series, gv, before=None):
    B, rules = load(k, src, gv)
    extra_height(k, rules, gv, out)
    model = name(k)
    tag = "line_axes_gv" if gv else "line_axes"
    base = "dual_gv" if gv else "dual"
    aux = "charged_gv" if gv else "charged"
    old = {key(t): t for t in read(src / f"{base}_polar.csv")}
    prev = defaultdict(dict)
    for code in base, aux:
        if code == aux:
            for t in read(src / f"{aux}_polar.csv"):
                if t["status"] != "check":
                    old[key(t)] = t
        pf = src / f"{code}_terms.csv"
        if pf.is_file():
            for t in read(pf):
                w = tuple(
                    tuple(map(int, z.split("_")[1:]))
                    for z in (t["left"], t["right"])
                    if z
                )
                prev[key(t)][w] = int(t["coefficient"])
    eq = {}
    pieces0 = []
    table = []
    data = []
    stats = Counter()
    for u, i, E, L, check in series:
        r, d, _ = u
        t = old[u]
        assert int(t["loss"]) == i and all(
            old[v]["Omega"] == "0" for v, _ in covers(k, *u)
        ), (u, t)
        left, right, oldrow = dual(k, r, d, i, E, B, rules)
        H = F((r - 1) * (k * r - 2 * d), 2 * r)
        extra_terms = []
        for label, q, x, v in extra(k, r, d):
            term, info = axis(k, r, q, i, x, v, rules)
            data.append(
                (model, *u, i, label, *info, term.get((), 0), len(term.keys() - {()}))
            )
            extra_terms.append(term)
        row = combine(oldrow, *extra_terms)
        if gv:
            assert expand(before[u], rules) == row, (u, len(row))
        if check:
            expect = (
                constant(int(t["Omega"]))
                if t["status"] == "numeric"
                else expand(prev[u], rules)
            )
            assert t["status"] in ("numeric", "polynomial") and oldrow == expect, (
                u,
                t["status"],
            )
            assert row == expect and not any(extra_terms), (
                model,
                u,
                len(extra_terms[0]),
                len(extra_terms[1]),
            )
            status = "check"
        else:
            assert t["status"] == "input" and t["parameter"]
            if any(row):
                pieces0.extend(pieces(model, u, row))
                status = "polynomial"
            else:
                status = "numeric"
        eq[u] = row
        omega = "" if any(row) else row.get((), 0)
        stats[status] += 1
        table.append(
            (
                model,
                *u,
                t["q_power"],
                i,
                status,
                t["parameter"],
                int(H.denominator == 1),
                int(any(t[0] in ("proper_line", "kernel_line") for t in L)),
                left.get((), 0),
                right.get((), 0),
                extra_terms[0].get((), 0),
                extra_terms[1].get((), 0),
                len(row.keys() - {()}),
                omega,
                0,
                omega,
            )
        )
    write(
        out / f"{tag}_polar.csv",
        "X r d j q_power loss status parameter equal_axis line_lift ordinary_constant complement_constant next_ordinary_constant next_complement_constant monomials Omega multicover bar_Omega",
        table,
    )
    write(out / f"{tag}_terms.csv", "X r d j left right coefficient", pieces0)
    write(
        out / f"{tag}_pairs.csv",
        "X r d j loss side orientation x y cut cost budget signed_width first_difference differences constant monomials",
        data,
    )
    print(model, tag, stats, flush=True)
    return eq


def run(k, dest, gv):
    src = folder(name(k))
    out = src if dest is None else dest / name(k)
    package = cases(k, src, out)
    geom = calculate(k, src, out, package, False)
    if gv:
        calculate(k, src, out, package, True, geom)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--k", type=int, nargs="+", choices=(2, 3, 5), default=(2, 3, 5))
    p.add_argument("--dest", type=Path)
    p.add_argument("--gv", action="store_true")
    a = p.parse_args()
    for k in a.k:
        run(k, a.dest, a.gv)
