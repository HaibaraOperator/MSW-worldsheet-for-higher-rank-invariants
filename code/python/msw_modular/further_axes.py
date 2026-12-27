"""Fixed-polynomial lift tests with positive quotient degree. See FURTHER_AXES.md."""

import argparse
from collections import Counter, defaultdict
from math import ceil
from pathlib import Path

# isort: off
from common import read, write, key, name, lead, covers
from line_axes import front, load, extra_height, axis, extra, inspect_line
from dual_tests import quotients
from restricted import folder
from dual_poly import dual, combine, expand
from dual_release import constant, pieces


def source(k, src):
    used = {
        (int(z["r"]), int(z["d"])): int(z["first_untested_loss"])
        for z in read(src / "line_axes_sectors.csv")
    }
    for r, d, j, i in front(k, src):
        yield r, d, j, used.get((r, d), i), int((r, d) in used)


def discovery(k, src, out):
    X = name(k)
    results = []
    sectors = []
    tests = []
    obstacles = []
    for r, d, j, first, old in source(k, src):
        current = 1
        scans = []
        stop = "end"
        for i in range(first, ceil(-lead(k, r, d)) - j):
            attempts = []
            for depth in range(current, 4):
                E, L, reason = inspect_line(k, r, d, i, depth)
                if reason == "ok":
                    break
                attempts.append(f"{depth}={reason}")
                if not reason.startswith(
                    ("proper", "kernel", "full_pair", "twist_pair")
                ):
                    break
            if reason != "ok":
                stop = " ".join(attempts)
                break
            scans.append((i, depth))
            current = depth
        if not scans:
            continue
        sectors.append(
            (
                X,
                r,
                d,
                j + first,
                j + scans[-1][0],
                first,
                scans[-1][0] + 1,
                current,
                stop,
            )
        )
        for i, min_depth in [(first - 1, old), *scans]:
            E, L, reason = inspect_line(k, r, d, i, current)
            assert reason == "ok" and i >= 0, (r, d, i, current, reason)
            u = r, d, j + i
            check = i < first
            results.append((u, i, E, current, min_depth, check))
            if check:
                continue
            tests.extend((X, *u, i, *v) for v in L)
            for tag, x, y, cost, b, _, delta in L:
                if tag not in ("proper_lift", "kernel_lift"):
                    continue
                A = -delta if tag == "kernel_lift" else delta - k * (2 - r)
                possibilities = quotients(k, A, b)
                assert possibilities and all(
                    0 < c <= min_depth for c, h in possibilities
                )
                for c, h in possibilities:
                    obstacles.append((X, *u, i, tag, x, y, A, b, c, h))
    write(
        out / "further_axes_sectors.csv",
        "X r d first_j last_j first_loss first_untested_loss layers stops",
        sectors,
    )
    write(
        out / "further_axes_tests.csv",
        "X r d j loss test x y cost budget residual bound",
        tests,
    )
    write(
        out / "further_axes_lifts.csv",
        "X r d j loss source x y A extension_loss quotient_degree slack",
        obstacles,
    )
    return results


def earlier(src, suffix, *, further=False, restriction=False, extra_sources=()):
    old = {}
    prev = defaultdict(dict)
    stems = ["dual", "charged", "line_axes"]
    if further:
        stems.append("further_axes")
    if restriction:
        stems.append("restriction_axes")
    for stem in [*stems, *extra_sources]:
        flag = stem + suffix
        for row in read(src / f"{flag}_polar.csv"):
            if row["status"] != "check":
                old[key(row)] = row
        p = src / f"{flag}_terms.csv"
        if not p.exists():
            continue
        for row in read(p):
            z = tuple(
                tuple(map(int, a.split("_")[1:]))
                for a in [row["left"], row["right"]]
                if a
            )
            assert z not in prev[key(row)]
            prev[key(row)][z] = int(row["coefficient"])
    return old, prev


def compute(
    k,
    src,
    out,
    records,
    gv,
    prior=None,
    *,
    restriction=False,
    forced=None,
    title="forced_axes",
    extra_sources=(),
    terminal=False,
):
    suffix = "_gv" if gv else ""
    tag = ("restriction_axes" if restriction else "further_axes") + suffix
    if forced is not None:
        assert restriction
        tag = title + suffix
    X = name(k)
    B, rules = load(k, src, gv)
    extra_height(k, rules, gv, out)
    old, prev = earlier(
        src,
        suffix,
        further=restriction,
        restriction=forced is not None,
        extra_sources=extra_sources,
    )
    equations = {}
    data = []
    rows = []
    coeff = []

    def summand(r, d, loss, side, q, x, v, log):
        if forced is not None:
            return forced(k, r, d, loss, side, q, x, v, rules, gv, log)
        return axis(k, r, q, loss, x, v, rules)

    for u, i, E, depth, initial, is_test in records:
        r, d, _ = u
        t = old[u]
        assert int(t["loss"]) == i and all(
            old[h]["Omega"] == "0" for h, a in covers(k, *u)
        ), (u, t)
        left, right, total = dual(k, r, d, i, E, B, rules)
        other = []
        for pos, (side, q, x, v) in enumerate(extra(k, r, d, depth, terminal=terminal)):
            p, detail = summand(r, d, i, side, q, x, v, True)
            level = pos // 2 + 1
            if level > initial:
                assert not p, (X, u, i, side, level, initial, len(p))
                if is_test:
                    # The later orientations do not affect any previously accepted grade.
                    for m in range(i):
                        assert not summand(r, d, m, side, q, x, v, False)[0], (
                            u,
                            m,
                            side,
                            level,
                        )
            data.append(
                (X, *u, i, level, side, *detail, p.get((), 0), len(p.keys() - {()}))
            )
            other.append(p)
        eq = combine(total, *other)
        equations[u] = eq
        if gv:
            assert expand(prior[u], rules) == eq, (X, u)
        if is_test:
            expect = (
                constant(int(t["Omega"]))
                if t["status"] == "numeric"
                else expand(prev[u], rules)
            )
            assert t["status"] in ("numeric", "polynomial") and expect == eq, (
                X,
                u,
                len(eq),
                len(expect),
            )
            status = "check"
        else:
            assert t["status"] == "input" and t["parameter"]
            if any(eq):
                status = "polynomial"
                coeff.extend(pieces(X, u, eq))
            else:
                status = "numeric"
        v = "" if any(eq) else eq.get((), 0)
        rows.append(
            (
                X,
                *u,
                t["q_power"],
                i,
                status,
                t["parameter"],
                initial,
                depth,
                left.get((), 0),
                right.get((), 0),
                sum(z.get((), 0) for z in other),
                len(eq.keys() - {()}),
                v,
                0,
                v,
            )
        )
    write(
        out / f"{tag}_polar.csv",
        "X r d j q_power loss status parameter first_layers layers ordinary_constant complement_constant further_constant monomials Omega multicover bar_Omega",
        rows,
    )
    write(
        out / f"{tag}_pairs.csv",
        "X r d j loss layer side orientation x y cut cost budget signed_width first_difference differences constant monomials",
        data,
    )
    write(out / f"{tag}_terms.csv", "X r d j left right coefficient", coeff)
    print(X, tag, Counter(t[6] for t in rows), flush=True)
    return equations


def run(k, dest, gv):
    src = folder(name(k))
    out = src if dest is None else dest / name(k)
    records = discovery(k, src, out)
    prev = compute(k, src, out, records, False)
    if gv:
        compute(k, src, out, records, True, prev)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--k", nargs="+", type=int, choices=(2, 3, 5), default=(2, 3, 5))
    p.add_argument("--dest", type=Path)
    p.add_argument("--gv", action="store_true")
    a = p.parse_args()
    for k in a.k:
        run(k, a.dest, a.gv)
