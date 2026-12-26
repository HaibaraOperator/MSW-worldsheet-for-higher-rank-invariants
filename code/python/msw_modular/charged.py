"""Charged polar extensions from tests on auxiliary ideals. See CHARGED.md."""

import argparse
from collections import Counter, defaultdict
from math import ceil, floor
from pathlib import Path

from charged_height import add
from common import F, covers, key, lead, name, read, write
from dual_curves import hyp, lin_sum, numbers
from dual_poly import dual, expand
from dual_release import constant, pieces
from dual_tests import inspect
from incidence import start, support
from neutral_frames import factors
from restricted import folder
from surface_flags import factors as initial
from surface_flags import threshold


def load(k, src, gv, audit=None):
    B = factors(k, src, gv)
    # The boundary export only records the terms required by the older test.
    seed = initial(k)
    for t in read(src / "hyperplane_factors.csv"):
        if t["status"] == "new":
            seed[int(t["degree"]), int(t["loss"])] = int(t["B"])
    for z, v in seed.items():
        if B.setdefault(z, v) != v:
            assert k == 5 and z in {(13, 3), (17, 3), (6, 3)}
    rules = {z: {None: v} if v else {} for z, v in B.items()}
    for t in read(src / "dual_curve_flags.csv"):
        z = n, i = int(t["degree"]), int(t["loss"])
        row = hyp(k, n, i, int(t["residual"]), rules)
        row = lin_sum([(1, row), (int(t["extra"]), {None: 1})])
        assert rules.setdefault(z, row) == row, (k, z)
    if not gv:
        assert numbers(rules) == B
    add(k, src, rules, audit)
    return numbers(rules), rules


def tests(k, src, out):
    m = name(k)
    result = []
    checks = []
    audit = []
    flags = []
    for t in read(src / "dual_sectors.csv"):
        r, d, i = map(int, (t["r"], t["d"], t["first_untested_loss"]))
        if d == 0:
            continue
        j0 = floor(start(k, r, d))
        assert j0 == int(t["start_j"]) and int(t["last_j"]) == j0 + i - 1
        why = "end"
        marks = Counter()
        l = i
        while l + j0 < ceil(-lead(k, r, d)):
            E, L, why = inspect(k, r, d, l, slices=True)
            if why != "ok":
                break
            u = (r, d, j0 + l)
            marks.update(z[0] for z in L)
            result.append((u, l, E, L))
            for tag, x, y, c, _ in E:
                flags.append((m, *u, l, x, y, c, support(k, r, d) - l - r * x))
            l += 1
            why = "end"
        if l == i:
            continue
        # Re-evaluate the previous endpoint with the original tests.
        assert i > 0
        E, L, prev = inspect(k, r, d, i - 1)
        assert prev == "ok"
        result.insert(len(result) - (l - i), ((r, d, j0 + i - 1), i - 1, E, L))
        checks.extend((m, r, d, j0 + l - 1, l - 1, *z) for z in result[-1][-1])
        audit.append(
            (
                m,
                r,
                d,
                j0 + i,
                j0 + l - 1,
                i,
                l,
                t["reason"],
                why,
                *[
                    marks[t]
                    for t in (
                        "positive_slice",
                        "negative_slice",
                        "torsion_slope",
                        "proper_high",
                        "full_high",
                    )
                ],
            )
        )
        print(m, r, d, i, l - 1, why, flush=True)
    write(
        out / "charged_sectors.csv",
        "X r d first_j last_j first_loss first_untested_loss previous reason positive_slice negative_slice torsion_slope proper_high full_high",
        audit,
    )
    write(
        out / "charged_checks.csv",
        "X r d j loss test x y cost budget residual bound",
        checks,
    )
    write(out / "charged_pairs.csv", "X r d j loss x y cost width", flags)
    return result


def calculate(k, src, out, cases, gv, geometry=None):
    m = name(k)
    suffix = "_gv" if gv else ""
    tag = "charged" + suffix
    base = "dual" + suffix
    B, rules = load(k, src, gv, out / (tag + "_height.csv"))
    old = {key(t): t for t in read(src / (base + "_polar.csv"))}
    prev = defaultdict(dict)
    if not gv:
        for t in read(src / "dual_terms.csv"):
            mon = tuple(
                tuple(map(int, z.split("_")[1:])) for z in (t["left"], t["right"]) if z
            )
            prev[key(t)][mon] = int(t["coefficient"])
    rows = []
    totals = Counter()
    eq = {}
    terms = []
    unknown = set()
    for u, i, E, L in cases:
        r, d, _ = u
        t = old[u]
        assert int(t["loss"]) == i
        assert all(old[v]["Omega"] == "0" for v, _ in covers(k, *u)), (k, u, t)
        left, right, row = dual(k, r, d, i, E, B, rules)
        if gv:
            assert expand(geometry[u], rules) == row, (u, geometry[u], row)
        eq[u] = row
        if t["status"] != "input":
            assert t["multicover"] == "0"
            if t["status"] == "numeric":
                assert row == constant(int(t["Omega"])), (k, u, row, t)
            else:
                assert t["status"] == "polynomial" and row == prev[u], (
                    k,
                    u,
                    t,
                    list(prev[u].keys() ^ row.keys())[:5],
                )
            status = "check"
        elif any(row):
            status = "polynomial"
            unknown.update(z for mon in row for z in mon)
            terms.extend(pieces(m, u, row))
        else:
            status = "numeric"
        H = F((r - 1) * (k * r - 2 * d), 2 * r)
        equal = bool(H) and H.denominator == 1 and threshold(k, k * r - d, int(H)) <= i
        totals[status] += 1
        omega = "" if any(row) else row.get((), 0)
        rows.append(
            (
                m,
                *u,
                t["q_power"],
                i,
                status,
                t["parameter"],
                int(equal),
                int(any(z[0] == "proper_high" for z in L)),
                left.get((), 0),
                right.get((), 0),
                len(row.keys() - {()}),
                omega,
                0,
                omega,
            )
        )
    write(
        out / (tag + "_polar.csv"),
        "X r d j q_power loss status parameter equal_axis proper_high ordinary_constant complement_constant monomials Omega multicover bar_Omega",
        rows,
    )
    if terms or not gv:
        write(out / (tag + "_terms.csv"), "X r d j left right coefficient", terms)
    print(
        m,
        tag,
        totals,
        "curves",
        len(unknown),
        sorted(unknown)[:4],
        sorted(unknown)[-4:],
        flush=True,
    )
    return eq


def run(k, out, gv):
    src = folder(name(k))
    out = src if out is None else out / name(k)
    cases = tests(k, src, out)
    a = calculate(k, src, out, cases, False)
    if gv:
        calculate(k, src, out, cases, True, a)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--k", type=int, nargs="+", choices=(5, 3, 2), default=(2, 3, 5))
    p.add_argument("--dest", type=Path)
    p.add_argument("--gv", action="store_true")
    a = p.parse_args()
    for k in a.k:
        run(k, a.dest, a.gv)
