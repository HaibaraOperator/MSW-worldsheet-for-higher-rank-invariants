"""All-order families in a cusp-normalized theta basis, with exact finite re-expansion checks."""

import argparse
from collections import defaultdict
from math import ceil
from pathlib import Path

from common import F, key, lead, name, read, sectors, write
from cusp_series import Cusp
from read_combined import assignment
from read_dual import coordinates
from read_six import locate

MODES = ("combined", "combined_gv")
HEADER = "X r kind column J_power d j q_power coefficient origin_bar"
CHECK = "X r mode parameters independent_poles variable_poles polar_moments nonnegative_orders moments polynomial_terms checked_coefficients"


def depth(k, r, src):
    """Common nonnegative orders available in all folded sectors."""
    if r <= 2:
        return 10
    if r == 3:
        return min(201 - ceil(-lead(k, r, d)) for d in sectors(k, r))
    if r <= 6:
        return min(
            int(t["stop"]) for t in read(src / f"{name(k)}_r{r}_longer_ranges.csv")
        )
    if r == 7:
        return {2: 20, 3: 19, 5: 12}[k]
    if r == 8:
        return {2: 5, 3: 3, 5: 5}[k]
    if k == 2 and r == 9:
        return 2
    return 0


def origin(src, k, r, mode):
    fields = coordinates(src, r, mode)
    data = {
        (d, j): (v, state)
        for X, a, d, j, _, state, _, _, v in assignment(
            src, name(k), r, dict.fromkeys(fields, 0), mode == "combined_gv", "longer"
        )
        if a == r
    }
    return data, len(fields)


def filename(r, mode):
    return f"modular_form_r{r}_{mode}.csv" if r >= 7 else f"cusp_low_{mode}.csv"


def compile_one(u, src, mode):
    k, r = u.b.k, u.b.r
    X = name(k)
    raw, size = origin(src, k, r, mode)
    data = {z: raw[z][0] for z in u.indices}
    P, M = u.transform(data)
    u.cross_check(data, P, M)
    rows = []
    for (d, j), v in sorted(data.items()):
        state = raw[d, j][1]
        if state == "numeric":
            continue
        if (d, j) in u.indep:
            assert state in ("input", "polynomial")
            role = "independent"
        elif (d, j) in u.p:
            assert state == "dependent"
            role = "pivot"
        else:
            assert state == "continued"
            if r <= 2:
                continue
            role = "continued"
        rows.append([X, r, role, "", "", d, j, lead(k, r, d) + j, "", v])
    count = sum(t[2] == "independent" for t in rows)
    for (i, t), x in sorted(P.items()):
        rows.append([X, r, "polynomial", i, t, "", "", "", x, ""])
    for (i, t), x in sorted(M.items()):
        rows.append([X, r, "moment", i, -t, "", "", "", x, ""])
    summary = [
        X,
        r,
        mode,
        size,
        len(u.indep),
        count,
        len(u.p),
        u.extra,
        len(M),
        len(P),
        len(data),
    ]
    print(*summary, flush=True)
    return rows, summary


def build(k, src, out, start, stop):
    if start < 7 and (start > 1 or stop < 6):
        raise ValueError("Generate the lower file at ranks one through six together")
    totals = []
    low = defaultdict(list)
    for r in range(start, stop + 1):
        u = Cusp(k, r, depth(k, r, src), src)
        for mode in MODES:
            rows, summary = compile_one(u, src, mode)
            totals.append(summary)
            if r >= 7:
                write(out / filename(r, mode), HEADER, rows)
            else:
                low[mode].extend(rows)
        if r == 6:
            for mode in MODES:
                write(out / filename(r, mode), HEADER, low[mode])
        del u
    if start == 1 and stop == 10:
        write(out / "cusp_forms_check.csv", CHECK, totals)


def specialize(u, path, mode, values, only_polynomial=False):
    """Translate rational coefficients into the reference chart in the CSV."""
    r = u.b.r
    use = u.indep if only_polynomial else u.indices
    if values.keys() != use:
        raise ValueError("Incomplete or excess Fourier data")
    P = {}
    M = {}
    changes = dict.fromkeys(use, F(0))
    seen = set()
    for t in read(path / filename(r, mode)):
        if int(t["r"]) != r:
            continue
        assert t["X"] == name(u.b.k)
        kind = t["kind"]
        if kind in ("polynomial", "moment"):
            i = int(t["column"])
            v = int(t["J_power"])
            x = F(t["coefficient"])
            if kind == "polynomial":
                assert v >= 0 and (i, v) not in P
                P[i, v] = x
            else:
                assert v < 0 and (i, -v) not in M
                M[i, -v] = x
        else:
            z = key(t)[1:]
            assert z in u.indices and z not in seen
            seen.add(z)
            assert F(t["q_power"]) == lead(u.b.k, r, z[0]) + z[1]
            assert kind == (
                "independent" if z in u.indep else "pivot" if z in u.p else "continued"
            )
            if z in use:
                changes[z] = values[z] - F(t["origin_bar"])
    assert M.keys() == u.moments
    dp, dm = u.transform(changes, only_polynomial)
    for z, c in dp.items():
        P[z] = P.get(z, F(0)) + c
    if only_polynomial:
        M = {}
    else:
        for z, c in dm.items():
            M[z] += c
    return {z: x for z, x in P.items() if x}, M


def test(k, src, path, ranks):
    """Independent rational data exercise all columns, including ten postpolar orders."""
    out = []
    for r in ranks:
        u = Cusp(k, r, 10, src)
        data = {
            (d, j): F((d * 53 - j * 77 + 1) % 61 - 30, 1 + (d + 2 * j) % 5)
            for d, j in u.indices
        }
        P, M = u.transform(data)
        u.cross_check(data, P, M)
        out.append([name(k), r, len(data), len(u.indep), len(M), len(P), 10])
        print(*out[-1], flush=True)
        del u
    if list(ranks) == list(range(1, 11)):
        write(
            path / "cusp_transform_check.csv",
            "X r test_rows independent_poles test_moments polynomial_terms test_nonnegative_orders",
            out,
        )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("k", type=int, choices=(2, 3, 5), nargs="+")
    p.add_argument("--start", type=int, choices=range(1, 11), default=1)
    p.add_argument("--stop", type=int, choices=range(1, 11), default=10)
    p.add_argument("--dest", type=Path)
    p.add_argument(
        "--test",
        action="store_true",
        help="Use artificial rational data in place of all published coefficients",
    )
    a = p.parse_args()
    if a.stop < a.start:
        p.error("Empty range")
    for k in a.k:
        src = locate(name(k))
        out = src if a.dest is None else a.dest / name(k)
        if a.test:
            test(k, src, out, range(a.start, a.stop + 1))
        else:
            build(k, src, out, a.start, a.stop)
