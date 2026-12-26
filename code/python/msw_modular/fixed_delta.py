"""Propagate the fixed X5 sign changes through rank nine. See FIXED_DELTA.md."""

import argparse
from collections import defaultdict
from pathlib import Path

from charges import back, lift, load_kernel
from common import ROOT, F, integral, key, lead, polar, read, write
from export import data, directory, found, label
from read_dual import shifts
from reduce_two import span
from response import coupling, target_rows
from transpose import adjoint
from wide3 import mixed


def add(row, h, t=1):
    for a, c in h.items():
        if c:
            row[a] += t * c


def transfer(r, h, deltas, lib, alt):
    """Push coefficient functionals down to the rank-six fixed pole."""
    k = 5
    known = found(k)
    bases = {s: data(k, s, known)[:2] for s in range(6, r + 1)}
    t = target_rows(*bases[r], h)
    orders = [defaultdict(F) for _ in t]
    U = {}
    W = {}
    forms = {s: [defaultdict(F) for _ in t] for s in bases}
    for row, v in zip(forms[r], t, strict=True):
        row[v] = F(1)
    for s in range(r, 5, -1):
        b, p = bases[s]
        u = U[s] = adjoint(b, p, forms[s])[0]
        w = W[s] = []
        for f, z, out in zip(forms[s], u, orders, strict=True):
            out[()] += sum(v * deltas.get((s, *a), 0) for a, v in z.items())
            assert not set(z) & set(p)
            add(f, z, -1)
            w.append({a: v for a, v in f.items() if v})
        if s == 6:
            continue
        m = max(j for row in w for d, j in row)
        if s == 9:
            assert not h
            ops = load_kernel(ROOT / "basis" / "extra" / f"X5_block_9_0_{int(alt)}.csv")
        else:
            ops = [lift(coupling(k, s, m, 2 if r == 7 and not alt else 0))]
            if s == 8:
                ops.append(lift(span(k, s - 2, m, lib, alt)))
        for j, op in enumerate(ops):
            for f, x in zip(forms[s - 1 - j], back(op, w), strict=True):
                add(f, x)
    for row in orders:
        row[()] = integral(row[()])
    return t, U, W, orders


def check(k, r, t, U, src):
    """Compare with all previously published upper-rank linear derivatives."""
    groups = ["response", "response_two", "response_three"]
    known = found(k)
    for step in range(1, r - 5):
        s = r - step
        expected = {
            (key(x)[1:], (int(x["input_d"]), int(x["input_j"]))): int(x["coefficient"])
            for x in read(src / (groups[step - 1] + ".csv"))
            if int(x["r"]) == r and not x.get("rank3_d")
        }
        actual = {
            (u, z): integral(v)
            for u, row in zip(t, U[s])
            for z, v in row.items()
            if v and (s, *z) not in known and lead(k, r, u[0]) + u[1] < 0
        }
        assert actual == expected, (
            r,
            s,
            len(actual),
            len(expected),
            list(actual.keys() ^ expected.keys())[:2],
        )
        print("checked", r, s, len(actual), flush=True)


def derivative(t, w, orders, src):
    # Keep exactly one normally fixed column in the mixed calculation.
    # Pivot selection is frozen by the original bases in that routine.
    pivots = data(5, 6, found(5))[1]
    known = found(5)
    z = (6, 13, 23)
    assert z in known and z[1:] not in pivots
    assert (
        min(lead(5, 6, d) + j for d, j in polar(5, 6) if (6, d, j) not in known)
        < lead(5, 6, 13) + 23
    )
    delta = shifts(src)[z]
    expected = {
        (
            key(x)[1:],
            (int(x["input_d"]), int(x["input_j"])),
            (int(x["rank3_d"]), int(x["rank3_j"])),
        ): int(x["coefficient"])
        for x in read(src / "response_three.csv")
        if int(x["r"]) == 9 and x["rank3_d"]
    }
    allcols = {q: a for q, a in known.items() if q != z}
    # Removing the pole from the allocation list must not change any pivot.
    assert data(5, 6, allcols)[1] == pivots
    assert data(5, 3, allcols)[1] == data(5, 3, known)[1]
    for a, Q in mixed(5, 9, w, allcols):
        for u, row, out in zip(t, Q, orders, strict=True):
            out[(label(3, *a),)] = integral(row.get(z[1:], 0)) * delta
            for i, c in row.items():
                if i != z[1:]:
                    assert c == expected.pop((u, i, a))
        print("mixed", a, len(expected), flush=True)
    assert not expected


def compute(src, dest, r, h, lib):
    delta = shifts(src)
    t, U, W, out = transfer(r, h, delta, lib, True)
    t1, U1, _, out1 = transfer(r, h, delta, lib, False)
    assert out == out1 and t == t1, (
        r,
        [(u, x, y) for u, x, y in zip(t, out, out1) if x != y][:1],
    )
    known = found(5)
    for s in U:
        # The convolution blocks are only generated down to the leading
        # free exponent of the source rank. Earlier poles cannot vary here.
        start = min(lead(5, s, d) + j for d, j in polar(5, s) if (s, d, j) not in known)
        assert all(lead(5, s, d) + j >= start for a, d, j in delta if a == s)
        diff = [
            (v, u)
            for v, f, g in zip(t, U[s], U1[s])
            for u in f.keys() | g.keys()
            if f.get(u, 0) != g.get(u, 0) and lead(5, s, u[0]) + u[1] >= start
        ]
        assert not diff, (r, s, len(diff), diff[:2])
    check(5, r, t, U, src)
    if r == 9:
        derivative(t, W[r], out, src)
    rows = []
    for u, orders in zip(t, out, strict=True):
        for a, c in sorted(orders.items()):
            if c or not a:
                rows.append(
                    ("X5", r, *u, lead(5, r, u[0]) + u[1], a[0] if a else "", c)
                )
    write(dest / f"r{r}_fixed_delta.csv", "X r d j q_power parameter delta_Omega", rows)
    print(r, len(t), len(rows), sum(bool(z[-1]) for z in rows), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--rank", nargs="+", type=int, default=[6, 7, 8, 9])
    p.add_argument("--lib", default="bands.dll")
    p.add_argument("--dest", type=Path)
    p.add_argument("--pivots", action="store_true")
    a = p.parse_args()
    s = directory(5)
    for r in a.rank:
        compute(
            s, a.dest or s, r, 0 if a.pivots else {6: 15, 7: 9, 8: 5, 9: 0}[r], a.lib
        )
