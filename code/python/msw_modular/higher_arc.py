"""Integrate the twice reduced origin at ranks six to ten. Save all moments once."""

import argparse
from time import perf_counter

from common import ROOT, name, read, write
from export import data, found
from flint import acb_mat, arb, ctx
from interpolate import periods
from panels import initial
from reduce_two import evaluate, evaluation
from response import maps

from check_period import arc, basis_value, real
from contour import load


def path(k, tag, r=7):
    return ROOT / "basis" / "extra" / f"{name(k)}_r{r}_arc_{tag}.csv"


def calc(k, opts, depth, tag, series, lib, r):
    order, narc, neta, cut, bits, L, levels = opts
    ctx.prec = bits
    tic = perf_counter()
    b = data(k, r, found(k))[0]
    table = {
        j: load(k, j, series, m)[2] for j, m in zip(range(4, r - 2), [10, 7, 4, 4])
    }
    M = evaluation(k, r - 2, L, lib, True)
    print(name(k), "M", round(perf_counter() - tic, 2), flush=True)
    got = {ij: arb(0) for ij in periods(b, b.top + depth)}
    for idx, (tau, dt) in enumerate(arc(narc)):
        H = initial(k, 4, tau, order)
        for j, v in table.items():
            H[j] = v(tau)
        extra = evaluate(k, r, tau, order, neta, cut, levels, M, h=H)
        V, J, dJ = basis_value(b, tau, 286 if (r >= 8 or (r == 7 and tag == "refined")) and order >= 200 else order)
        val = V.solve(acb_mat([[x] for x in extra]))
        W = [(dJ * dt).real / arb.pi()]
        for _ in range(b.top + depth):
            W.append(W[-1] * J)
        for i, u in got:
            got[i, u] += W[u - 1] * val[i, 0].imag
        if idx < 2 or not (idx + 1) % 20:
            print(name(k), "arc", idx + 1, round(perf_counter() - tic, 1), flush=True)
    result = []
    for (i, u), v in sorted(got.items()):
        assert v.is_finite()
        a, j = v.mid().man_exp()
        result.append([i, u, a, j, v.rad().str(15)])
    write(path(k, tag, r), "column u mantissa exponent radius", result)
    print(
        name(k),
        len(result),
        "moments",
        "seconds",
        round(perf_counter() - tic, 2),
        flush=True,
    )


def reload(k, tag, r=7):
    rows = read(path(k, tag, r))

    def decode(t):
        p = arb(int(t["mantissa"])) * arb(2) ** int(t["exponent"])
        return p + arb(0, arb(t["radius"]).upper() * 2)

    return {(int(t["column"]), int(t["u"])): decode(t) for t in rows}


def report(k, tag, depth, r=7):
    ctx.prec = 1400
    t, _U, _D, Z = maps(k, r, found(k), depth)
    raw = reload(k, tag, r)
    table = []
    for tgt, row in zip(t, Z):
        x = sum((real(v) * raw[w] for w, v in row.items()), arb(0))
        table.append((tgt, x))
    print(
        name(k),
        tag,
        "max radius",
        max(float(v.rad().upper()) for u, v in table),
        "max size",
        max(float(abs(v).upper()) for u, v in table),
        flush=True,
    )
    return table


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("k", type=int, nargs="+")
    p.add_argument("--rank", type=int, default=8)
    p.add_argument(
        "--opts", type=int, nargs=7, default=[200, 160, 90, 135, 858, 174, 8]
    )
    p.add_argument("--depth", type=int, default=4)
    p.add_argument("--series", default="fine")
    p.add_argument("--tag", default="trial")
    p.add_argument("--lib", default="bands.dll")
    a = p.parse_args()
    for k in a.k:
        calc(k, a.opts, a.depth, a.tag, a.series, a.lib, a.rank)
        report(k, a.tag, a.depth, a.rank)
