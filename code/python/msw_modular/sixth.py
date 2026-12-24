"""Test and integrate the twice reduced polar functionals."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from time import perf_counter

from flint import acb_mat, arb, ctx

from check_period import arc, basis_value, real
from common import ROOT, F, key, lead, name, read, write
from export import data, directory, found
from extend_four import fourth
from four import cover, lower
from interpolate import periods
from next_two import back
from reduce_two import evaluate, evaluation, span
from response import maps, variation


def special(k, r, lib, depth, alt=True):
    known = found(k)
    dest = directory(k)
    low = lower(k)
    tables = {
        i: {
            key(t)[1:]: t
            for t in (fourth(k) if i == 4 else read(dest / f"{name(k)}_r{i}_{ext}.csv"))
        }
        for i, ext in ((3, "j100"), (4, "first10"), (5, "first7"))
        if i < r
    }
    for u, t in tables[3].items():
        low[3, *u] = int(t["Omega_constant"])
    crit, U, _D, M = maps(k, r, known, depth)
    forms = [{**{u: -a for u, a in w.items()}, t: F(1)} for t, w in zip(crit, U)]
    top = max(j for w in forms for d, j in w)
    difference = back(span(k, r - 2, top, lib, alt), forms)
    adj = variation(k, r, forms)
    preset = {z: F(q["bar_Omega_constant"]) for z, q in tables[r - 1].items()}
    out = []
    for t, u, op, prev, q in zip(crit, U, adj, difference, M, strict=True):
        c = cover(k, (r, *t), low)
        base = (
            sum(
                v * (known[r, *z][3] if (r, *z) in known else cover(k, (r, *z), low))
                for z, v in u.items()
            )
            - c
        )
        term = sum(v * preset[z] for z, v in op.items())
        term2 = sum(
            v * F(tables[r - 2][z]["bar_Omega_constant"]) for z, v in prev.items()
        )
        out.append((t, c, base, term, term2, q))
    return out


def compute(k, r, depth, lib, opts, alt=True):
    order, narc, neta, cut, bits, L, levels = opts
    ctx.prec = bits
    tic = perf_counter()
    M = evaluation(k, r - 2, L, lib, alt)
    print(name(k), "kernel", round(perf_counter() - tic, 1), flush=True)
    b = data(k, r, found(k))[0]
    got = {ij: arb(0) for ij in periods(b, b.top + depth)}
    for ix, (tau, dt) in enumerate(arc(narc)):
        residual = evaluate(k, r, tau, order, neta, cut, levels, M)
        V, J, dJ = basis_value(b, tau, order)
        val = V.solve(acb_mat([[x] for x in residual]))
        W = [(dJ * dt).real / arb.pi()]
        for _ in range(b.top + depth):
            W.append(W[-1] * J)
        for i, u in got:
            got[i, u] += W[u - 1] * val[i, 0].imag
        if ix < 2 or not (ix + 1) % 20:
            print(name(k), "arc", ix + 1, round(perf_counter() - tic, 1), flush=True)
    vals = special(k, r, lib, depth, alt)
    result = []
    for t, c, base, s1, s2, q in vals:
        anomaly = sum((real(v) * got[ij] for ij, v in q.items()), arb(0))
        omega = real(base + s1 + s2) + anomaly
        n = (omega.mid() + real(F(1, 2))).floor().unique_fmpz()
        assert n is not None and omega.is_finite(), (k, t, omega)
        distance = float(abs(omega - int(n)).upper())
        result.append(
            (
                r,
                *t,
                lead(k, r, t[0]) + t[1],
                int(n),
                c,
                base,
                s1,
                s2,
                F(int(n)) - base - s1 - s2,
                distance,
            )
        )
    print(
        name(k),
        "distance by power",
        [
            max([v[-1] for v in result if i <= v[3] < i + 1] or [0])
            for i in range(-1, depth)
        ],
        flush=True,
    )
    hdr = "r d j q_power Omega_candidate multicover polar_contribution adjacent two reduced_anomaly_candidate residual"
    path = (
        ROOT / "basis" / "extra" / f"{name(k)}_r{r}_twice{narc}_{neta}_{int(alt)}.csv"
    )
    write(path, hdr, result)
    if r == 5:
        expect = {
            key(t): int(t["Omega_constant"])
            for t in read(directory(k) / f"{name(k)}_r5_first7.csv")
        }
        print(
            name(k),
            "rank5 differences",
            sum(expect[tuple(row[:3])] != row[4] for row in result),
        )
    return name(k), len(vals), max(v[-1] for v in result)


def run(job):
    return compute(*job)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument(
        "--opts", type=int, nargs=7, default=[172, 132, 70, 122, 780, 150, 8]
    )
    p.add_argument("--k", type=int, nargs="+", default=[2, 3, 5])
    p.add_argument("--depth", type=int, default=4)
    p.add_argument("--r", type=int, default=6)
    p.add_argument("--lib", required=True)
    p.add_argument("--threads", type=int, default=3)
    args = p.parse_args()
    with ProcessPoolExecutor(args.threads) as pool:
        print(
            list(
                pool.map(
                    run, [(k, args.r, args.depth, args.lib, args.opts) for k in args.k]
                )
            )
        )
