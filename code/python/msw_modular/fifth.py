"""Cauchy calculation of the rank-five origin using known lower jets."""

from concurrent.futures import ProcessPoolExecutor
from time import perf_counter

from flint import acb_mat, arb, ctx

from check_period import arc, basis_value, real
from common import ROOT, F, key, lead, name, read, write
from export import data, directory, found
from four import cover, lower
from interpolate import periods
from reduced import evaluate
from response import maps, variation


def integral_origin(k, depth, options, variant=0, r=5):
    order, narc, neta, cut, bits, sub = options
    ctx.prec = bits
    known = found(k)
    low = lower(k)
    targets, U, _D, period = maps(k, r, known, depth)
    forms = [{**{u: -x for u, x in row.items()}, v: F(1)} for v, row in zip(targets, U)]
    reduced = variation(k, r, forms, variant)
    file = directory(k) / (
        f"{name(k)}_r4_first10.csv" if r == 5 else f"{name(k)}_r3_j100.csv"
    )
    prev = {key(v)[1:]: F(v["bar_Omega_constant"]) for v in read(file)}
    b = data(k, r, known)[0]
    got = {ij: arb(0) for ij in periods(b, b.top + depth)}
    tic = perf_counter()
    for ix, (tau, dt) in enumerate(arc(narc)):
        L = evaluate(k, r, tau, order, neta, cut, sub, variant)
        V, J, dJ = basis_value(b, tau, order)
        y = V.solve(acb_mat([[z] for z in L[r]]))
        weight = (dJ * dt).real / arb.pi()
        W = [weight]
        for _ in range(b.top + depth):
            W.append(W[-1] * J)
        for i, u in got:
            got[i, u] += W[u - 1] * y[i, 0].imag
        if ix < 2 or not (ix + 1) % 20:
            print(name(k), "arc", ix + 1, round(perf_counter() - tic, 1), flush=True)
    result = []
    for t, u, part, q in zip(targets, U, reduced, period):
        value = sum(
            v * (known[r, *z][3] if (r, *z) in known else cover(k, (r, *z), low))
            for z, v in u.items()
        ) - cover(k, (r, *t), low)
        gauged = sum(prev[z] * v for z, v in part.items())
        anomaly = sum((real(v) * got[ij] for ij, v in q.items()), arb(0))
        omega = real(value + gauged) + anomaly
        n = (omega.mid() + real(F(1, 2))).floor().unique_fmpz()
        assert n is not None and omega.is_finite(), (k, t, omega)
        distance = float(abs(omega - int(n)).upper())
        result.append(
            (
                r,
                *t,
                lead(k, r, t[0]) + t[1],
                int(n),
                cover(k, (r, *t), low),
                value,
                gauged,
                F(int(n)) - value - gauged,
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
    hdr = "r d j q_power Omega_candidate multicover polar_contribution adjacent reduced_anomaly_candidate residual"
    path = ROOT / "basis" / "extra" / f"{name(k)}_r{r}_red{narc}_{neta}_{variant}.csv"
    write(path, hdr, result)
    if r == 4:
        table = {
            key(t): int(t["Omega_constant"])
            for t in read(directory(k) / f"{name(k)}_r4_first10.csv")
        }
        assert all(table[tuple(t[:3])] == t[4] for t in result)
        print(k, "rank 4 independent check passed", flush=True)
    return (name(k), r, depth, *options, variant, max(v[-1] for v in result))


def run(job):
    return integral_origin(*job)


if __name__ == "__main__":
    import argparse

    p = argparse.ArgumentParser()
    p.add_argument("--opts", type=int, nargs=6, default=[140, 84, 42, 90, 540, 1])
    p.add_argument("--k", type=int, nargs="+", default=[2, 3, 5])
    p.add_argument("--depth", type=int, default=7)
    p.add_argument("--var", type=int, default=0)
    p.add_argument("--r", type=int, default=5)
    opt = p.parse_args()
    with ProcessPoolExecutor(3) as pool:
        print(
            list(
                pool.map(run, [(k, opt.depth, opt.opts, opt.var, opt.r) for k in opt.k])
            )
        )
