"""Recover the rank-four affine origin by the exact period formula.

Use independent exact response columns, then check the integral candidates
at multiple quadratures. See FOUR.md for the role of integrality.
"""

from concurrent.futures import ProcessPoolExecutor
from time import perf_counter

from flint import acb_mat, arb, ctx

from check_period import arc, basis_value, real
from common import ROOT, F, covers, key, lead, name, read, write
from export import data, directory, found
from interpolate import diagnostics, periods
from panels import correction, initial
from response import maps


def lower(k):
    known = {}
    for r in (1, 2):
        for t in read(directory(k) / f"{name(k)}_r{r}_j1000.csv"):
            known[key(t)] = int(t["Omega"])
    return known


def cover(k, u, values):
    return sum((F(values[t], n * n) for t, n in covers(k, *u)), F(0))


def evaluate(k, options, progress=True, depth=10):
    order, narc, neta, cut, bits, sub = options
    ctx.prec = bits
    known = found(k)
    low = lower(k)
    _b, _p, _, _ = data(k, 4, known)
    targets, U, _D, period = maps(k, 4, known, depth)
    B = {r: data(k, r, known)[0] for r in (2, 3, 4)}
    M = {r: diagnostics(k, r, t.top + 1)[1] for r, t in B.items() if r < 4}
    got = {
        r: {ij: arb(0) for ij in (M[r] if r < 4 else periods(t, t.top + depth))}
        for r, t in B.items()
    }
    t0 = perf_counter()
    for ix, (tau, dt) in enumerate(arc(narc)):
        h = initial(k, 4, tau, order)
        extra = correction(k, 4, tau, h, neta, cut, 7, sub)
        for r, t in B.items():
            V, J, dJ = basis_value(t, tau, order)
            y = V.solve(acb_mat([[z] for z in extra[r]]))
            weight = (dJ * dt).real / arb.pi()
            W = [weight]
            for i in range(t.top + depth):
                W.append(W[-1] * J)
            for i, u in got[r]:
                got[r][i, u] += W[u - 1] * y[i, 0].imag
        if progress and (ix < 2 or (ix + 1) % 20 == 0):
            print(name(k), "arc", ix + 1, round(perf_counter() - t0, 1), flush=True)
    err = {
        r: max(
            float(abs(got[r][ij] - real(v)).upper() / (abs(real(v)) + 1))
            for ij, v in M[r].items()
        )
        for r in (2, 3)
    }
    result = []
    for t, u, q in zip(targets, U, period):
        value = sum(
            v * (known[4, *z][3] if (4, *z) in known else cover(k, (4, *z), low))
            for z, v in u.items()
        ) - cover(k, (4, *t), low)
        anomaly = sum((real(v) * got[4][ij] for ij, v in q.items()), arb(0))
        omega = real(value) + anomaly
        n = (omega.mid() + real(F(1, 2))).floor().unique_fmpz()
        assert n is not None, (k, t, omega)
        distance = float(abs(omega - int(n)).upper())
        result.append(
            (
                4,
                *t,
                lead(k, 4, t[0]) + t[1],
                int(n),
                cover(k, (4, *t), low),
                value,
                F(int(n)) - value,
                distance,
            )
        )
    print(
        name(k),
        "checks",
        err,
        "distance by power",
        [
            max([v[-1] for v in result if i <= v[3] < i + 1] or [0])
            for i in range(-1, depth)
        ],
        flush=True,
    )
    hdr = "r d j q_power Omega_candidate multicover polar_contribution anomaly_candidate residual"
    path = ROOT / "basis" / "extra" / f"{name(k)}_r4_{narc}_{neta}.csv"
    write(path, hdr, result)
    return (name(k), *options, *err.values(), max(v[-1] for v in result))


def run(job):
    return evaluate(*job)


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser()
    parser.add_argument("--opts", type=int, nargs=6, default=[160, 96, 54, 92, 560, 1])
    parser.add_argument("--k", type=int, nargs="+", default=[2, 3, 5])
    parser.add_argument("--depth", type=int, default=10)
    opt = parser.parse_args()
    with ProcessPoolExecutor(3) as pool:
        stats = list(pool.map(run, [(k, opt.opts, True, opt.depth) for k in opt.k]))
    print(stats)
