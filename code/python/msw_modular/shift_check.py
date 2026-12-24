"""Test two alternate rank-five series against the analytic anomaly."""

from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from time import perf_counter

from flint import acb_mat, acb_poly, arb, ctx

from check_period import I, arc, basis_value, rat, real
from common import F, key, lead, name, read, sectors
from export import data, directory, found
from interpolate import periods
from panels import initial
from reduced import evaluate
from response import maps, variation


def test(k, trial=False):
    ctx.prec = 560
    source = directory(k)
    answer = Path("preview") / name(k) if trial else source
    known = found(k)
    b = data(k, 5, known)[0]
    depth = 4
    targets, U, _, M = maps(k, 5, known, depth)
    forms = [{**{u: -v for u, v in row.items()}, t: F(1)} for t, row in zip(targets, U)]
    K = variation(k, 5, forms, 1)
    rr = [
        read(source / (name(k) + f"_r{r}_{ext}.csv"))
        for r, ext in ((3, "j100"), (4, "first10"))
    ]
    rr.append(read(answer / (name(k) + "_r5_first7.csv")))
    fields = [z for z in rr[2][0] if z.startswith("u_")]
    delta = {z: ((-1) ** j) * (j % 9 + 1) for j, z in enumerate(fields)}

    def shifted(t):
        return F(t["bar_Omega_constant"]) + sum(
            int(v) * delta[z] for z, v in t.items() if z in delta
        )

    tables = [{key(t)[1:]: shifted(t) for t in rows} for rows in rr]
    v3, v4, v5 = tables
    P = [acb_poly([rat(v3[d, j]) for j in range(101)]) for d in sectors(k, 3)]
    got = {ij: arb(0) for ij in periods(b, b.top + depth)}
    tic = perf_counter()
    for ix, (tau, dt) in enumerate(arc(104)):
        h = initial(k, 3, tau, 128)
        tauq = 2 * arb.pi() * I * tau
        q = tauq.exp()
        h[3] = [p(q) * (tauq * real(lead(k, 3, d))).exp() for d, p in enumerate(P)]
        L = evaluate(k, 5, tau, 128, 60, 96, 1, variant=1, h=h)
        V, J, dJ = basis_value(b, tau, 128)
        y = V.solve(acb_mat([[z] for z in L[5]]))
        W = [(dJ * dt).real / arb.pi()]
        for _ in range(b.top + depth):
            W.append(W[-1] * J)
        for i, u in got:
            got[i, u] += W[u - 1] * y[i, 0].imag
    err = []
    for obs, part, q in zip(forms, K, M, strict=True):
        actual = sum(v5[u] * v for u, v in obs.items()) - sum(
            v4[u] * v for u, v in part.items()
        )
        estimate = sum((real(v) * got[ij] for ij, v in q.items()), arb(0))
        err.append(float(abs(real(actual) - estimate).upper()))
    print(k, len(err), max(err), round(perf_counter() - tic, 1), flush=True)
    assert max(err) < 1.0e-7
    return len(err)


if __name__ == "__main__":
    import sys

    with ProcessPoolExecutor(3) as pool:
        print(sum(pool.map(test, (2, 3, 5), ["--trial" in sys.argv] * 3)))
