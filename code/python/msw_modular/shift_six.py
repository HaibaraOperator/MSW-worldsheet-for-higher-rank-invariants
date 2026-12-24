"""Direct period test of the rank-six change in all rank-three columns."""

from time import perf_counter

from flint import acb_mat, acb_poly, arb, ctx

from charges import back, binary, load_kernel
from check_period import I, arc, basis_value, rat, real
from common import ROOT, F, key, lead, name, read, sectors
from export import data, directory, found
from interpolate import periods
from panels import initial
from reduce_two import evaluate, evaluation
from response import maps


def test(k, lib, trial=False):
    ctx.prec = 840
    depth = 4
    tic = perf_counter()
    src = directory(k)
    known = found(k)
    b = data(k, 6, known)[0]
    t, U, _D, Z = maps(k, 6, known, depth)
    W = [{**{u: -w for u, w in row.items()}, v: F(1)} for v, row in zip(t, U)]
    suffix = (
        ("144_76" if trial else "328_256")
        if k == 5
        else ("132_70" if trial else "360_288")
    )
    orig = {
        key(v)[1:]: F(v["reduced_anomaly_candidate"])
        for v in read(ROOT / "basis" / "extra" / f"{name(k)}_r6_twice{suffix}_1.csv")
    }
    h3 = read(src / f"{name(k)}_r3_j100.csv")
    fields = [a for a in h3[0] if a.startswith("u_")]
    scale = {t: (-1) ** i * (2 + i % 5) for i, t in enumerate(fields)}
    x = {key(a)[1:]: sum(v * int(a[j]) for j, v in scale.items()) for a in h3}
    from common import polar
    from interpolate import Inverse

    b3, p, *_ = data(k, 3, known)
    inv = Inverse(b3, p, 158 + b3.top)
    ext = inv.expand(inv.inverse({v: x[v] for v in polar(k, 3) if v not in p}))
    assert all(ext[v] == z for v, z in x.items())
    base = {
        key(a)[1:]: F(a["bar_Omega"])
        for a in read(ROOT / "basis" / "extra" / f"{name(k)}_r3_j200.csv")
    }
    assert all(base[key(a)[1:]] == F(a["bar_Omega_constant"]) for a in h3)
    q3 = [
        acb_poly([rat(base[d, j] + ext[d, j]) for j in range(159)])
        for d in sectors(k, 3)
    ]
    got = {ij: arb(0) for ij in periods(b, b.top + depth)}
    M = evaluation(k, 4, 156, lib)
    for ix, (tau, dt) in enumerate(arc(172 if k == 5 else 120)):
        H = initial(k, 3, tau, 158)
        tauq = 2 * arb.pi() * I * tau
        q = tauq.exp()
        H[3] = [p(q) * (tauq * real(lead(k, 3, d))).exp() for d, p in enumerate(q3)]
        adj = evaluate(k, 6, tau, 158, 84 if k == 5 else 66, 118, 8, M, h=H)
        V, J, dJ = basis_value(b, tau, 158)
        y = V.solve(acb_mat([[v] for v in adj]))
        T = [(dt * dJ).real / arb.pi()]
        for _ in range(b.top + depth):
            T.append(T[-1] * J)
        for i, u in got:
            got[i, u] += T[u - 1] * y[i, 0].imag
        if not (ix + 1) % 40:
            print(name(k), ix + 1, round(perf_counter() - tic, 2), flush=True)
    N = load_kernel(ROOT / "basis" / "extra" / f"{name(k)}_block_6_4_1.csv")[2]
    from flint import fmpq_poly

    X = [fmpq_poly([x[d, j] for j in range(101)]) for d in sectors(k, 3)]
    cross = binary(k, 3, 3, X, max(j for row in W for d, j in row), False)
    distances = []
    for target, moment, lin, sq in zip(t, Z, back(N, W), back(cross, W), strict=True):
        actual = (
            orig[target]
            + sum(v * x[u] for u, v in lin.items())
            + sum(v * x[u] for u, v in sq.items()) / 2
        )
        measured = sum((real(v) * got[ij] for ij, v in moment.items()), arb(0))
        distances.append(float(abs(real(actual) - measured).upper()))
    print(name(k), len(t), max(distances), round(perf_counter() - tic, 2), flush=True)
    assert max(distances) < 1.0e-8
    return len(t)


if __name__ == "__main__":
    import sys

    for k in (2, 3, 5):
        test(k, sys.argv[1], "--trial" in sys.argv)
