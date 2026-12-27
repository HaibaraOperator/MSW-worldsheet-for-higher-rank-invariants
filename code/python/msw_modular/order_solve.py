"""Recover differences of primitive polar coefficients at fixed lower ranks.

Use a CSV of d,j,delta_Omega at the selected positions. The two series must
belong to the same chart with identical data at all strictly lower ranks.
"""

import argparse
from math import ceil, lcm
from pathlib import Path
from time import perf_counter

from flint import fmpq_mat as Q
from flint import fmpz_mat as Z

from common import F, key, lead, name, polar, read, sectors, write
from order_curves import MODES, Charts
from principal import Basis, frac
from read_six import columns, locate, records
from transpose import adjoint


def selection(src, k, r, mode):
    (t,) = [
        x
        for x in read(src / "order_curves.csv")
        if int(x["r"]) == r and x["mode"] == mode
    ]
    h = int(t["before"])
    tail = list(map(int, t["last_sectors"].split()))
    assert int(t["sufficient"]) == h + 1
    assert tail == sorted(set(tail)) and set(tail) <= set(sectors(k, r))
    T = [
        (d, i + ceil(-lead(k, r, d)))
        for i in range(h + 1)
        for d in (sectors(k, r) if i < h else tail)
    ]
    assert len(T) == int(t["remaining"])
    return T


def coords(src, r, chart):
    pure = [
        key(t)[1:]
        for t in read(src / (chart.mode + "_polar.csv"))
        if t["status"] == "input" and int(t["r"]) == r
    ]
    count, extra, _ = chart.directions(r)
    assert len(extra) == count
    return [*({z: 1} for z in pure), *extra]


def combine(V, h):
    return sum((v * h.get(z, 0) for z, v in V.items()), F(0))


def build(src, k, r, T, vectors, check=False):
    """Exact matrix of responses and responses of the dependent polar rows."""
    pivots = [key(t)[1:] for t in read(src / "pivots.csv") if int(t["r"]) == r]
    T1 = T + pivots
    weights, _ = adjoint(Basis(k, r), pivots, [{z: 1} for z in T1])
    if check:
        params = {
            key(t)[1:]: t["parameter"]
            for t in read(src / "polar.csv")
            if int(t["r"]) == r and t["status"] == "free"
        }
        assert all(set(w) <= params.keys() for w in vectors)
        D = {z: p for z, p in params.items() if any(z in w for w in vectors)}
        ref = dict(zip(T1, weights, strict=True))
        for t in records(columns(src, name(k), r, "longer")[0]):
            if key(t)[1:] in ref:
                row = ref.pop(key(t)[1:])
                assert all(row.get(z, 0) == int(t[p]) for z, p in D.items())
        assert not ref
    B = [[combine(V, w) for V in vectors] for w in weights[: len(T)]]
    den = lcm(*(x.denominator for v in B for x in v))
    M = Z([[int(x * den) for x in v] for v in B])
    return M, den, dict(zip(pivots, weights[len(T) :], strict=True))


def apply(vectors, coefficients, pivots):
    change = {}
    for v, x in zip(vectors, coefficients, strict=True):
        for z, w in v.items():
            change[z] = change.get(z, F(0)) + x * w
    for z, h in pivots.items():
        assert z not in change
        change[z] = combine(change, h)
    return change


def solve(M, den, y):
    R = Q(Z([[int(v * den)] for v in y]))
    X = Q(M).solve(R)
    assert Q(M) * X == R
    return [frac(x) for x in X.entries()]


def test(src, k, r, chart):
    clock = perf_counter()
    T = selection(src, k, r, chart.mode)
    V = coords(src, r, chart)
    M, den, pivots = build(src, k, r, T, V, True)
    n = len(T)
    assert M.nrows() == M.ncols() == n
    if (k, r) == (2, 4):
        assert T[-1][0] == 2
        alt = [*T[:-1], (1, 6 + ceil(-lead(k, r, 1)))]
        prior, _, _ = build(src, k, r, alt, V, True)
        assert prior.rank() == 31
    vector = [(i * 17 + 5) % 37 - 18 for i in range(n)]
    z = apply(V, vector, pivots)
    scale = lcm(*(v.denominator for v in z.values()))
    vector = [v * scale for v in vector]
    z = apply(V, vector, pivots)
    y = M * Z([[u] for u in vector])
    assert not any(int(x) % den for x in y.entries())
    recovered = solve(M, den, [int(x) // den for x in y.entries()])
    assert recovered == vector and apply(V, recovered, pivots) == z
    print(
        name(k),
        r,
        chart.mode,
        n,
        den,
        len(pivots),
        round(perf_counter() - clock, 2),
        flush=True,
    )
    return [name(k), r, chart.mode, n, den, len(pivots), len(polar(k, r)), scale]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("k", type=int, choices=(2, 3, 5), nargs="+")
    p.add_argument("--r", type=int, choices=range(3, 7))
    p.add_argument("--gv", action="store_true")
    p.add_argument("--input", type=Path)
    p.add_argument("--output", type=Path)
    p.add_argument("--test-all", type=Path, metavar="DEST")
    a = p.parse_args()
    if a.test_all:
        if a.r or a.gv or a.input or a.output:
            p.error("Use only model numbers with --test-all")
        for k in a.k:
            src = locate(name(k))
            results = []
            for mode in MODES:
                chart = Charts(src, mode)
                for r in range(3, 7):
                    results.append(test(src, k, r, chart))
            write(
                a.test_all / name(k) / "order_solve_check.csv",
                "X r mode solved denominator pivots polar_positions test_scale",
                sorted(results),
            )
        return
    if not a.r or not a.input or not a.output or len(a.k) != 1:
        p.error("Specify one model number, --r, --input and --output")
    if a.output.exists():
        p.error("Choose a new output file")
    k, r = a.k[0], a.r
    src = locate(name(k))
    mode = MODES[int(a.gv)]
    T = selection(src, k, r, mode)
    rows = read(a.input)
    data = {(int(t["d"]), int(t["j"])): int(t["delta_Omega"]) for t in rows}
    if len(rows) != len(data) or data.keys() != set(T):
        p.error("Supply exactly the selected differences once each")
    V = coords(src, r, Charts(src, mode))
    M, den, pivots = build(src, k, r, T, V)
    x = solve(M, den, [data[t] for t in T])
    delta = apply(V, x, pivots)
    if any(v.denominator != 1 for v in delta.values()):
        p.error("The supplied differences do not give integral polar differences")
    write(
        a.output,
        "X r d j q_power delta_Omega",
        (
            (name(k), r, d, j, lead(k, r, d) + j, delta.get((d, j), 0))
            for d, j in polar(k, r)
        ),
    )
    print(
        name(k),
        r,
        mode,
        len(T),
        "input differences",
        len(polar(k, r)),
        "polar differences",
    )


if __name__ == "__main__":
    main()
