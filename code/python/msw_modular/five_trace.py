"""Save the two auxiliary choices on the same integer five-block sums."""

import argparse
from math import ceil, factorial, lcm
from time import perf_counter

from common import ROOT, F, lead, name, polar, read, write
from export import found
from flint import fmpz_poly as P

from direct5wide import eisenstein, glue, lattice11, raw


def aux_table(k, r, V, n, alt):
    lattice11.select_alternate(alt)
    table = {v: glue(k, r, v, n) for v in V}
    D = lcm(*(t[-1] for t in table.values() if t))
    return D, {q: (a, v * (D // d)) for q, t in table.items() if t for a, v, d in [t]}


def folder(k, top, rank):
    return ROOT / "basis" / "extra" / f"{name(k)}_t{rank}_{top}"


def evaluate(k, r, top, lib, slot=0, stride=1):
    tic = perf_counter()
    R = sum(r)
    L = k * R
    s = lcm(*r)
    N = 2 * s * L
    phase = 1j ** ((L % 2) + sum(x * k % 2 for x in r))
    assert not phase.imag
    den = int(phase.real) * factorial(5) * 4**4
    V, one = raw(k, r, F(top) + F(L, 8), lib)
    n = top + ceil(F(L, 8))
    E = P(eisenstein(2, n))
    H = [P([1])]
    for _ in range(4):
        H.append(H[-1].mul_low(E, n + 1))
    tab = [aux_table(k, r, V, n, x) for x in [False, True]]
    path = folder(k, top, R)
    path.mkdir(parents=True, exist_ok=True)
    print(name(k), R, top, len(V), "setup", round(perf_counter() - tic, 2), flush=True)
    for idx in range(slot, len(V), stride):
        file = path / f"{idx}.csv"
        if file.exists():
            continue
        v = V[idx]
        t = perf_counter()
        y = (*v[:-1], -sum(v[:-1]))
        o = -F(sum(a * a * (s // b) for a, b in zip(y, r)), N * R)
        start = o + ceil(-F(L, 8) - o)
        m = top + 1 - ceil(start)
        g = [P([]), P([])]
        u = 1
        for q, p, seq, z in one(v):
            new = lcm(u, z)
            if new != u:
                g = [a * (new // u) for a in g]
            u = new
            w = sum((a.mul_low(h, m) for a, h in zip(seq, H) if a), P([]))
            if not w:
                continue
            w = w * (u // z)
            for a, (D, A) in enumerate(tab):
                if q not in A:
                    continue
                power, G = A[q]
                shift = power + F(p, N) - start
                assert shift.denominator == 1 and shift >= 0
                j = int(shift)
                if j < m:
                    g[a] += G.mul_low(w, m - j).left_shift(j)
        rows = []
        for a, w in enumerate(g):
            vals = [F(int(c), den * tab[a][0] * u) for c in w.coeffs()]
            rows.append((a, " ".join(map(str, v)), start, " ".join(map(str, vals))))
        temp = file.with_suffix(".tmp")
        write(temp, "alternate V start coefficients", rows)
        temp.replace(file)
        if idx < 6 or (idx - slot) // stride % 5 == 0:
            print(
                name(k),
                R,
                idx,
                len(V),
                round(perf_counter() - t, 2),
                round(perf_counter() - tic, 2),
                flush=True,
            )


def upper(k, rank, depth):
    lower = found(k)
    s = rank - 4
    xmin = min(lead(k, s, d) + j for d, j in polar(k, s) if (s, d, j) not in lower)
    return ceil(depth - xmin - 4 * lead(k, 1, 0))


def extract(k, rank, depth, alt=True):
    top = upper(k, rank, depth)
    path = folder(k, top, rank)
    from fourblock import states

    out = {}
    for i, v in enumerate(states(k, (rank - 4, 1, 1, 1, 1))):
        table = read(path / f"{i}.csv")
        z = table[int(alt)]
        assert tuple(map(int, z["V"].split())) == v
        assert int(z["alternate"]) == int(alt)
        out[v] = {
            F(z["start"]) + j: F(x)
            for j, x in enumerate(z["coefficients"].split())
            if F(x)
        }
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--k", nargs="+", type=int, default=[2, 3, 5])
    p.add_argument("--lib", required=True)
    p.add_argument("--rank", type=int, default=7)
    p.add_argument("--depth", type=int, default=4)
    p.add_argument("--slot", type=int, default=0)
    p.add_argument("--stride", type=int, default=1)
    a = p.parse_args()
    for k in a.k:
        top = upper(k, a.rank, a.depth)
        evaluate(k, (a.rank - 4, 1, 1, 1, 1), top, a.lib, a.slot, a.stride)
