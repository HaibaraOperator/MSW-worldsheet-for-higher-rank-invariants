"""Re-evaluate the two sides of the modular equation on the saved fine circles."""

import argparse
from functools import cache
from math import ceil
from time import perf_counter

from flint import acb_poly, arb, ctx

from check_period import I, rat, real
from circle_bounds import jets, options, root, start
from common import F, key, lead, name, read, sectors, write
from contour import action
from panels import correction


@cache
def function(k, r):
    path = root(k)
    if r <= 3:
        if r < 3:
            file = path / f"{name(k)}_r{r}_j1000.csv"
            t = {
                key(z)[1:]: F(z["bar_Omega"]) for z in read(file) if int(z["j"]) <= 200
            }
        else:
            t = jets(k, r) | {
                key(z)[1:]: F(z["bar_Omega_constant"])
                for z in read(path / f"{name(k)}_r3_extended.csv")
                if int(z["j"]) <= 200
            }
        assert len(t) == 201 * len(sectors(k, r))
        assert all(t[u] == a for u, a in jets(k, r).items())
    else:
        t = jets(k, r)
    first = [201 if r <= 3 else ceil(-lead(k, r, d)) + start(r) for d in sectors(k, r)]
    S = [acb_poly([rat(t[d, j]) for j in range(u)]) for d, u in enumerate(first)]
    B = []
    if r > 3:
        m, h, *_ = options(k, r)
        A = [[] for d in sectors(k, r)]
        for t in read(path / f"{name(k)}_r{r}_circle_fine.csv"):
            v, d, j = key(t)
            assert v == r and F(t["height"]) == F(h, 100) and first[d] + len(A[d]) == j
            A[d].append(arb(int(t["mantissa"])) * arb(2) ** int(t["exponent"]))
        assert all(len(a) == m for a in A)
        B = [acb_poly(a) for a in A]

    def evaluate(tau):
        z = 2 * arb.pi() * I * tau
        q = z.exp()
        ans = [s(q) * (z * real(lead(k, r, d))).exp() for d, s in enumerate(S)]
        if B:
            u = z + 2 * arb.pi() * real(F(h, 100))
            q = u.exp()
            for d, g in enumerate(B):
                ans[d] += g(q) * (u * real(lead(k, r, d) + first[d])).exp()
        return ans

    return evaluate


def test(k, r, dest):
    tic = perf_counter()
    m, h, n, cut, lev, bits = options(k, r)
    ctx.prec = bits
    Y = real(F(h, 100))
    C = [function(k, i) for i in range(1, r + 1)]

    def side(t):
        H = {i: C[i - 1](t) for i in range(1, r)}
        d = correction(k, r, t, H, n, cut, lev)[r]
        return [a + b for a, b in zip(C[-1](t), d, strict=True)]

    file = dest / f"{name(k)}_r{r}_circle_residual.resume"
    head = "k r i m n cut levels bits mantissa exponent"
    rows = []
    peak = arb(0)
    if file.is_file():
        for i, t in enumerate(read(file)):
            row = [int(t[z]) for z in head.split()]
            assert row[:8] == [k, r, i, m, n, cut, lev, bits]
            rows.append(row)
            peak = peak.max(arb(row[8]) * arb(2) ** row[9])
    for i in range(len(rows), m // 2 + 1):
        tau = I * Y + real(F(i, m))
        V = side(tau)
        W = action(k, r, tau, side(-1 / tau))
        err = arb(0)
        for a, b in zip(V, W, strict=True):
            err = err.max(abs(a - b).upper())
        peak = peak.max(err)
        assert peak.is_finite()
        # Store an upper dyadic bound, rounded upward.
        a, b = (err.upper() * 2).man_exp()
        rows.append([k, r, i, m, n, cut, lev, bits, a, b])
        if (i + 1) % 10 == 0:
            tmp = file.with_suffix(".tmp")
            write(tmp, head, rows)
            tmp.replace(file)
        if i < 2 or not (i + 1) % 40:
            print(
                name(k), r, i, peak.str(5), round(perf_counter() - tic, 2), flush=True
            )
    write(
        dest / f"{name(k)}_r{r}_circle_residual.csv",
        "k r i m n cut levels bits mantissa exponent",
        rows,
    )
    if file.is_file():
        file.unlink()
    print("peak", name(k), r, peak.str(8), round(perf_counter() - tic, 2), flush=True)


if __name__ == "__main__":
    from pathlib import Path

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("k", type=int, choices=[2, 3, 5])
    p.add_argument("rank", type=int, choices=[4, 5, 6])
    p.add_argument("--dest", type=Path, required=True)
    args = p.parse_args()
    test(args.k, args.rank, args.dest)
