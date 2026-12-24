"""Exact variation by the rank two steps below the output."""

import sys
from collections import defaultdict
from math import ceil, lcm
from time import perf_counter

from flint import fmpz_poly as P

from common import ROOT, F, integral, lead, name, sectors, sgn
from export import data, found
from interpolate import low_jet
from jacobi import kernels
from response import coupling, fold, maps, variation
from transpose import adjoint, integral_rows

sys.path.insert(0, str(ROOT / "low"))
from unequal import orbit, triple_h


def assemble(k, s, top, verbose=False, library=None):
    # Rank s>=3, contract to r=s+2.
    r = s + 2
    n = top
    # Precision R: keep only powers that can reach a requested output.
    delta = min(
        lead(k, s, d) + 2 * lead(k, 1, 0) - lead(k, r, e)
        for d in sectors(k, s)
        for e in sectors(k, r)
    )
    M = ceil(top - delta) + 1
    assert delta >= 0
    H = low_jet(k, 1, n)
    Y = low_jet(k, 2, n)
    H = [P([int(H[d, j]) for j in range(n + 1)]) for d in sectors(k, 1)]
    # B2 = h2 - G11 h1^2. The adjacent coupling includes both orders.
    if library is None:
        Bden, one = coupling(k, 2, n, 2)
    else:
        from stream import fast_adjacent

        Bden, one = fast_adjacent(k, 1, n)
    Bden *= 2
    B = []
    for d in sectors(k, 2):
        old = sum(
            (a.mul_low(H[u], n + 1) for (e, u), a in one.items() if d == e), P([])
        )
        vals = [Y[d, j] * Bden - int(old[j]) for j in range(n + 1)]
        B.append(P([integral(x) for x in vals]))
    # 2 G(2,s) B2, in physical coordinates
    D = 2 * k * s * r
    pden, G = kernels(
        D // 2,
        ceil(
            top
            + max(lead(k, r, d) for d in sectors(k, r))
            - lead(k, 2, 0)
            - lead(k, s, 0)
        )
        + 1,
    )
    out = defaultdict(lambda: P([]))
    for d in sectors(k, r):
        for j in range(2 * k * s):
            gamma = r * j + 2 * d - D // 2
            i = fold(j, 2 * k)
            b = fold(2 * k * s - d - j, k * s)
            power, series = G[fold(gamma, D)]
            shift = integral(lead(k, 2, i) + lead(k, s, b) - lead(k, r, d) + power)
            assert shift >= 0
            if shift <= top:
                out[d, b] += series.mul_low(B[i], top + 1 - shift).left_shift(shift) * (
                    2 * sgn(gamma)
                )
    den = pden * Bden
    # 3 G(s,1,1) h1^2
    if library is None:
        triple = triple_h(k, s, M, verbose)
    else:
        from stream import streamed

        triple = streamed(k, s, M, library, verbose)
    f = orbit(s, k * r)
    scale = lcm(abs(den), *(x.denominator for g in triple.values() for x in g.values()))
    for u in out:
        out[u] *= scale // den
    for d in sectors(k, r):
        lam = k * r * (r - 1) // 2 - d
        for i in range(k):
            for j in range(k * s):
                A = fold(i, k)
                z = fold(j - k * s * (s - 1) // 2, k * s)
                C = fold(lam - i - j, k)
                eps = sgn((r - 1) * lam + (s - 1) * j)
                V = f(r * i - lam, r * j - s * lam)
                shift = lead(k, 1, A) + lead(k, s, z) + lead(k, 1, C) - lead(k, r, d)
                vals = [0] * (top + 1)
                for x, v in triple[V].items():
                    y = integral(shift + x)
                    assert y >= 0
                    if y <= top:
                        vals[y] = integral(v * 3 * scale * eps)
                h = H[A].mul_low(H[C], top + 1)
                out[d, z] += P(vals).mul_low(h, top + 1)
    return scale, out


def back(kernel, forms):
    scale, rows = integral_rows(forms)
    den, K = kernel
    L = max(j for r in forms for d, j in r)
    result = []
    for row in rows:
        obs = defaultdict(lambda: P([]))
        vec = {}
        for (d, b), f in K.items():
            if d not in vec:
                vec[d] = P([row.get((d, i), 0) for i in range(L, -1, -1)])
            obs[b] += f.mul_low(vec[d], L + 1)
        result.append(
            {
                (b, L - j): F(int(v), scale * den)
                for b, f in obs.items()
                for j, v in enumerate(f.coeffs())
                if v
            }
        )
    return result


def compute(k, n=7, verbose=False, r=5, library=None):
    known = found(k)
    tic = perf_counter()
    targets, U, D, _ = maps(k, r, known, n)
    if not targets:
        return [], [], [], [], None
    w = [{**{u: -x for u, x in row.items()}, v: F(1)} for v, row in zip(targets, U)]
    top = max(j for g in w for d, j in g)
    kernel = assemble(k, r - 2, top, verbose, library)
    direct = back(kernel, w)
    if library is None:
        sub = variation(k, r - 1, D, 2)
    else:
        from stream import fast_adjacent

        sub = back(fast_adjacent(k, r - 2, max(j for x in D for _, j in x)), D)
    comp = [
        {
            u: a.get(u, 0) - b.get(u, 0)
            for u in set(a) | set(b)
            if a.get(u, 0) != b.get(u, 0)
        }
        for a, b in zip(direct, sub)
    ]
    lower, lp, _, _ = data(k, r - 2, known)
    E, _ = adjoint(lower, lp, comp)
    if verbose:
        print(
            name(k),
            "denominators",
            lcm(*(v.denominator for g in E for v in g.values())),
            lcm(
                *(
                    v.denominator
                    for g in E
                    for u, v in g.items()
                    if (r - 2, *u) not in known
                )
            ),
            round(perf_counter() - tic, 1),
            flush=True,
        )
    return targets, U, D, E, kernel


if __name__ == "__main__":
    import argparse

    p = argparse.ArgumentParser()
    p.add_argument("--k", type=int, nargs="+", default=[2, 3, 5])
    p.add_argument("--n", type=int, default=7)
    opts = p.parse_args()
    for k in opts.k:
        t, U, D, E, _ = compute(k, opts.n, True)
        known = found(k)
        print(
            "entries",
            len(E),
            [(p, v) for p, v in list(E[0].items()) if (3, *p) not in known][:3],
            flush=True,
        )
