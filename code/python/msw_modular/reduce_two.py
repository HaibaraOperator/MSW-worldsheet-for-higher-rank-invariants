"""Eliminate the top two unknown initial conditions from the rank-six period."""

from collections import defaultdict
from math import lcm

from flint import acb, acb_mat, acb_poly, arb
from flint import fmpz_poly as P

from check_period import I, real
from common import lead, sectors
from next_two import assemble
from panels import division, initial, tensor
from reduced import adjacent
from response import coupling
from stream import fast_adjacent
from unequal import lattice11


def span(k, s, top, lib, alt=True):
    """Holomorphic coefficient M=Q_{s11}-K_{1,s+1}K_{1s} acting on h_s."""
    lattice11.select_alternate(alt)
    r = s + 2
    A, outer = coupling(k, r, top)
    B, inner = fast_adjacent(k, s, top) if lib else coupling(k, r - 1, top, 2)
    C, triple = assemble(k, s, top, library=lib)
    scale = lcm(A * B, C)
    dst = defaultdict(lambda: P([]))
    for (d, b), f in triple.items():
        dst[d, b] = f * (scale // C)
    for (d, j), p in outer.items():
        for (q, b), v in inner.items():
            if q == j and p and v:
                dst[d, b] -= p.mul_low(v, top + 1) * (scale // (A * B))
    return scale, {ij: v.truncate(top + 1) for ij, v in dst.items() if v}


def evaluation(k, s, top, lib, alt=True):
    den, H = span(k, s, top, lib, alt)
    entries = [
        (
            d,
            b,
            real(lead(k, s + 2, d) - lead(k, s, b)),
            acb_poly([int(x) for x in g.coeffs()]),
        )
        for (d, b), g in H.items()
    ]

    def at(tau, x):
        t = 2 * arb.pi() * I * tau
        q = t.exp()
        out = [acb(0) for _ in sectors(k, s + 2)]
        for d, b, p, f in entries:
            out[d] += x[b] * f(q) * (t * p).exp()
        return [v / den for v in out]

    return at


def right_zero(k, r, tau, h, n, cut, levels, sub=1):
    """Rank r-2 has boundary value zero at u=1, all other data are at u=0."""
    blocks, A = division(n, levels, sub)
    extra = {v: [acb(0) for _ in sectors(k, v)] for v in range(2, r + 1)}
    H = {1: [[h[1]] * n] * len(blocks)}
    factor = []
    for chunk, width in blocks:
        vals = []
        for u, w in chunk:
            v = 1 - I * tau * u * u
            vals.append(width / (v * v.sqrt()))
        factor.append(vals)
    for v in range(2, r + 1):
        H[v] = []
        pairs = tensor(k, v, n, cut, levels, sub)
        start = h.get(v, extra[v])
        cur = list(start)
        for j, (chunk, width) in enumerate(blocks):
            R = []
            G = [(H[a][j], H[b][j], tab[j]) for a, b, tab in pairs]
            for i, c in enumerate(factor[j]):
                val = [acb(0) for _ in sectors(k, v)]
                for left, right, tab in G:
                    f, g = left[i], right[i]
                    for d, p, q, w in tab[i]:
                        val[d] += w * f[p] * g[q]
                R.append([c * w for w in val])
            if v < r:
                Y = A * acb_mat(R)
                H[v].append(
                    [[x + Y[i, d] for d, x in enumerate(cur)] for i in range(n)]
                )
            for i, (u, w) in enumerate(chunk):
                for d, p in enumerate(R[i]):
                    extra[v][d] += w * p
            cur = [x + y for x, y in zip(start, extra[v])] if v in h else list(extra[v])
        if v == r - 2:
            for chunk in H[v]:
                for row in chunk:
                    for d, x in enumerate(cur):
                        row[d] -= x
    return extra


def evaluate(k, r, tau, order, neta, cut, levels, M, sub=1, h=None):
    if h is None:
        h = initial(k, r - 2, tau, order)
    L = right_zero(k, r, tau, h, neta, cut, levels, sub)
    J = adjacent(k, r, tau, h[1], L[r - 1], order, cut)
    G = M(tau, L[r - 2])
    return [v - y - z for v, y, z in zip(L[r], J, G)]
