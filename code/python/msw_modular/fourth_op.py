"""Rank-seven holomorphic block multiplying the variation of rank three."""

from math import ceil
from time import perf_counter

from charges import (
    binary,
    block2,
    block3,
    combine,
    compose,
    jet,
    lift,
    load_kernel,
    pack_kernel,
    tensor,
)
from common import ROOT, F, key, lead, name, polar, sectors
from export import found
from extend_four import fourth
from next_two import assemble
from sixth_export import evaluate_series
from unequal import lattice11

from direct332 import expansion
from five_trace import extract
from multi8 import multi
from stream import fast_adjacent


def origin4(k):
    from continue4 import all4, file4

    rows = all4(k) if file4(k).exists() else fourth(k)
    return {key(z)[1:]: F(z["bar_Omega_constant"]) for z in rows}


def base4(k, cap, lib, H1, B2, B3):
    """Fully subtracted rank-four B up to the requested physical power."""
    n = ceil(cap - lead(k, 4, 0))
    data = origin4(k)
    assert all(
        lead(k, 4, d) + 1 + max(j for e, j in data if d == e) > cap
        for d in sectors(k, 4)
    )
    base = evaluate_series(k, data)
    h = len(base)
    a = tensor(binary(k, 3, 1, H1, n), B3, h, n)
    b = tensor(binary(k, 2, 2, B2, n), B2, h, n)
    u = lead(k, 1, 0)
    t = expansion(k, (2, 1, 1), ceil(cap - lead(k, 2, 0) - 2 * u), lib)
    g = multi(k, (2, 1, 1), [H1, H1], n, t)
    c = tensor(g, B2, h, n)
    t = expansion(k, (1, 1, 1, 1), ceil(cap - 4 * u), lib)
    g = multi(k, (1, 1, 1, 1), [H1, H1, H1], n, t)
    d = tensor(g, H1, h, n)
    return [q - x - y / 2 - 3 * w - z for q, x, y, w, z in zip(base, a, b, c, d)]


def blocks(k, r, depth, alt):
    return load_kernel(
        ROOT / "basis" / "extra" / f"{name(k)}_block_{r}_{depth}_{int(alt)}.csv"
    )


def minimum(k, r):
    known = found(k)
    return min(lead(k, r, d) + j for d, j in polar(k, r) if (r, d, j) not in known)


def T3(k, cap, lib, H1, B2, B3):
    n = ceil(cap - lead(k, 6, 0))
    h = lead(k, 1, 0)
    w = cap - minimum(k, 3)
    a = binary(k, 3, 3, B3, n)
    t = expansion(k, (3, 2, 1), ceil(w - lead(k, 2, 0) - h), lib)
    b = multi(k, (3, 2, 1), [B2, H1], n, t)
    t = expansion(k, (3, 1, 1, 1), ceil(w - 3 * h), lib)
    c = multi(k, (3, 1, 1, 1), [H1, H1, H1], n, t)
    return combine((1, a), (6, b), (4, c))


def Q3(k, cap, B2, bands):
    n = ceil(cap - lead(k, 5, 0))
    return combine(
        (1, lift(assemble(k, 3, n, library=bands))),
        (1, binary(k, 3, 2, B2, n)),
        (-1, binary(k, 3, 2, B2, n, False)),
    )


def lower_edge(k, r, s, op):
    return min(
        lead(k, r, d) - lead(k, s, b) + next(j for j in range(len(g)) if g[j])
        for (d, b), g in op.items()
        if g
    )


def triple331(k, depth, lib, quadratic=False):
    v = depth - minimum(k, 3) - lead(k, 1, 0)
    v -= minimum(k, 3) if quadratic else lead(k, 3, 0)
    return expansion(k, (3, 3, 1), ceil(v), lib)


def nameP(k, depth, alt):
    return ROOT / "basis" / "extra" / f"{name(k)}_seventh_{depth}_{int(alt)}.csv"


def P7(k, depth, alt, lib, bands, lib4):
    tic = perf_counter()
    lattice11.select_alternate(alt)
    n = max(j for d, j in polar(k, 7)) + depth
    x = minimum(k, 3)
    w = depth - x
    y = lead(k, 1, 0)
    l2 = lead(k, 2, 0)
    A, M, N = blocks(k, 7, depth, alt)
    h6 = depth - lower_edge(k, 7, 6, A)
    h5 = depth - lower_edge(k, 7, 5, M)
    H1 = jet(k, 1, n + 8)
    B2 = block2(k, n, H1)
    B3 = block3(k, 48, H1, B2, lib4)
    B4 = base4(k, w + 1, lib, H1, B2, B3)
    print(name(k), "B4", h6, h5, round(perf_counter() - tic, 1), flush=True)
    R3 = T3(k, h6, lib, H1, B2, B3)
    S3 = Q3(k, h5, B2, bands)
    K3 = lift(fast_adjacent(k, 3, n))
    assert minimum(k, 4) <= x + lower_edge(k, 4, 3, K3), (
        k,
        x,
        minimum(k, 4),
        lower_edge(k, 4, 3, K3),
    )
    Z = combine(
        (-1, compose(A, R3, n)), (-1, compose(M, S3, n)), (-1, compose(N, K3, n))
    )
    print(name(k), "subtractions", round(perf_counter() - tic, 1), flush=True)
    a = binary(k, 3, 4, B4, n, False)
    t = triple331(k, depth, lib)
    b = multi(k, (3, 3, 1), [B3, H1], n, t)
    t = expansion(k, (3, 2, 2), ceil(w - 2 * l2), lib)
    c = multi(k, (3, 2, 2), [B2, B2], n, t)
    print(name(k), "triples", round(perf_counter() - tic, 1), flush=True)
    t = expansion(k, (3, 2, 1, 1), ceil(w - l2 - 2 * y), lib, True)
    d = multi(k, (3, 2, 1, 1), [B2, H1, H1], n, t)
    t = extract(k, 7, depth, alt)
    f = multi(k, (3, 1, 1, 1, 1), [H1, H1, H1, H1], n, t)
    out = combine((1, a), (6, b), (3, c), (12, d), (5, f), (1, Z))
    pack_kernel(nameP(k, depth, alt), [out])
    print(name(k), alt, "P7", len(out), round(perf_counter() - tic, 1), flush=True)


if __name__ == "__main__":
    import argparse

    p = argparse.ArgumentParser()
    p.add_argument("k", type=int, nargs="+")
    p.add_argument("--depth", type=int, default=4)
    p.add_argument("--vers", nargs="+", type=int, default=[1, 0])
    p.add_argument("--lib", default="trace8.dll")
    p.add_argument("--bands", default="bands.dll")
    p.add_argument("--lib4", default="trace4.dll")
    a = p.parse_args()
    for k in a.k:
        for v in a.vers:
            P7(k, a.depth, bool(v), a.lib, a.bands, a.lib4)
