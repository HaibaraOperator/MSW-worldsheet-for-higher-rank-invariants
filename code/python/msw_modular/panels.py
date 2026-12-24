"""Dyadic Gauss integration of the anti-holomorphic anomaly.

The finite-sum radii do not include analytic truncation errors.
"""

import itertools
from functools import cache

from flint import acb, acb_mat, acb_poly, arb

from check_period import I, nodes, rat, real, signed_relations
from common import ROOT, F, key, lead, name, read, sectors, sgn


@cache
def division(n, levels, sub):
    """Panel bounds are dyadic. Include the regular zero modes near u=0."""
    _, A = nodes(n)
    raw = [arb.legendre_p_root(n, j, weight=True) for j in range(n)]
    bounds = [arb(0)]
    for level in range(levels, 0, -1):
        for h in range(sub):
            bounds.append((1 + arb(h) / sub) / 2**level)
    bounds.append(arb(1))
    return [
        ([(a + (1 + x) * (b - a) / 2, w / 2) for x, w in raw], b - a)
        for a, b in itertools.pairwise(bounds)
    ], A


@cache
def tensor(k, r, n, cut, levels, sub):
    out = []
    for a in range(1, r // 2 + 1):
        b = r - a
        D = k * r * a * b
        pref = arb(D).sqrt() * (1 if a == b else 2) / (4 * arb.pi())
        rel = [list(signed_relations(k, a, b, d, cut)) for d in sectors(k, r)]
        groups = []
        for row in rel:
            g = {}
            for z, p, q in row:
                if a == b and p > q:
                    p, q = q, p
                g.setdefault((p, q), []).append(abs(z))
            groups.append(g)
        table = []
        for ix, (nodes_, width) in enumerate(division(n, levels, sub)[0]):
            block = []
            for u, w in nodes_:
                c = -arb.pi() / (D * u * u)
                cap = int((u * (arb(D * cut).sqrt())).upper().floor().unique_fmpz()) + 1
                exp = {
                    g: (c * (g * g)).exp() * pref * sgn(g)
                    for g in range(cap + 1)
                    if ix or not g
                }
                local = []
                # A column can occur in many sectors. Share its immutable
                # interval for this node, without changing summation order.
                shared = {}
                for d, grp in enumerate(groups):
                    for (p, q), v in grp.items():
                        charges = tuple(g for g in v if g in exp)
                        if charges:
                            if charges not in shared:
                                shared[charges] = sum((exp[g] for g in charges), arb(0))
                            z = shared[charges]
                            if z:
                                local.append((d, p, q, z))
                block.append(local)
            table.append(block)
        out.append((a, b, table))
    return out


def correction(k, top, tau, h, n, cut, levels=7, sub=1):
    blocks, A = division(n, levels, sub)
    pairs = {r: tensor(k, r, n, cut, levels, sub) for r in range(2, top + 1)}
    extra = {r: [acb(0) for _ in sectors(k, r)] for r in range(2, top + 1)}
    for ix, (chunk, width) in enumerate(blocks):
        H = {1: [h[1]] * n}
        fac = []
        for u, w in chunk:
            y = 1 - I * tau * u * u
            fac.append(width / (y * y.sqrt()))
        for r in range(2, top + 1):
            R = []
            for i, t in enumerate(fac):
                val = [acb(0) for _ in sectors(k, r)]
                for a, b, tab in pairs[r]:
                    f, g = H[a][i], H[b][i]
                    for d, p, q, c in tab[ix][i]:
                        val[d] += c * f[p] * g[q]
                R.append([t * v for v in val])
            if r < top:
                Y = A * acb_mat(R)
                cur = [v + x for v, x in zip(h[r], extra[r])]
                H[r] = [[v + Y[i, d] for d, v in enumerate(cur)] for i in range(n)]
            for i, (u, w) in enumerate(chunk):
                for d, v in enumerate(R[i]):
                    extra[r][d] += w * v
    return extra


@cache
def series(k, r, n):
    if r < 3:
        fname = ROOT / "basis" / name(k) / f"{name(k)}_r{r}_j1000.csv"
    elif r == 3:
        fname = ROOT / "basis" / "extra" / f"{name(k)}_r3_j200.csv"
    else:
        raise ValueError(r)
    values = {key(t)[1:]: F(t["bar_Omega"]) for t in read(fname) if int(t["j"]) <= n}
    return [acb_poly([rat(values[d, j]) for j in range(n + 1)]) for d in sectors(k, r)]


def initial(k, top, tau, order):
    t = 2 * arb.pi() * I * tau
    q = t.exp()
    return {
        r: [
            a(q) * (t * real(lead(k, r, d))).exp()
            for d, a in enumerate(series(k, r, order))
        ]
        for r in range(1, top)
    }
