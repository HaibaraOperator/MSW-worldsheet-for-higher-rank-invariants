"""Exact dependence of the rank-r spectrum on the preceding rank.

All still lower ranks and the independent inputs of rank r are held fixed.
The calculation uses only the two-block part of the modular anomaly.
"""

from concurrent.futures import ProcessPoolExecutor
from functools import cache
from math import lcm
from time import perf_counter

from flint import fmpz_poly as Poly

from common import ROOT, F, integral, key, lead, name, polar, read, sgn, write
from export import data, directory, found
from interpolate import low_jet
from jacobi import kernels, parts
from transpose import adjoint, integral_rows


def fold(x, m):
    return min(x % m, (-x) % m)


def coupling(k, r, top, variant=0):
    """Holomorphic particular solution for the variation (1,r-1)+(r-1,1).

    H_r(d) = sum_p K_{dp} H_{r-1}(p) in grade coordinates, modulo a
    homogeneous addition chosen to preserve the independent rank-r poles.
    """
    s = r - 1
    D = k * r * s
    m = D // 2
    orders = top + 4 if variant else top - m // 4 + 4
    assert orders > 0
    if variant in (0, 1):
        sq = parts(m)
        if variant == 1:
            a = min(j for j in sq if j >= 2)
            pool = list(sq)
            pool.remove(a)
            sq = tuple(sorted((*pool, a - 1, *([1] * (2 * a - 1))), reverse=True))
            assert sum(t * t for t in sq) == m and a >= 2
        den, G = kernels(m, orders, sq)
    elif variant == 2:
        import sys

        sys.path.insert(0, str(ROOT / "low"))
        import lattice11

        raw = [lattice11._pair(k, s, x, orders) for x in range(m + 1)]
        den = lcm(*(t.denominator for p, u in raw for t in u))
        G = [(p, Poly([int(v * den) for v in u])) for p, u in raw]
    else:
        raise ValueError(variant)
    h = low_jet(k, 1, orders)
    H = [
        Poly([integral(h[d, j]) for j in range(orders + 1)]) for d in range(1 + k // 2)
    ]

    @cache
    def pair(x, d):
        return G[x][1].mul_low(H[d], orders + 1)

    out = {}
    for d in range(k * r // 2 + 1):
        for j in range(k * s):
            gamma = r * j + d - m
            a = fold(j, k)
            z = fold(k * s - d - j, k * s)
            x = fold(gamma, D)
            y = integral(lead(k, 1, a) + lead(k, s, z) + G[x][0] - lead(k, r, d))
            if y > top:
                continue
            p = pair(x, a) * 2 * sgn(gamma)
            assert y + orders >= top, (k, r, y, orders, top)
            if y < 0:
                assert all(p[t] == 0 for t in range(-y)), (k, r, d, x, y)
                v = p.right_shift(-y)
            else:
                v = p.left_shift(y)
            out[d, z] = out.get((d, z), Poly([])) + v
    return den, out


def variation(k, r, forms, variant=0):
    if not forms:
        return []
    top = max(j for row in forms for d, j in row)
    den, kernel = coupling(k, r, top, variant)
    scale, integer = integral_rows(forms)
    bind = {}
    for (d, z), v in kernel.items():
        bind.setdefault(d, []).append((z, v))
    out = []
    for row in integer:
        ans = {}
        for d, vals in bind.items():
            f = Poly([row.get((d, j), 0) for j in range(top, -1, -1)])
            if not f:
                continue
            for z, p in vals:
                if p:
                    u = f.mul_low(p, top + 1)
                    ans[z] = ans.get(z, Poly([])) + u
        out.append(
            {
                (z, top - j): F(int(v), scale * den)
                for z, u in ans.items()
                for j, v in enumerate(u.coeffs())
                if v
            }
        )
    return out


def target_rows(b, p, n):
    return p + [
        (d, j + b.off[d]) for d in b.D for j in range(b.last[d] + 1, b.last[d] + 1 + n)
    ]


def maps(k, r, known, n, variant=0):
    b, p, W, M = data(k, r, known)
    targets = target_rows(b, p, n)
    if not targets:
        return [], [], [], []
    if n:
        upper, period = adjoint(b, p, [{t: 1} for t in targets])
        weights = [
            {**{u: -v for u, v in row.items()}, t: F(1)}
            for t, row in zip(targets, upper)
        ]
        for idx in range(b.h):
            assert all(weights[idx].get(u, 0) == v for u, v in W[idx].items())
            assert all(period[idx].get(ij, 0) == v for ij, v in M[idx].items())
    else:
        weights = W
        upper = [{u: -v for u, v in row.items() if u not in p and v} for row in W]
        period = M
    assert all(v.denominator == 1 for row in upper for v in row.values())
    lower, lp, _, _ = data(k, r - 1, known)
    response, _ = adjoint(lower, lp, variation(k, r, weights, variant))
    assert all(t not in lp for row in response for t in row)
    return targets, upper, response, period


def test_three(k, known):
    targets, U, D, _ = maps(k, 3, known, 5)
    _, lp, _, _ = data(k, 2, known)
    rows = {
        key(t): t
        for t in read(ROOT / "low" / "data" / name(k) / f"{name(k)}_r3_j100.csv")
    }
    for t, u, g in zip(targets, U, D):
        row = rows[3, *t]
        for v in polar(k, 2):
            if (2, *v) not in known or v in lp:
                continue
            if k == 5 and v in [(0, 5), (1, 5), (5, 5)]:
                lab = {0: "x", 1: "y", 5: "z"}[v[0]]
                assert g.get(v, 0) == int(row[lab]), (k, t, v, g.get(v), row[lab])
        for (d, j), z in u.items():
            if (3, d, j) not in known:
                assert z == int(row[f"u_{d}_{j}"])
    assert D == maps(k, 3, known, 5, 2)[2]


def run(k):
    known = found(k)
    path = directory(k)
    test_three(k, known)
    variation_rows = []
    for r in range(4, 11):
        tic = perf_counter()
        n = {4: 10, 5: 7, 6: 4}.get(r, 0)
        targets, U, D, _mom = maps(k, r, known, n)
        if not targets:
            continue
        assert len(D) == len(U)
        if r == 4:
            assert D == maps(k, r, known, n, 2)[2]
            assert D == maps(k, r, known, n, 1)[2]
        for t, g in zip(targets, D):
            for (d, j), v in sorted(g.items()):
                if (r - 1, d, j) in known:
                    continue
                if v:
                    variation_rows.append((r, *t, r - 1, d, j, v))
        maxden = max(
            [1]
            + [
                x.denominator
                for g in D
                for u, x in g.items()
                if (r - 1, *u) not in known
            ]
        )
        print(
            name(k),
            r,
            "rows",
            len(targets),
            "den",
            maxden,
            "seconds",
            round(perf_counter() - tic, 2),
            flush=True,
        )
    write(
        path / "response.csv",
        "r d j input_r input_d input_j coefficient",
        variation_rows,
    )
    return len(variation_rows)


if __name__ == "__main__":
    with ProcessPoolExecutor(3) as pool:
        print(sum(pool.map(run, [2, 3, 5])))
