"""Compile and check the rank-five affine family and all-order terms."""

import functools
import operator
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from flint import fmpq_poly as QP

from common import ROOT, F, integral, key, lead, name, polar, read, sectors, write
from export import data, directory, found, label
from four import cover, lower
from interpolate import Inverse, decompose, rat
from next_two import compute
from principal import frac
from response import coupling
from unequal import lattice11


def origins(k, trial=False):
    model = name(k)
    path = ROOT / "basis" / "extra"
    fast = read(path / f"{model}_r5_red112_60_0.csv")
    slow = fast if trial else read(path / f"{model}_r5_red300_256_0.csv")
    for a, b in zip(fast, slow, strict=True):
        assert all(a[t] == b[t] for t in a if t != "residual")
        assert F(a["residual"]) < F(1, 100000)
        if not trial:
            assert F(b["residual"]) < F(1, 10**40)
    return {key(b)[1:]: b for b in slow}


def contract(kernel, H, m, L):
    den, A = kernel
    out = [QP([]) for _ in range(m)]
    for (d, j), p in A.items():
        if H[j]:
            out[d] += QP(p).mul_low(H[j], L + 1)
    return [h / den for h in out]


def col(k, rank, table, field):
    return [
        QP(
            [
                rat(F(table[d, j][field]))
                for j in range(1 + max(u for e, u in table if e == d))
            ]
        )
        for d in sectors(k, rank)
    ]


def independent(k, n, known, trial):
    rows = {}
    low = lower(k)
    origin = origins(k, trial)
    b, p, W, M = data(k, 5, known)
    lattice11.select_alternate(False)
    targets, U, D, E, kernel = compute(k, n)
    assert set(targets) == set(origin)
    lattice11.select_alternate(True)
    assert compute(k, n)[:4] == (targets, U, D, E)
    lattice11.select_alternate(False)
    ind = [u for u in polar(k, 5) if u not in p]
    sub = {r: data(k, r, known)[1] for r in (3, 4)} | {5: p}
    free = {
        r: [u for u in polar(k, r) if u not in sub[r] and (r, *u) not in known]
        for r in (3, 4, 5)
    }
    fields = {r: [label(r, *u) for u in free[r]] for r in free}
    for u in ind:
        c = cover(k, (5, *u), low)
        v = known[5, *u][2] if (5, *u) in known else 0
        rows[u] = (
            F(v) + c,
            c,
            v,
            *([0] * (len(free[3]) + len(free[4]))),
            *[int(u == z) for z in free[5]],
        )
    rhs = []
    for z, up, mid, prev in zip(targets, U, D, E, strict=True):
        t = origin[z]
        c = cover(k, (5, *z), low)
        v = int(t["Omega_candidate"])
        assert c == F(t["multicover"])
        h = sum(x * rows[u][0] for u, x in up.items())
        assert h - c == F(t["polar_contribution"])
        val = v + c - h
        assert val == F(t["adjacent"]) + F(t["reduced_anomaly_candidate"])
        if z in p:
            assert W[p.index(z)][z] == 1
        factors = [
            [integral(op.get(u, 0)) for u in free[r]]
            for r, op in zip((3, 4, 5), (prev, mid, up))
        ]
        rows[z] = (F(v) + c, c, v, *functools.reduce(operator.iadd, factors, []))
        rhs.append(
            [
                5,
                *z,
                lead(k, 5, z[0]) + z[1],
                val,
                t["adjacent"],
                t["reduced_anomaly_candidate"],
                t["residual"],
                *functools.reduce(operator.iadd, factors[:2], []),
            ]
        )
    return b, p, ind, rows, fields, rhs, kernel, M


def build(k, trial=False):
    folder = directory(k)
    root = Path("preview") / name(k) if trial else folder
    depth = 7
    b, p, ind, rows, fs, rhs, kernel, M = independent(k, depth, found(k), trial)
    model = name(k)
    H3 = {key(t)[1:]: t for t in read(folder / f"{model}_r3_j100.csv")}
    H4 = {key(t)[1:]: t for t in read(folder / f"{model}_r4_first10.csv")}
    fields = functools.reduce(operator.iadd, fs.values(), [])
    assert set(fs[3] + fs[4]) == {z for z in H4[0, 0] if z.startswith("u_")}
    inv = Inverse(b, p, b.top + depth)
    L = max(j for d, j in rows)
    K14 = coupling(k, 5, L)
    K13 = coupling(k, 4, max(u for d, u in H4), 2)
    for (d, u), s in K14[1].items():
        if s:
            delta = next(i for i, v in enumerate(s.coeffs()) if v)
            assert max(j for e, j in rows if e == d) - delta <= max(
                j for e, j in H4 if e == u
            )
    origin = contract(K14, col(k, 4, H4, "bar_Omega_constant"), b.n, L)
    # Subtract the adjacent product before changing to the J coordinate.
    for u in rhs:
        t = u[1], u[2]
        if t in p:
            w = data(k, 5, found(k))[2][p.index(t)]
            assert sum(w[z] * frac(origin[z[0]][z[1]]) for z in w) == F(u[5])
    base = {z: t[0] - frac(origin[z[0]][z[1]]) for z, t in rows.items()}
    I0 = Inverse(b, p, min(b.last) + depth)
    const, mom = decompose(I0, base)
    assert all(
        sum(v * mom[ij] for ij, v in M[l].items()) == F(rhs[l][6])
        for l in range(len(p))
    )
    poly = I0.inverse({u: base[u] for u in ind}, mom)
    assert all(frac(poly.get(ij, 0)) == x for ij, x in const.items())
    terms = [["constant", i, b.T[i] - j, x] for (i, j), x in sorted(const.items()) if x]
    for j, field in enumerate(fields):
        part = [QP([]) for _ in b.D]
        if field in fs[3] + fs[4]:
            v4 = col(k, 4, H4, field)
            if field in fs[3]:
                v3 = col(k, 3, H3, field)
                trans = contract(K13, v3, len(v4), L)
                v4 = [h - a for h, a in zip(v4, trans)]
                part = contract(kernel, v3, b.n, L)
            y = contract(K14, v4, b.n, L)
            part = [x + z for x, z in zip(part, y)]
        direct = {(d, u): rows[d, u][3 + j] - frac(part[d][u]) for d, u in ind}
        poly = inv.inverse(direct)
        expand = inv.expand(poly)
        for (d, u), t in rows.items():
            assert t[3 + j] == expand[d, u] + frac(part[d][u]), (model, d, u, field)
        assert not any(v for (d, u), v in expand.items() if u < 0)
        terms.extend(
            [field, i, b.T[i] - a, v] for (i, a), v in sorted(poly.items()) if v
        )
    header = [
        "X",
        "r",
        "d",
        "mu",
        "j",
        "q_power",
        "bar_Omega_constant",
        "multicover",
        "Omega_constant",
    ] + fields
    write(
        root / f"{model}_r5_first7.csv",
        header,
        [
            [model, 5, d, (-d) % (5 * k), j, lead(k, 5, d) + j, *v]
            for (d, j), v in sorted(rows.items())
        ],
    )
    write(
        root / "r5_anomaly.csv",
        [
            "r",
            "d",
            "j",
            "q_power",
            "constant",
            "adjacent",
            "reduced",
            "finite_sum_distance",
        ]
        + fs[3]
        + fs[4],
        rhs,
    )
    write(root / "modular_form_r5.csv", "parameter column J_power coefficient", terms)
    write(
        root / "r5_reduced_moments.csv",
        "column u value",
        [[i, u, v] for (i, u), v in sorted(mom.items())],
    )
    print(
        model,
        len(rows),
        "rows",
        len(fields),
        "parameters",
        len(terms),
        "terms",
        flush=True,
    )
    return len(rows)


if __name__ == "__main__":
    import argparse

    p = argparse.ArgumentParser()
    p.add_argument("--trial", action="store_true")
    p.add_argument("--k", nargs="+", type=int, default=[2, 3, 5])
    opt = p.parse_args()
    with ProcessPoolExecutor(3) as pool:
        print(sum(pool.map(build, opt.k, [opt.trial] * len(opt.k))))
