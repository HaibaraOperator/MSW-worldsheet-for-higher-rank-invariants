"""Compile rank-four integral affine series and the all-order expression."""

from concurrent.futures import ProcessPoolExecutor

from common import ROOT, F, integral, key, lead, name, polar, read, write
from export import data, directory, found, label
from four import cover, lower
from four_bounds import check
from interpolate import Inverse, decompose
from principal import Poly, frac
from response import coupling, maps


def origin(k):
    model = name(k)
    acc = ROOT / "basis" / "extra"
    trial = read(acc / f"{model}_r4_96_54.csv")
    cert = read(acc / f"{model}_r4_280_256.csv")
    result = {}
    for t, v in zip(trial, cert, strict=True):
        assert all(t[g] == v[g] for g in v if g != "residual")
        assert F(t["residual"]) < F(1, 20) and F(v["residual"]) < F(1, 10**40)
        result[key(v)[1:]] = v
    return result


def build(k):
    check(k)
    known = found(k)
    low = lower(k)
    F0 = origin(k)
    model = name(k)
    root = directory(k)
    b, p, W, M = data(k, 4, known)
    t, U, D, _per = maps(k, 4, known, 10)
    assert set(F0) == set(t)
    indep = [u for u in polar(k, 4) if u not in p]
    row3 = {key(v)[1:]: v for v in read(root / f"{model}_r3_j100.csv")}
    fields3 = [v for v in row3[0, 0] if v.startswith("u_")]
    free3 = [tuple(map(int, v.split("_")[1:])) for v in fields3]
    free4 = [u for u in indep if (4, *u) not in known]
    fields4 = [label(4, *u) for u in free4]
    fields = fields3 + fields4
    rows = {}
    for u in indep:
        c = cover(k, (4, *u), low)
        x = known[4, *u][2] if (4, *u) in known else 0
        rows[u] = (F(x) + c, c, x, *([0] * len(fields3)), *[int(u == z) for z in free4])
    rhs = []
    for i, (z, upper, prev) in enumerate(zip(t, U, D)):
        x = int(F0[z]["Omega_candidate"])
        c = cover(k, (4, *z), low)
        assert c == F(F0[z]["multicover"])
        y = sum(v * rows[u][0] for u, v in upper.items())
        assert y - c == F(F0[z]["polar_contribution"])
        assert x + c - y == F(F0[z]["anomaly_candidate"])
        u3 = [integral(prev.get(u, 0)) for u in free3]
        u4 = [integral(upper.get(u, 0)) for u in free4]
        rows[z] = (x + c, c, x, *u3, *u4)
        rhs.append([4, *z, lead(k, 4, z[0]) + z[1], x + c - y, F0[z]["residual"], *u3])
        if z in p:
            assert i == p.index(z)
            assert sum(v * rows[u][0] for u, v in W[i].items() if v) == x + c - y
    L = b.top + 10
    inv = Inverse(b, p, L)
    # Recover every required negative moment at the origin by decomposing
    # the Fourier jet. The common last order is min_d(last[d]+10).
    lim = min(b.last) + 10
    check_inv = Inverse(b, p, lim)
    series = {z: rr[0] for z, rr in rows.items()}
    constant, mom = decompose(check_inv, series)
    assert all(
        sum(v * mom[a] for a, v in M[l].items()) == rhs[l][4] for l in range(len(p))
    )
    orig = check_inv.inverse({u: series[u] for u in indep}, mom)
    assert all(frac(orig.get(ij, 0)) == v for ij, v in constant.items())
    polynomial = [
        ["constant", i, b.T[i] - j, v] for (i, j), v in sorted(constant.items()) if v
    ]
    den, kernel = coupling(k, 4, L)
    for col, field in enumerate(fields):
        if col < len(fields3):
            f = [
                Poly([int(row3[d, j][field]) for j in range(L + 1)])
                for d in range(1 + 3 * k // 2)
            ]
            terms = {
                d: sum(
                    (v.mul_low(f[a], L + 1) for (i, a), v in kernel.items() if i == d),
                    Poly([]),
                )
                for d in b.D
            }
            particular = lambda d, j, terms=terms: (
                F(int(terms[d][j]), den) if j >= 0 else F(0)
            )
        else:
            particular = lambda d, j: F(0)
        need = {u: F(rows[u][col + 3]) - particular(*u) for u in indep}
        poly = inv.inverse(need)
        g = inv.expand(poly)
        for u, v in rows.items():
            assert particular(*u) + g[u] == v[col + 3], (model, u, field)
        assert all(not x for (d, j), x in g.items() if j < 0)
        for (i, j), v in sorted(poly.items()):
            if v:
                polynomial.append([field, i, b.T[i] - j, frac(v)])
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
        root / f"{model}_r4_first10.csv",
        header,
        [
            [model, 4, d, (-d) % (4 * k), j, lead(k, 4, d) + j, *vals]
            for (d, j), vals in sorted(rows.items())
        ],
    )
    write(
        root / "r4_anomaly.csv",
        ["r", "d", "j", "q_power", "constant", "finite_sum_distance"] + fields3,
        rhs,
    )
    write(
        root / "modular_form_r4.csv", "parameter column J_power coefficient", polynomial
    )
    write(
        root / "r4_moments.csv",
        "column u value",
        [[i, u, v] for (i, u), v in sorted(mom.items())],
    )
    print(
        model,
        len(rows),
        len(polynomial),
        "polynomial terms",
        len(fields),
        "inputs",
        flush=True,
    )
    return len(rows)


if __name__ == "__main__":
    import sys

    with ProcessPoolExecutor(3) as pool:
        print(
            "rank-four rows",
            sum(pool.map(build, [int(v) for v in sys.argv[1:]] or [2, 3, 5])),
        )
