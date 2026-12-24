"""Assemble the complete quadratic rank-six family on a rectangular grade range."""

import argparse
from collections import defaultdict
from pathlib import Path

from flint import fmpq_poly as QP

from charges import binary, load_kernel, tensor
from common import (
    ROOT,
    F,
    covers,
    integral,
    key,
    lead,
    name,
    polar,
    read,
    write,
)
from export import data, directory, found, label
from extend_four import fourth
from four import cover, lower
from interpolate import Inverse, decompose, rat
from principal import frac
from response import maps


def depth(k):
    return 4


def recover(k, trial=False):
    model = name(k)
    path = ROOT / "basis" / "extra"

    def rows(q):
        return read(path / f"{model}_r6_twice{q}_1.csv")

    a = rows("144_76" if k == 5 else "132_70")
    b = rows("328_256" if k == 5 else "360_288") if not trial else a
    for x, y in zip(a, b, strict=True):
        assert all(x[t] == y[t] for t in x if t != "residual"), (k, key(x))
        assert F(x["residual"]) < F(1, 10**10)
        if not trial:
            assert F(y["residual"]) < F(1, 10**40)
    return {key(x)[1:]: x for x in b}


def evaluate_series(k, vec):
    return [
        QP([rat(F(vec[d, j])) for j in range(1 + max(y for x, y in vec if x == d))])
        for d in range(max(t[0] for t in vec) + 1)
    ]


def from_lower(k, values, keys):
    H = {}
    for r, ext in ((3, "j100"), (4, "first10"), (5, "first7")):
        table = (
            fourth(k) if r == 4 else read(directory(k) / f"{name(k)}_r{r}_{ext}.csv")
        )
        cols = [v for v in table[0] if v.startswith("u_") and v in keys]
        H[r] = {
            key(row)[1:]: F(row["bar_Omega_constant"])
            + sum(values.get(z, 0) * int(row[z]) for z in cols)
            for row in table
        }
    return H


def free_at(k, r, known):
    p = data(k, r, known)[1]
    return [u for u in polar(k, r) if u not in p and (r, *u) not in known]


def sparse(k, t):
    base = directory(k)
    D = defaultdict(dict)
    for file in ("response.csv", "response_two.csv"):
        for row in read(base / file):
            r, d, j = key(row)
            if r == 6 and (d, j) in t:
                a = tuple(int(row["input_" + u]) for u in ("r", "d", "j"))
                D[d, j][label(*a)] = int(row["coefficient"])
    cubic = read(ROOT / "basis" / "extra" / f"{name(k)}_r6third_{depth(k)}.csv")
    products = defaultdict(dict)
    for row in cubic:
        a = key(row)[1:]
        assert a in t
        i = label(3, int(row["d1"]), int(row["j1"]))
        x = F(row["coefficient"])
        if not row["j2"]:
            D[a][i] = D[a].get(i, 0) + x
        else:
            j = label(3, int(row["d2"]), int(row["j2"]))
            if i == j:
                D[a][i] = D[a].get(i, 0) + x
                x *= 2
            products[a][i, j] = integral(x)
    for v in D:
        D[v] = {a: integral(x) for a, x in D[v].items() if x}
    return D, products


def all_covers(k, rows):
    low = lower(k)
    vec = {}
    rr = read(directory(k) / f"{name(k)}_r3_j100.csv")
    fields = [t for t in rr[0] if t.startswith("u_")]
    for row in rr:
        low[key(row)] = int(row["Omega_constant"])
        vec[key(row)] = {t: int(row[t]) for t in fields if int(row[t])}
    const, coeff = {}, {}
    for u in rows:
        const[u] = cover(k, (6, *u), low)
        c = defaultdict(F)
        for v, n in covers(k, 6, *u):
            if v[0] == 3:
                for z, x in vec[v].items():
                    c[z] += F(x, n * n)
        coeff[u] = c
    return const, coeff


def evaluate(A, B, C, known, known_cov, par):
    result = {}
    for u, w in A.items():
        x = F(w) + known_cov[u] + sum(v * par.get(z, 0) for z, v in B[u].items())
        for (i, j), v in C[u].items():
            a = par.get(i, 0)
            x += v * (a * (a - 1) // 2 if i == j else a * par.get(j, 0))
        result[u] = x + sum(v * par.get(z, 0) for z, v in known[u].items())
    return result


def product_part(k, K, H, L, m, delta3=None):
    A, B, C = K
    x5 = tensor(A, evaluate_series(k, H[5]), m, L)
    x4 = tensor(B, evaluate_series(k, H[4]), m, L)
    out = [a + b for a, b in zip(x4, x5)]
    if delta3 is not None:
        X = evaluate_series(k, delta3)
        q = binary(k, 3, 3, X, L, False)
        x3 = tensor(C, X, m, L)
        cross = tensor(q, X, m, L)
        out = [a + b + c / 2 for a, b, c in zip(out, x3, cross)]
    return out


def build(k, trial=False):
    h = depth(k)
    model = name(k)
    path = directory(k) if not trial else Path("preview") / model
    known = found(k)
    b, p, _W, M = data(k, 6, known)
    origins = recover(k, trial)
    t, U, _, _ = maps(k, 6, known, h)
    assert set(t) == set(origins)
    indep = [v for v in polar(k, 6) if v not in p]
    full = sorted(indep + t)
    fields = [label(r, *u) for r in (3, 4, 5, 6) for u in free_at(k, r, known)]
    D, Q = sparse(k, set(t))
    c, A = all_covers(k, full)
    O = {}
    for u in indep:
        if (6, *u) in known:
            O[u] = known[6, *u][2]
            assert not A[u] and c[u] + O[u] == known[6, *u][3]
        else:
            O[u] = 0
            D[u][label(6, *u)] = 1
    anomaly = []
    for u, row in zip(t, U):
        z = origins[u]
        O[u] = int(z["Omega_candidate"])
        assert c[u] == F(z["multicover"])
        for y, x in row.items():
            if (6, *y) not in known and x:
                D[u][label(6, *y)] = integral(x)
        v = sum(x * (O[y] + c[y]) for y, x in row.items())
        assert v - c[u] == F(z["polar_contribution"])
        a = O[u] + c[u] - v
        assert a == sum(
            F(z[w]) for w in ("adjacent", "two", "reduced_anomaly_candidate")
        )
        anomaly.append(
            [
                6,
                *u,
                z["q_power"],
                a,
                z["adjacent"],
                z["two"],
                z["reduced_anomaly_candidate"],
                z["residual"],
            ]
        )
    for u in full:
        assert set(D[u]) <= set(fields) and set(A[u]) <= set(fields)
        assert all(i in fields and j in fields for i, j in Q[u])
    from charges import pack_kernel

    K = load_kernel(ROOT / "basis" / "extra" / f"{model}_block_6_4_1.csv")
    pack_kernel(path / "r6_operators.csv", K)
    L = max(j for d, j in full)
    H = from_lower(k, {}, fields)
    product = product_part(k, K, H, L, b.n)
    h0 = evaluate(O, D, Q, A, c, {})
    remainder = {u: x - frac(product[u[0]][u[1]]) for u, x in h0.items()}
    inv = Inverse(b, p, min(b.last) + h)
    poly, mom = decompose(inv, remainder)
    for i, g in enumerate(M):
        assert sum(v * mom[w] for w, v in g.items()) == F(
            origins[p[i]]["reduced_anomaly_candidate"]
        )
    check = inv.inverse({u: remainder[u] for u in indep}, mom)
    assert all(frac(check.get(z, 0)) == v for z, v in poly.items())
    # Full Fourier re-expansions of two simultaneous parameter changes.
    inv = Inverse(b, p, b.top + h)
    for i in (1, 2):
        delta = {
            a: (-1) ** (i + j) * ((j * 7 + i * j * j) % 11 + 1)
            for j, a in enumerate(fields)
        }
        hx = evaluate(O, D, Q, A, c, delta)
        H1 = from_lower(k, delta, fields)
        dx = {r: {u: v - H[r][u] for u, v in w.items()} for r, w in H1.items()}
        part = product_part(k, K, dx, L, b.n, dx[3])
        corrected = {u: hx[u] - h0[u] - frac(part[u[0]][u[1]]) for u in full}
        rec = inv.expand(inv.inverse({u: corrected[u] for u in indep}))
        errors = [(u, v - rec[u]) for u, v in corrected.items() if rec[u] != v]
        assert not errors, (k, len(errors), errors[:10])
        assert not any(v for (d, j), v in rec.items() if j < 0)
    terms = [("constant", i, b.T[i] - j, x) for (i, j), x in sorted(poly.items()) if x]
    write(
        path / f"{model}_r6_first{h}.csv",
        [
            "X",
            "r",
            "d",
            "mu",
            "j",
            "q_power",
            "bar_Omega_constant",
            "multicover_constant",
            "Omega_constant",
        ]
        + fields,
        (
            [
                model,
                6,
                d,
                (-d) % (6 * k),
                j,
                lead(k, 6, d) + j,
                h0[d, j],
                c[d, j],
                O[d, j],
                *(D[d, j].get(a, 0) for a in fields),
            ]
            for d, j in full
        ),
    )
    write(
        path / "r6_products.csv",
        "r d j factor left right coefficient",
        (
            (6, *u, "binomial2" if l == r else "product", l, r, x)
            for u in full
            for (l, r), x in sorted(Q[u].items())
            if x
        ),
    )
    write(
        path / "r6_covers.csv",
        "r d j parameter coefficient",
        ((6, *u, a, x) for u in full for a, x in sorted(A[u].items()) if x),
    )
    write(
        path / "r6_anomaly.csv",
        "r d j q_power constant adjacent two reduced finite_sum_distance",
        anomaly,
    )
    write(path / "modular_form_r6.csv", "parameter column J_power coefficient", terms)
    write(
        path / "r6_reduced_moments.csv",
        "column u value",
        [[i, u, v] for (i, u), v in sorted(mom.items())],
    )
    print(
        model,
        len(full),
        "rows",
        len(fields),
        "inputs",
        len(terms),
        "polynomial terms",
        sum(map(len, Q.values())),
        "quadratics",
        sum(map(len, A.values())),
        "cover terms",
        flush=True,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--trial", action="store_true")
    p.add_argument("--k", type=int, nargs="+", default=[2, 3, 5])
    a = p.parse_args()
    for k in a.k:
        build(k, a.trial)
