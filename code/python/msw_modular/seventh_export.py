"""Compile the two rank-seven auxiliary calculations, periods and substitutions."""

import argparse
from pathlib import Path
from time import perf_counter

from charges import binary, jet, load_kernel, pack_kernel, tensor
from common import F, integral, lead, name, polar, read, sectors, write
from export import data, directory, found, label
from four import cover, lower
from interpolate import Inverse, decompose
from principal import frac
from sixth_export import evaluate_series, free_at

from continue4 import file4
from continue5 import file5
from continue6 import file6
from family7 import evaluate, jets, points
from fourth_op import blocks, lattice11, multi, nameP, triple331


def high(k):
    return {4: read(file4(k)), 5: read(file5(k)), 6: read(file6(k))}


def hvalue(row, inputs):
    s = F(0)
    for z, w in row.items():
        if z == "base":
            continue
        if isinstance(z, tuple):
            q, g = z
            t = inputs[q]
            s += w * (t * (t - 1) // 2 if q == g else t * inputs[g])
        elif w:
            s += w * inputs[z]
    return s


def as_series(k, H, inputs):
    return {
        r: evaluate_series(k, {u: hvalue(row, inputs) for u, row in g.items()})
        for r, g in H.items()
    }


def baseline(k, H):
    return {
        r: evaluate_series(k, {u: row.get("base", 0) for u, row in g.items()})
        for r, g in H.items()
        if r >= 5
    }


def particular(k, K, H, L, lib=None):
    """Apply operators to the lower jets in the origin or relative formula."""
    m = len(sectors(k, 7))
    A, M, N, P = K
    y = tensor(A, H[6], m, L)
    z = tensor(M, H[5], m, L)
    ans = [a + b for a, b in zip(y, z, strict=True)]
    if lib is None:
        return ans
    lattice11.select_alternate(True)
    X = H[3]
    H1 = jet(k, 1, L)
    left = tensor(N, H[4], m, L)
    right = tensor(P, X, m, L)
    y4 = tensor(binary(k, 3, 1, H1, L), X, len(H[4]), L)
    y4 = [x - y for x, y in zip(H[4], y4, strict=True)]
    mixed = tensor(binary(k, 4, 3, X, L, False), y4, m, L)
    x6 = tensor(binary(k, 3, 3, X, L), X, len(H[6]), L)
    cross = tensor(A, x6, m, L)
    G = multi(k, (3, 3, 1), [X, H1], L, triple331(k, 4, lib, True))
    triple = tensor(G, X, m, L)
    return [
        x + y + z + b - c / 2 + 3 * t
        for x, y, z, b, c, t in zip(ans, left, right, mixed, cross, triple, strict=True)
    ]


def verify_change(k, b, p, K, H, fields, rows, lib, test, depth):
    values = {
        z: (-1) ** (j // test) * ((j * j + (2 * test + 1) * j + test) % 23 + 1)
        for j, z in enumerate(fields)
    }
    L = max(j for d, j in rows)
    Y = as_series(k, H, values)
    part = particular(k, K, Y, L, lib)
    corrected = {
        u: hvalue(row, values) - frac(part[u[0]][u[1]]) for u, row in rows.items()
    }
    inv = Inverse(b, p, b.top + depth)
    input_values = {u: corrected[u] for u in polar(k, 7) if u not in p}
    restored = inv.expand(inv.inverse(input_values))
    errors = [(u, x - restored[u]) for u, x in corrected.items() if restored[u] != x]
    assert not errors, (k, len(errors), errors[:1])
    assert not any(v for (d, j), v in restored.items() if j < 0)


def build(k, lib, trial=False):
    h = 4
    clock = perf_counter()
    model = name(k)
    folder = Path("preview") / model if trial else directory(k)
    known = found(k)
    b, p, _, W = data(k, 7, known)
    extra = high(k)
    H = jets(k, extra)
    t, U, R, B = evaluate(k, h, lib, extra)
    loose = points(k, h, t, U, B, "trial")
    fine = loose if trial else points(k, h, t, U, B, "fine")
    final = points(k, h, t, U, B, "refined") if k == 5 and not trial else fine
    for z, x, y, w in zip(t, loose, fine, final, strict=True):
        assert x[0] == y[0] == w[0] and x[1] < 1e-8, (k, z, x[0] - w[0], x[1])
        assert trial or y[1] < (1e-10 if k == 5 else 1e-30), (k, z, y[1])
        assert trial or w[1] < 1e-30, (k, z, w[1])
    fine = final
    low = lower(k)
    inds = [z for z in polar(k, 7) if z not in p]
    fields = [label(r, *u) for r in range(3, 8) for u in free_at(k, r, known)]
    cols = set(fields)
    C = {z: cover(k, (7, *z), low) for z in inds + t}
    O = {z: (known[7, *z][2] if (7, *z) in known else 0) for z in inds}
    rows = {z: ({} if (7, *z) in known else {label(7, *z): 1}) for z in inds}
    anomaly = []
    for u, q, g in zip(t, fine, R, strict=True):
        n, e, c, a, pr = q
        assert c == C[u]
        O[u] = n
        rows[u] = {z: integral(x) for z, x in g.items()}
        v = n + c - a
        anomaly.append([7, *u, lead(k, 7, u[0]) + u[1], v, pr, v - pr, e])
    full = sorted(rows)
    assert len(full) == len(set(inds)) + len(t)
    assert all(
        (z in cols if isinstance(z, str) else all(x in cols for x in z))
        for u in full
        for z in rows[u]
    )
    K = blocks(k, 7, h, True) + load_kernel(nameP(k, h, True))
    L = max(j for d, j in full)
    origin = particular(k, K, baseline(k, H), L)
    base = {u: O[u] + C[u] - frac(origin[u[0]][u[1]]) for u in full}
    iv = Inverse(b, p, min(b.last) + h)
    poly, mom = decompose(iv, base)
    for z, row in zip(p, W, strict=True):
        s = sum(v * mom[w] for w, v in row.items())
        assert s == base[z] - sum(x * base[u] for u, x in U[t.index(z)].items())
        assert s == anomaly[t.index(z)][6]
    assert all(
        (v == 0 if u[1] < 0 else v == base[u]) for u, v in iv.expand(poly, mom).items()
    )
    print(
        model,
        "origin done",
        len(poly),
        len(mom),
        round(perf_counter() - clock, 1),
        flush=True,
    )
    for j in (1, 2):
        verify_change(k, b, p, K, H, fields, rows, lib, j, h)
        print(model, "change test", j, round(perf_counter() - clock, 1), flush=True)
    pack_kernel(folder / "r7_operators.csv", K)
    terms = [("constant", i, b.T[i] - j, x) for (i, j), x in sorted(poly.items()) if x]
    write(folder / "modular_form_r7.csv", "parameter column J_power coefficient", terms)
    write(
        folder / "r7_reduced_moments.csv",
        "column u value",
        [[i, u, x] for (i, u), x in sorted(mom.items())],
    )
    write(
        folder / "r7_anomaly.csv",
        "r d j q_power constant adjacent_plus_two reduced finite_sum_distance",
        anomaly,
    )
    head = [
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
    write(
        folder / f"{model}_r7_first4.csv",
        head + fields,
        (
            [
                model,
                7,
                d,
                (-d) % (7 * k),
                j,
                lead(k, 7, d) + j,
                O[d, j] + C[d, j],
                C[d, j],
                O[d, j],
                *(rows[d, j].get(a, 0) for a in fields),
            ]
            for d, j in full
        ),
    )
    write(
        folder / "r7_products.csv",
        "r d j factor left right coefficient",
        (
            [7, *u, "binomial2" if a == b else "product", a, b, rows[u][a, b]]
            for u in full
            for a, b in sorted(z for z in rows[u] if isinstance(z, tuple))
        ),
    )
    print(
        model,
        "rank seven",
        len(rows),
        len(fields),
        len(terms),
        "quadratics",
        sum(isinstance(z, tuple) for u in full for z in rows[u]),
        "seconds",
        round(perf_counter() - clock, 1),
        flush=True,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("k", type=int, nargs="+")
    p.add_argument("--trial", action="store_true")
    p.add_argument("--lib", default="trace8.dll")
    opts = p.parse_args()
    for k in opts.k:
        build(k, opts.lib, opts.trial)
