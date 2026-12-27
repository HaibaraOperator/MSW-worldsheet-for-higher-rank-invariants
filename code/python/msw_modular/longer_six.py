"""Quadratic rank-six continuation with bounded memory and two linear kernels."""

from collections import defaultdict
from math import lcm
from time import perf_counter

from flint import fmpq_poly as QP
from flint import fmpz_mat as Z

from charges import binary, pack_kernel
from common import F, integral, key, lead, name, read, sectors, write
from export import data, found, label
from fourth_op import blocks
from next_two import back
from read_dual import shifts
from read_six import records
from sixth_export import all_covers
from transpose import adjoint


def prepare(operator):
    den = lcm(*(int(p.denom()) for p in operator.values()))
    return den, {u: (v * den).numer() for u, v in operator.items()}


def lower(src, out, model, r):
    tag = {3: "j100", 4: "first10", 5: "first7"}[r]
    files = [src / f"{model}_r{r}_{tag}.csv", src / f"{model}_r{r}_extended.csv"]
    if r != 3:
        more = f"{model}_r{r}_longer.csv"
        files.append(out / more if (out / more).exists() else src / more)
    first = next(records(files))
    names = list(first)[9:]
    table = {}
    for row in records(files):
        u = key(row)[1:]
        assert u not in table
        table[u] = [int(row[z]) for z in names]
    keys = sorted(u for u, v in table.items() if any(v))
    M = Z([table[u] for u in keys])
    return names, table, keys, M


def contract(kernel, rows, columns):
    names, table, keys, M = columns
    response = back(kernel, rows)
    for h in response:
        missing = set(h) - table.keys()
        if missing:
            raise ArithmeticError(("Need more lower coefficients", sorted(missing)[:5]))
    den = lcm(*(x.denominator for h in response for x in h.values()))
    A = Z([[int(h[u] * den) if u in h else 0 for u in keys] for h in response])
    B = A * M
    return [
        {z: F(int(B[i, j]), den) for j, z in enumerate(names) if B[i, j]}
        for i in range(len(rows))
    ]


def span(K, rows, table):
    terms = [defaultdict(F) for x in rows]
    for r, g in zip((5, 4, 3), K, strict=True):
        for a, v in zip(terms, contract(g, rows, table[r]), strict=True):
            for z, x in v.items():
                a[z] += x
    return terms


def symmetric(k, rows, table):
    names, H, _, _ = table
    L = max(j for row in rows for d, j in row)
    square = [{} for x in rows]
    for i, a in enumerate(names):
        linear = [QP([H[d, j][i] for j in range(L + 1)]) for d in sectors(k, 3)]
        kernel = prepare(binary(k, 3, 3, linear, L, False))
        values = contract(kernel, rows, table)
        for q, v in zip(square, values, strict=True):
            for b, y in v.items():
                pair = tuple(sorted((a, b)))
                value = integral(y)
                if b in names[:i]:
                    assert q[pair] == value
                else:
                    q[pair] = value
    return square


def original_products(src, model):
    old = defaultdict(dict)
    for row in records(
        [src / "r6_products.csv", src / f"{model}_r6_more_products.csv"]
    ):
        z = key(row)[1:]
        a, b = sorted((row["left"], row["right"]))
        assert (a, b) not in old[z]
        assert row["factor"] == ("binomial2" if a == b else "product")
        old[z][a, b] = int(row["coefficient"])
    return old


def save_linear(k, out, stem, header, added):
    if k == 5:
        for lo in (0, 8):
            write(
                out / (stem + f"longer_d{lo:02d}-{lo + 7:02d}.csv"),
                header,
                (z for z in added if lo <= int(z[2]) < lo + 8),
            )
    else:
        write(out / (stem + "longer.csv"), header, added)


def quadratic(k, src, out, result, depth):
    """Compare every old order. Write only the added orders in the original basis."""
    tic = perf_counter()
    X = name(k)
    stem = f"{X}_r6_"
    assert depth <= 50
    known = found(k)
    basis, pivots, _, _ = data(k, 6, known)
    table = {r: lower(src, out, X, r) for r in (3, 4, 5)}
    pack_kernel(out / "r6_longer_operators.csv", blocks(k, 6, 50, True))
    K = [tuple(prepare(g) for g in blocks(k, 6, 50, alt)) for alt in (True, False)]
    files = [src / (stem + "first4.csv"), src / (stem + "extended.csv")]
    header = list(next(records(files)))
    fields = header[9:]
    prior = {
        key(t)[1:]: t
        for t in records(files)
        if F(t["q_power"]) >= 0 or key(t)[1:] in pivots
    }
    Q = original_products(src, X)
    affected = {u[1:]: v for u, v in shifts(src, 6).items() if u[0] == 6}
    delta = (
        {key(t)[1:]: int(t["delta_Omega"]) for t in read(src / "r6_fixed_delta.csv")}
        if affected
        else {}
    )
    covers, coeffs = all_covers(
        k,
        set(prior) | set(result) | {key(t)[1:] for t in records(files)},
    )
    added = []
    over = []
    corrections = []
    products = []
    for d0 in sectors(k, 6):
        targets = sorted(u for u in prior.keys() | result.keys() if u[0] == d0)
        U, _moments = adjoint(basis, pivots, [{u: 1} for u in targets])
        del _moments
        W = [
            {**{v: -x for v, x in row.items()}, u: F(1)}
            for row, u in zip(U, targets, strict=True)
        ]
        a = span(K[0], W, table)
        assert a == span(K[1], W, table)
        print(X, "linear", d0, len(W), round(perf_counter() - tic, 1), flush=True)
        cross = symmetric(k, W, table[3])
        for u, L, v, h in zip(targets, a, U, cross, strict=True):
            for z, x in v.items():
                if (6, *z) not in known:
                    L[label(6, *z)] += x
                for field, t in coeffs[z].items():
                    L[field] += x * t
            for field, t in coeffs[u].items():
                L[field] -= t
            for (f, g), t in h.items():
                if f == g:
                    L[f] += F(t, 2)
            assert not L.keys() - set(fields)
            d, j = u
            if u in result:
                n, c = result[u]
            else:
                n, c = (
                    int(prior[u]["Omega_constant"]),
                    F(prior[u]["multicover_constant"]),
                )
            assert c == covers[u]
            row = [X, 6, d, (-d) % (k * 6), j, lead(k, 6, d) + j, n + c, c, n] + [
                integral(L.get(z, 0)) for z in fields
            ]
            shift = integral(sum(x * affected.get(z, 0) for z, x in v.items()))
            if u in prior:
                assert list(map(str, row)) == list(prior[u].values()), (
                    u,
                    [
                        (z, str(y), prior[u].get(z))
                        for z, y in zip(header, row)
                        if str(y) != prior[u].get(z)
                    ][:4],
                )
                assert shift == delta.get(u, 0)
                assert h == Q.pop(u, {}), u
                continue
            added.append(row)
            if shift:
                corrections.append([X, 6, d, j, lead(k, 6, d) + j, "", shift])
            over.extend([6, d, j, z, x] for z, x in sorted(coeffs[u].items()) if x)
            products.extend(
                [6, d, j, "binomial2" if f == g else "product", f, g, x]
                for (f, g), x in sorted(h.items())
                if x
            )
        print(
            X,
            "symmetric",
            d0,
            len(added),
            len(products),
            round(perf_counter() - tic, 1),
            flush=True,
        )
    assert len(added) == len(result) and not Q
    save_linear(k, out, stem, header, added)
    write(out / (stem + "longer_covers.csv"), "r d j parameter coefficient", over)
    if affected:
        write(
            out / (stem + "longer_delta.csv"),
            "X r d j q_power parameter delta_Omega",
            corrections,
        )
    for lo in range(0, len(sectors(k, 6)), 4):
        hi = min(lo + 3, len(sectors(k, 6)) - 1)
        path = out / (stem + f"longer_products_d{lo:02d}-{hi:02d}.csv")
        write(
            path,
            "r d j factor left right coefficient",
            (z for z in products if lo <= z[1] <= hi),
        )
    print(
        X,
        "new rows, products, covers and shifts",
        len(added),
        len(products),
        len(over),
        len(corrections),
        flush=True,
    )
