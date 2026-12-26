"""Read full finite raw period and J data at a chosen assignment, ranks seven and eight."""

import argparse
import csv

from common import F, key, name, polar, read
from interpolate import Inverse, decompose
from principal import Basis, frac
from read_six import columns, evaluate, locate, records


def origin7(k, path, iv, coeff):
    from charges import load_kernel, tensor
    from sixth_export import evaluate_series

    b = iv.b
    K = load_kernel(path / "r7_operators.csv")
    assert len(K) == 4
    sub = {u: F(0) for u in coeff}
    for r, op in zip((6, 5), K[:2], strict=True):
        files, _, _ = columns(path, name(k), r, True)
        src = {key(t)[1:]: F(t["bar_Omega_constant"]) for t in records(files)}
        Y = tensor(op, evaluate_series(k, src), b.n, max(j for d, j in coeff))
        for d, j in sub:
            sub[d, j] += frac(Y[d][j])
    P = {}
    for t in read(path / "modular_form_r7.csv"):
        assert t["parameter"] == "constant"
        i = int(t["column"])
        u = i, b.T[i] - int(t["J_power"])
        assert u not in P
        P[u] = F(t["coefficient"])
    M = {
        (int(t["column"]), int(t["u"])): F(t["value"])
        for t in read(path / "r7_reduced_moments.csv")
    }
    for u, v in iv.expand(P, M).items():
        assert v == (coeff[u] - sub[u] if u[1] >= 0 else 0)
    return M


def raw8(k, path, coeff, x):
    out = {}
    if k == 5:
        for t in records([path / "r8_raw_dual.csv"]):
            p = int(t["column"]), int(t["u"])
            y = int(t["d"]), int(t["j"])
            out[p] = out.get(p, 0) + F(t["bar_weight"]) * coeff[y]
        return out
    for t in records([path / "r8_raw_moments.csv"]):
        p = int(t["column"]), int(t["u"])
        a, b = t["left"], t["right"]
        if not a:
            v = 1
        elif not b:
            v = x.get(a, 0)
        elif a == b:
            v = x.get(a, 0)
            v = v * (v - 1) // 2
        else:
            v = x.get(a, 0) * x.get(b, 0)
        out[p] = out.get(p, 0) + F(t["coefficient"]) * v
    return out


def check_x5_extension(path):
    """Recover the extended bar coefficients at the origin from both grids."""
    from flint import arb, ctx

    from check_period import real
    from common import lead

    terms = {
        key(z)[1:]: F(z["bar_Omega_constant"])
        for z in records([path / "X5_r7_extended.csv"])
    }
    assert len(terms) == 90
    with ctx.workprec(1400):
        for row in records([path / "X5_r7_extension_check.csv"]):
            d, j = int(row["d"]), int(row["j"])
            b = real(terms.pop((d, j)))
            q = lead(5, 7, d) + j
            assert 4 <= q < 9
            for source in ("middle", "fine"):
                h = F(row[source + "_height"])
                v = arb(int(row[source + "_mantissa"])) * arb(2) ** int(
                    row[source + "_exponent"]
                )
                e = abs(v * (2 * arb.pi() * real(h * q)).exp() - b).upper()
                assert e < (1e-42 if source == "middle" else 1e-78)
                f = float(row[source + "_grid"])
                assert abs(float(e) - f) < 1e-12 * f
    assert not terms


def check(k, r, x, extended=False):
    if extended and r != 7:
        raise ValueError("Extended moments only available for rank seven")
    path = locate(name(k))
    b = Basis(k, r)
    p = [key(t)[1:] for t in read(path / "pivots.csv") if int(t["r"]) == r]
    assert len(p) == b.h
    if k == 5 and extended:
        check_x5_extension(path)
    depth = {2: 6, 3: 7, 5: 9}[k] if extended else 4
    L = min(b.last) + depth if r == 7 else b.top
    iv = Inverse(b, p, L)
    y = {
        (d, j): bar
        for _, _, d, j, _, _, _, _, bar, _, _ in evaluate(path, name(k), x, r, extended)
    }
    P, M = decompose(iv, y)
    if r == 7 and not any(x.values()):
        if extended:
            base_iv = Inverse(b, p, min(b.last) + 4)
            base_y = {
                u: v for u, v in y.items() if u[1] <= b.last[u[0]] + b.off[u[0]] + 4
            }
            origin7(k, path, base_iv, base_y)
        else:
            origin7(k, path, iv, y)
    if r == 8:
        z = raw8(k, path, y, x)
        assert z.keys() <= M.keys()
        assert all(z.get(u, 0) == v for u, v in M.items())
    ind = set(polar(k, r)) - set(p)
    restored = iv.inverse({u: y[u] for u in ind}, M)
    assert all(frac(restored.get(u, 0)) == v for u, v in P.items())
    Y = iv.expand(restored, M)
    assert all((y[u] if u[1] >= 0 else 0) == v for u, v in Y.items())
    W = [t for t in read(path / "weights.csv") if int(t["r"]) == r]
    S = [t for t in read(path / "moments.csv") if int(t["r"]) == r]
    for i, u in enumerate(p, 1):
        a = sum(F(t[f"w{i}"] or 0) * y[key(t)[1:]] for t in W)
        c = sum(F(t[f"beta{i}"] or 0) * M[int(t["column"]), int(t["u"])] for t in S)
        assert a == c, (k, r, u)
    print(
        name(k),
        r,
        len(ind),
        len(p),
        len(M),
        "independent poles, pivots, raw moments checked",
        flush=True,
    )
    return {(i, b.T[i] - j): v for (i, j), v in P.items() if v} | {
        (i, -j): v for (i, j), v in M.items()
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("k", type=int, choices=(2, 3, 5))
    p.add_argument("r", type=int, choices=(7, 8))
    p.add_argument("--set", nargs="*", default=[])
    p.add_argument("--sample", action="store_true")
    p.add_argument("--extended", action="store_true")
    p.add_argument("--output", type=str)
    a = p.parse_args()
    x = {z: int(v) for z, v in (t.split("=", 1) for t in a.set)}
    assert len(x) == len(a.set)
    if a.sample:
        assert not x
        files = columns(locate(name(a.k)), name(a.k), a.r)[0]
        x = {
            u: (-1) ** i * (1 + i % 7)
            for i, u in enumerate(next(records(files)))
            if u.startswith("u_")
        }
    value = check(a.k, a.r, x, a.extended)
    if a.output:
        with open(a.output, "x", encoding="utf-8", newline="") as file:
            w = csv.writer(file, lineterminator="\n")
            w.writerow(["column", "J_power", "coefficient"])
            w.writerows((i, j, v) for (i, j), v in sorted(value.items()))
