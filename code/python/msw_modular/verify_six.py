"""Re-read the rank-six files and verify identities over the rationals."""

from collections import Counter
from pathlib import Path

from charges import load_kernel
from common import F, covers, key, lead, name, polar, read, sectors
from export import data, directory, found, label
from four import lower
from interpolate import Inverse
from principal import frac
from read_six import evaluate
from response import maps
from sixth_export import free_at, from_lower, product_part


def verify(k, path=None):
    model = name(k)
    src = directory(k)
    path = path or src
    known = found(k)
    b, p, _W, M = data(k, 6, known)
    t, U, _, _ = maps(k, 6, known, 4)
    indep = set(polar(k, 6)) - set(p)
    rows = read(path / f"{model}_r6_first4.csv")
    fields = [z for z in rows[0] if z.startswith("u_")]
    assert fields == [label(r, *u) for r in (3, 4, 5, 6) for u in free_at(k, r, known)]
    R = {key(y)[1:]: y for y in rows}
    assert set(R) == indep | set(t) and len(R) == len(rows)
    assert Counter(d for d, j in t if (d, j) not in p) == {d: 4 for d in sectors(k, 6)}
    for (d, j), r in R.items():
        assert (
            r["X"] == model and key(r)[0] == 6 and F(r["q_power"]) == j + lead(k, 6, d)
        )
        assert int(r["mu"]) == (-d) % (6 * k) and F(r["q_power"]) < 4
        assert F(r["bar_Omega_constant"]) == F(r["multicover_constant"]) + int(
            r["Omega_constant"]
        )
        if (d, j) in indep:
            cols = {z: int(r[z]) for z in fields if int(r[z])}
            if (6, d, j) in known:
                assert not cols and known[6, d, j][3] == F(r["bar_Omega_constant"])
            else:
                assert cols == {label(6, d, j): 1} and int(r["Omega_constant"]) == 0
    an = {key(z)[1:]: z for z in read(path / "r6_anomaly.csv")}
    assert set(an) == set(t)
    free6 = free_at(k, 6, known)
    for u, v in zip(t, U, strict=True):
        assert F(an[u]["constant"]) == F(R[u]["bar_Omega_constant"]) - sum(
            w * F(R[j]["bar_Omega_constant"]) for j, w in v.items()
        )
        assert all(v.get(i, 0) == int(R[u][label(6, *i)]) for i in free6)
    for r, file in [(4, "response_two.csv"), (5, "response.csv")]:
        expected = {
            (key(z)[1:], label(r, int(z["input_d"]), int(z["input_j"]))): int(
                z["coefficient"]
            )
            for z in read(src / file)
            if key(z)[0] == 6
        }
        for i in free_at(k, r, known):
            a = label(r, *i)
            for v in t:
                assert expected.get((v, a), 0) == int(R[v][a])
    for file, indices in [
        ("r6_products.csv", ("left", "right")),
        ("r6_covers.csv", ("parameter",)),
    ]:
        seen = set()
        for y in read(path / file):
            r, d, j = key(y)
            z = tuple(y[c] for c in indices)
            assert (
                r == 6
                and (d, j) in R
                and ((d, j), z) not in seen
                and F(y["coefficient"])
            )
            assert all(a in fields and a.count("_") == 2 for a in z)
            seen.add(((d, j), z))
    poly = {
        (int(c["column"]), b.T[int(c["column"])] - int(c["J_power"])): F(
            c["coefficient"]
        )
        for c in read(path / "modular_form_r6.csv")
    }
    moments = {
        (int(c["column"]), int(c["u"])): F(c["value"])
        for c in read(path / "r6_reduced_moments.csv")
    }
    I = Inverse(b, p, min(b.last) + 4)
    H = from_lower(k, {}, fields)
    L = max(j for d, j in R)
    K = load_kernel(path / "r6_operators.csv")
    orig = product_part(k, K, H, L, b.n)
    h0 = {u: F(v["bar_Omega_constant"]) for u, v in R.items()}
    for (d, j), v in I.expand(poly, moments).items():
        if j < 0:
            assert v == 0
        else:
            assert v + frac(orig[d][j]) == h0[d, j]
    for row, z in zip(M, p, strict=True):
        assert sum(x * moments[u] for u, x in row.items()) == F(an[z]["reduced"])

    # A third simultaneous assignment, using just the files for the family.
    x = {v: (-1) ** (j // 3) * (j * j % 23 + 1) for j, v in enumerate(fields)}
    H1 = from_lower(k, x, fields)
    dx = {r: {u: v - H[r][u] for u, v in w.items()} for r, w in H1.items()}
    op = product_part(k, K, dx, L, b.n, dx[3])
    lo = lower(k)
    for row in read(src / f"{model}_r3_j100.csv"):
        lo[key(row)] = int(row["Omega_constant"]) + sum(
            x[a] * int(row[a]) for a in fields if a in row
        )
    varying = {}
    fixed = 0
    for X, r, d, j, mu, power, index, cover, bar, si, sb in evaluate(path, model, x):
        assert cover == sum(F(lo[u], n * n) for u, n in covers(k, 6, d, j))
        assert index + cover == bar
        assert (si == "fixed_under_assumptions") == ((6, d, j) in known)
        assert si == sb
        if si != "assigned":
            fixed += 1
        varying[d, j] = bar - h0[d, j] - frac(op[d][j])
    inv = Inverse(b, p, b.top + 4)
    corr = inv.expand(inv.inverse({u: varying[u] for u in indep}))
    assert all(corr[u] == v for u, v in varying.items())
    print(
        model,
        "rank six",
        len(R),
        "rows",
        fixed,
        "fixed",
        len(fields),
        "parameters",
        flush=True,
    )


if __name__ == "__main__":
    import sys

    for k in (2, 3, 5):
        verify(k, Path("preview") / name(k) if "--trial" in sys.argv else None)
