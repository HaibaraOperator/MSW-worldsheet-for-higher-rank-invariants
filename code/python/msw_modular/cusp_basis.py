"""Normalize the theta columns at the last independent negative exponents."""

import argparse
from pathlib import Path

from flint import fmpq_mat as Q
from flint import fmpz_mat as Z

from common import F, key, lead, name, read, write
from interpolate import rat
from principal import Basis, frac, idz
from read_six import locate


def profile(b, src):
    rows = [t for t in read(src / "pivots.csv") if int(t["r"]) == b.r]
    pivots = [key(t)[1:] for t in rows]
    assert len(pivots) == b.h and [int(t["equation"]) for t in rows] == list(
        range(1, b.h + 1)
    )
    p = {d: j for d, j in pivots}
    assert len(p) == len(pivots)
    assert all(b.last[d] + b.off[d] == j for d, j in pivots)
    m = [b.last[d] - int(d in p) for d in b.D]
    assert sum(m) == sum(b.T) and min(m) >= 0 and min(b.T) >= min(m)
    return m, pivots


def multiply(A, B, n):
    out = [Q(n, n) for _ in range(len(A) + len(B) - 1)]
    for i, a in enumerate(A):
        for j, b in enumerate(B):
            out[i + j] += a * b
    return out


def inverse(A, b, m):
    n = b.n
    c = max(m) - min(b.T)
    assert c >= 0
    R = [A[0].inv()]
    for i in range(1, c + 1):
        v = Q(n, n)
        for j in range(1, min(len(A), i + 1)):
            v += A[j] * R[i - j]
        R.append(-R[0] * v)
    ident = [Q(idz(n))] + [Q(n, n)] * (len(A) + len(R) - 2)
    assert multiply(A, R, n) == ident and multiply(R, A, n) == ident
    return R


def change(b, m):
    """Solve only the last blocks. Row d has prescribed leading common order m[d]."""
    c = min(m)
    rows = [(d, t) for d in b.D for t in range(c, m[d] + 1)]
    cols = [(i, t) for i in b.D for t in range(c, b.T[i] + 1)]
    h = len(rows)
    assert h == len(cols)
    series = {
        (d, i, t): f
        for t in range(c, max(b.T) + 1)
        for d, i, f in b.cols(t, max(m) - c)
    }
    mat = Z(
        h,
        h,
        [series[d, i, t][s - t] if s >= t else 0 for d, s in rows for i, t in cols],
    )
    target = Z(h, b.n)
    for a, (d, t) in enumerate(rows):
        if t == m[d]:
            target[a, d] = 1
    ans = mat.solve(target)
    assert mat * ans == target
    A = [Q(b.n, b.n) for _ in range(1 + max(b.T) - c)]
    for a, (i, t) in enumerate(cols):
        for j in b.D:
            A[b.T[i] - t][i, j] = ans[a, j]
    R = inverse(A, b, m)
    return A, R, h


def verify_moments(b, R, pivots, betas):
    c = 0
    assert len(R) <= b.top - min(b.T) + 1
    for l, (d, j) in enumerate(pivots, 1):
        expected = {(i, u): F(t[f"beta{l}"] or "0") for (i, u), t in betas.items()}
        actual = {
            (i, u + 1): frac(B[d, i]) for i in b.D for u, B in enumerate(R) if B[d, i]
        }
        assert actual == {z: v for z, v in expected.items() if v}, (
            b.k,
            b.r,
            l,
            actual,
            expected,
        )
        c += len(actual)
    return c


def blocks(b, A, R):
    for label, M in (("A", A), ("R", R)):
        for l, G in enumerate(M):
            for i in b.D:
                for j in b.D:
                    if G[i, j]:
                        yield name(b.k), b.r, label, i, j, l, frac(G[i, j])


def load(src, b):
    m, p = profile(b, src)
    A = [Q(b.n, b.n) for _ in range(1 + max(b.T) - min(m))]
    R = [Q(b.n, b.n) for _ in range(1 + max(m) - min(b.T))]
    for row in read(src / "cusp_basis.csv"):
        if int(row["r"]) != b.r:
            continue
        i, j, l = [int(row[k]) for k in ("row", "column", "J_power")]
        M = {"A": A, "R": R}[row["matrix"]]
        assert row["X"] == name(b.k) and not M[l][i, j]
        M[l][i, j] = rat(F(row["coefficient"]))
    assert R == inverse(A, b, m)
    return m, p, A, R


def build(k, src, out):
    X = name(k)
    beta = read(src / "moments.csv")
    forms = []
    shifts = []
    tally = []
    for r in range(1, 11):
        b = Basis(k, r)
        m, p = profile(b, src)
        A, R, h = change(b, m)
        B = {(int(t["column"]), int(t["u"])): t for t in beta if int(t["r"]) == r}
        terms = verify_moments(b, R, p, B)
        rows = list(blocks(b, A, R))
        forms.extend(rows)
        for d in b.D:
            j = m[d] + b.off[d]
            q = lead(k, r, d) + j
            assert j >= 0 and -2 <= q < 0 and (q < -1) == (d in dict(p))
            shifts.append(
                [X, r, d, j, q, b.last[d] + b.off[d], m[d], int(d in dict(p))]
            )
        tally.append(
            [
                X,
                r,
                b.n,
                h,
                len(A) - 1,
                len(R) - 1,
                len(rows),
                sum(b.top - t for t in b.T),
                len(p),
                terms,
            ]
        )
        print(*tally[-1], flush=True)
    write(out / "cusp_basis.csv", "X r matrix row column J_power coefficient", forms)
    write(
        out / "cusp_orders.csv",
        "X r d last_independent_j q_power last_polar_j common_t pivot_sector",
        shifts,
    )
    write(
        out / "cusp_check.csv",
        "X r sectors system_size max_A_degree max_R_degree matrix_entries original_moment_slots adapted_polar_moments beta_entries_checked",
        tally,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("k", type=int, choices=(2, 3, 5), nargs="+")
    p.add_argument("--dest", type=Path)
    a = p.parse_args()
    for k in a.k:
        src = locate(name(k))
        build(k, src, a.dest / name(k) if a.dest else src)
