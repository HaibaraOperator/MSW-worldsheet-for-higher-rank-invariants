"""Rank certificates for the response of nonnegative orders to unresolved MSW indices."""

import argparse
from math import ceil
from pathlib import Path
from time import perf_counter

from flint import fmpz
from flint import nmod_mat as Mat
from flint import nmod_poly as Poly

from common import integral, key, name, read, write
from cusp_basis import load
from cusp_series import normalized
from principal import Basis, eisen, mono, scaled_theta
from read_six import locate

PRIME = 1000000007


def residue(v, p):
    return (int(v.p) % p) * pow(int(v.q), -1, p) % p


def widths(src, b, m):
    """Check that the unfixed primitive indices are terminal intervals in both charts."""
    cols = []
    for mode in ("combined", "combined_gv"):
        tab = {
            key(t): t["coordinate"]
            for t in read(src / (mode + "_coordinates.csv"))
            if int(t["r"]) == b.r and t["kind"] == "index"
        }
        assert tab == {
            key(t): t["parameter"]
            for t in read(src / (mode + "_polar.csv"))
            if int(t["r"]) == b.r and t["status"] == "input"
        }
        cols.append(tab)
    assert cols[0] == cols[1]
    remain = cols[0].copy()
    h = []
    for d in b.D:
        j = m[d] + b.off[d]
        count = 0
        while (b.r, d, j - count) in remain:
            del remain[b.r, d, j - count]
            count += 1
        h.append(count)
    assert not remain
    return h


def reduce_poly(f, p):
    return Poly([int(v) % p for v in f.coeffs()], p)


def series(b, m, A, L, p):
    """F of the normalized basis, reducing the theta construction in the prime field."""
    base = min(m)
    size = L + 1 + max(m) - base
    E = reduce_poly(eisen(2, size - 1), p)
    D = b.D
    g = []
    for d in D:
        y = reduce_poly(scaled_theta(b.r, b.m, d, size - 1), p)
        row = []
        for i in D:
            row.append(y)
            if i == D[-1]:
                break
            v = integral(b.K * (b.w + 2 * i) / 12)
            u = integral(b.K * b.p[d])
            y = y.derivative().left_shift(1) * b.K + y * u - E.mul_low(y, size) * v
        g.append(row)
    H = [[Poly([], p) for j in D] for i in D]
    for i in D:
        for t in range(base, b.T[i] + 1):
            f = (
                reduce_poly(mono(b.a[i] - 3 * t, b.b[i], 24 * t - b.N, size - 1), p)
                .left_shift(t - base)
                .truncate(size)
            )
            for j in D:
                v = residue(A[b.T[i] - t][i, j], p)
                if v:
                    H[i][j] += f * v
    F = []
    for d in D:
        row = []
        for j in D:
            z = sum((g[d][i].mul_low(H[i][j], size) for i in D if H[i][j]), Poly([], p))
            assert not z.truncate(m[d] - base)
            y = z.right_shift(m[d] - base).truncate(L + 1)
            assert int(y[0]) == int(d == j)
            row.append(y)
        F.append(row)
    return F


def check_exact(b, m, A, F, L, p):
    """Compare with the independent rational construction on the full joint-test range."""
    H = normalized(b, m, A, L)
    for i, M in enumerate(H):
        for d in b.D:
            for a in b.D:
                assert residue(M[d, a], p) == int(F[d][a][i]), (b.k, b.r, i, d, a)


def single(b, flags, h, F, count, p):
    """Test every one-order block on the last free index in each sector."""
    C = [[f for f in g] for g in F]
    if min(h) == 0:
        # On X8 at rank three one sector has no free primitive index.
        # Replace its direction by J U_0 and clear the forbidden constant.
        assert h.count(0) == 1 and h[0] >= 2
        z = h.index(0)
        S = reduce_poly(mono(3, 0, -24, count + 2), p)
        c = int(F[z][0].mul_low(S, 2)[1])
        for d in b.D:
            C[d][z] = F[d][0].mul_low(S, count + 3).right_shift(1) - F[d][z] * c
    ans = []
    for j in range(count):
        A = Mat(b.n, b.n, [C[d][a][j + 1 + flags[d]] for d in b.D for a in b.D], p)
        t = int(A.det())
        ans.append((name(b.k), b.r, j, b.n, t, b.n if t else A.rank()))
    return ans


def joint(b, flags, h, F, p, curves=()):
    """Use J^i U_d and clear the terminal intervals that are too short."""
    n = b.n
    pure = sum(h)
    N = pure + len(curves)
    B = ceil(N / n)
    low = min(h)
    high = max([max(h)] + [i + 1 for v in curves for i, d in v])
    size = high + B + 2
    S = reduce_poly(mono(3, 0, -24, size), p)
    powers = [Poly([1], p)]
    for _ in range(1, high):
        powers.append(powers[-1].mul_low(S, size))
    good = [(i, d) for i in range(high) for d in b.D if i < h[d]]
    bad = [(i, d) for i in range(low, high) for d in b.D if i >= h[d]]
    assert len(good) == pure and len(bad) == high * n - pure
    positions = {v: j for j, v in enumerate(bad)}
    ix = {v: j for j, v in enumerate(good[low * n :])}
    offset = low * n
    gap = N - offset
    # The columns with exponents below low automatically preserve all constraints.
    T = Mat(B * n, offset, p)
    V = Mat(B * n, gap, p)
    W = Mat(B * n, len(bad), p)
    R = Mat(len(bad), gap, p)
    D = Mat(len(bad), len(bad), p)
    for i, a in [*good, *bad]:
        extra = (i, a) in positions
        if extra:
            col = positions[i, a]
            M = W
        elif i < low:
            col = i * n + a
            M = T
        else:
            col = ix[i, a]
            M = V
        for d in b.D:
            f = F[d][a].mul_low(powers[i], i + B + 2)
            t = i + 1 + flags[d]
            for s in range(B):
                M[s * n + d, col] = f[t + s]
            for m in range(h[d], i + 1):
                C = D if extra else R
                C[positions[m, d], col] = f[i - m]
    for c, v in enumerate(curves, pure - offset):
        for u, x in v.items():
            # R is subtracted, so prescribed curve changes enter with minus sign.
            R[positions[u], c] = -int(x.numerator) * pow(int(x.denominator), -1, p) % p
    if bad:
        assert all(int(D[j, j]) == 1 for j in range(len(bad)))
        if gap:
            Y = D.solve(R)
            assert D * Y == R
            V -= W * Y
            del Y
    del W, D, R

    # Include every sector up to the last order. Select independent rows at the last order.
    M = Mat(N, N, p)
    for j in range(N):
        for i in range(offset):
            M[j, i] = T[j, i]
        for i in range(gap):
            M[j, offset + i] = V[j, i]
    determinant = int(M.det())
    head = (B - 1) * n
    chosen = list(range(N - head))
    if not determinant:
        U = Mat(N, B * n, p)
        for j in range(B * n):
            for i in range(offset):
                U[i, j] = T[j, i]
            for i in range(gap):
                U[offset + i, j] = V[j, i]
        Z, rank = U.rref()
        assert rank == N
        del U
        assert all(int(Z[i, i]) == 1 for i in range(head))
        chosen = []
        t = head
        for i in range(head, N):
            while t < B * n and not Z[i, t]:
                t += 1
            assert t < B * n and int(Z[i, t]) == 1
            chosen.append(t - head)
            for j in range(offset):
                M[i, j] = T[t, j]
            for j in range(gap):
                M[i, offset + j] = V[t, j]
            t += 1
        determinant = int(M.det())
        if not determinant:
            raise ArithmeticError((b.k, b.r, N, p, "inconclusive minor"))
    return B, head, N, " ".join(map(str, chosen)), determinant


def run(k, r, src, p, count, exact=True):
    start = perf_counter()
    X = name(k)
    b = Basis(k, r)
    m, pivots, A, _ = load(src, b)
    flags = [int(d in dict(pivots)) for d in b.D]
    h = widths(src, b, m)
    N = sum(h)
    B = ceil(N / b.n)
    L = max(h) + B + 2
    F = series(b, m, A, max(count + 2, L), p)
    if exact:
        check_exact(b, m, A, F, L, p)
    S = single(b, flags, h, F, count, p) if count else []
    fail = [s for s in S if s[-1] < b.n]
    print(
        X,
        r,
        "single",
        len(S),
        len(fail),
        fail[:2],
        round(perf_counter() - start, 1),
        flush=True,
    )
    B, u, v, selected, minor = joint(b, flags, h, F, p)
    if fail or u != (B - 1) * b.n or v != N:
        raise ArithmeticError((X, r, p, "inconclusive rank test", u, v, fail[:2]))
    print(X, r, "joint", N, b.n, B, u, v, round(perf_counter() - start, 1), flush=True)
    return S, [
        X,
        r,
        b.n,
        N,
        min(h),
        max(h),
        p,
        count,
        len(fail),
        B - 1,
        u,
        B,
        v,
        v - u,
        selected,
        minor,
    ]


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("k", type=int, choices=[2, 3, 5], nargs="+")
    ap.add_argument("--dest", type=Path, required=True)
    ap.add_argument("--prime", type=int, default=PRIME)
    ap.add_argument("--start", type=int, default=3)
    ap.add_argument("--stop", type=int, default=10)
    ap.add_argument("--count", type=int, default=1000)
    ap.add_argument("--fast", action="store_true")
    args = ap.parse_args()
    if not fmpz(args.prime).is_prime() or args.prime < 5:
        ap.error("Use a prime above three coprime to all basis denominators")
    if not 3 <= args.start <= args.stop <= 10 or args.count < 0:
        ap.error("Choose ranks three through ten and a nonnegative count")
    for k in args.k:
        src = locate(name(k))
        path = args.dest / name(k)
        S = []
        J = []
        for r in range(args.start, args.stop + 1):
            s, j = run(k, r, src, args.prime, args.count, not args.fast)
            S.extend(s)
            J.append(j)
        write(
            path / "order_ranks.csv",
            "X r sectors indices shortest longest prime single_orders single_defects before before_rank sufficient sufficient_rank last_sector_count last_sectors determinant_mod_prime",
            J,
        )
        write(
            path / "order_minors.csv", "X r order sectors determinant_mod_prime rank", S
        )
