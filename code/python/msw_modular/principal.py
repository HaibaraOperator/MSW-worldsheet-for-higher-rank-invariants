"""All-rank homogeneous MSW interpolation by triangular blocks.
Uses the finite tail once. Early blocks use the same leading Vandermonde.
All power series arithmetic here is exact.
"""

import time
from concurrent.futures import ProcessPoolExecutor
from functools import cache
from math import ceil, gcd, isqrt

from flint import fmpq
from flint import fmpq_mat as Q
from flint import fmpz_mat as Z
from flint import fmpz_poly as Poly

from common import (
    MODELS,
    ROOT,
    F,
    cap,
    inputs,
    integral,
    lead,
    name,
    polar,
    sectors,
    sgn,
    write,
)


def frac(x):
    if isinstance(x, fmpq):
        return F(int(x.p), int(x.q))
    return F(x)


def idz(n):
    m = Z(n, n)
    for i in range(n):
        m[i, i] = 1
    return m


def scaled_theta(r, m, d, L):
    a = 1 if r % 2 == 0 else 2
    h = m - 2 * d if r % 2 else d
    den = 2 * m * a * a
    R = isqrt(den * L + h * h)
    v = [0] * (L + 1)
    for z in range(-R, R + 1):
        if (z - (m + 2 * d if r % 2 else d)) % (a * m):
            continue
        val = (sgn((z - 1) // 2) * z if m % 2 else sgn(z // 2)) if r % 2 else 1
        v[(z * z - h * h) // den] += val
    return Poly(v)


@cache
def eisen(w, L):
    v = [1] + [0] * L
    for i in range(1, L + 1):
        x = {2: -24, 4: 240, 6: -504}[w] * i ** (w - 1)
        for j in range(i, L + 1, i):
            v[j] += x
    return Poly(v)


@cache
def eta(w, L):
    E = eisen(2, L)
    v = [1]
    for i in range(1, L + 1):
        c = w * sum(E[j] * v[i - j] for j in range(1, i + 1))
        assert c % (24 * i) == 0
        v.append(int(c // (24 * i)))
    return Poly(v)


@cache
def mono(a, b, e, L):
    f = eta(e, L)
    if a:
        f = f.mul_low(eisen(4, L).pow_trunc(a, L + 1), L + 1)
    if b:
        f = f.mul_low(eisen(6, L), L + 1)
    return f


class Basis:
    def __init__(self, k, r):
        self.k = k
        self.r = r
        m = k * r
        self.m = m
        self.n = m // 2 + 1
        self.N = integral(24 * cap(k, r)) + (3 * m if r % 2 else 24 * (m // 8))
        self.w = F(1 + 2 * (m % 2), 2)
        self.K = 24 * m
        self.D = list(sectors(k, r))
        self.p = [
            F((m - 2 * d) ** 2, 8 * m) if r % 2 else F(d * d, 2 * m) for d in self.D
        ]
        assert sum(self.p) == F(self.n * (self.w + self.n - 1), 12)
        self.off = [
            integral(p - F(self.N, 24) - lead(k, r, d)) for d, p in enumerate(self.p)
        ]
        self.last = [ceil(F(self.N, 24) - p) - 1 for p in self.p]
        assert max(self.off) <= 0
        self.W = integral(F(self.N - 3, 2) - self.w)
        assert self.W % 2 == 0
        self.b = [(self.W // 2 - i) % 2 for i in self.D]
        self.a = [(self.W - 2 * i - 6 * b) // 4 for i, b in enumerate(self.b)]
        self.T = [a // 3 for a in self.a]
        self.cut = min(self.T + self.last) - int(r >= 4)
        self.top = max(self.last)
        self.h = sum(self.last) - sum(self.T)
        self.tail_rows = [
            (d, t)
            for t in range(self.cut + 1, self.top + 1)
            for d in self.D
            if t <= self.last[d]
        ]
        self.tail_cols = [
            (i, t)
            for t in range(self.cut + 1, max(self.T) + 1)
            for i in self.D
            if t <= self.T[i]
        ]
        assert len(self.tail_rows) - len(self.tail_cols) == self.h
        self.aux = -sum(self.off)
        self.size = sum(t + 1 for t in self.T) - self.aux
        assert self.size == len(polar(k, r)) - self.h

    def cols(self, t, L):
        E = eisen(2, L)
        f = [
            mono(self.a[i] - 3 * t, self.b[i], 24 * t - self.N, L)
            if self.T[i] >= t
            else None
            for i in self.D
        ]
        for d in self.D:
            g = scaled_theta(self.r, self.m, d, L)
            for i in self.D:
                if f[i] is not None:
                    yield d, i, g.mul_low(f[i], L + 1)
                if i == self.n - 1:
                    break
                v = integral(self.K * (self.w + 2 * i) / 12)
                u = integral(self.K * self.p[d])
                g = (
                    g.derivative().left_shift(1) * self.K
                    + g * u
                    - E.mul_low(g, L + 1) * v
                )

    def tail(self):
        R = self.tail_rows
        C = self.tail_cols
        if not R:
            return Z(0, 0)
        vals = {}
        for t in sorted({t for _, t in C}):
            for d, i, v in self.cols(t, self.top - t):
                vals[d, i, t] = v
        A = Z(
            len(R),
            len(C),
            [vals[d, i, t][s - t] if s >= t else 0 for d, s in R for i, t in C],
        )
        assert A.rank() == len(C)
        return A

    def block(self, L):
        n = self.n
        W = [Z(n, n) for _ in range(L + 1)]
        for d, i, v in self.cols(self.cut, L):
            for j in range(L + 1):
                W[j][d, i] = v[j]
        assert W[0].det()
        return W

    def relations(self):
        tail = self.tail()
        if self.h == 0:
            return []
        # Nullspace of the small tail modulo all upper monomials.
        u, h = tail.transpose().nullspace()
        assert h == self.h
        proj = Q(
            [[u[j, i] for j in range(len(self.tail_rows))] for i in range(h)]
        ).rref()[0]
        assert (proj * tail) == Q(h, len(self.tail_cols))
        P, _scale = proj.numer_denom()
        # Integer functionals on polar coefficients plus auxiliary negatives.
        n = self.n
        W = self.block(self.top)
        I = W[0].inv()
        weights = [Z(h, n) for _ in range(self.top + 1)]
        for a, (d, t) in enumerate(self.tail_rows):
            for i in range(h):
                weights[t][i, d] = P[i, a]
        J = mono(3, 0, -24, self.top)
        ZJ = Poly([1])
        B = [None] * (self.top + 1)
        for t in range(self.top, -1, -1):
            U = Z(h, n)
            for s in range(t + 1, self.top + 1):
                U += weights[s] * W[s - t]
            if t > self.cut:
                B[t] = weights[t] * W[0] + U
                continue
            B[t] = Z(h, n)
            for s in range(t + 1, self.top + 1):
                if ZJ[s - t]:
                    B[t] -= B[s] * ZJ[s - t]
            w, q = ((B[t] - U) * I).numer_denom()
            if q != 1:
                for s in range(t + 1, self.top + 1):
                    weights[s] *= q
                    B[s] *= q
                B[t] *= q
            weights[t] = w
            assert weights[t] * W[0] + U * q == B[t]
            ZJ = ZJ.mul_low(J, self.top + 1)
        A = []
        for a in range(h):
            row = {
                (d, j): int(weights[j - self.off[d]][a, d])
                for d, j in polar(self.k, self.r)
            }
            g = gcd(*row.values())
            assert g
            A.append({u: v // g for u, v in row.items()})
        return A


def measure(k):
    model = name(k)
    fixed = inputs(k)
    counts = []
    relrows = []
    header = ["r", "d", "j", "q_power"]
    for r in range(1, 11):
        tic = time.perf_counter()
        b = Basis(k, r)
        pol = polar(k, r)
        A = b.relations()
        unknown = sorted(
            [u for u in pol if (r, *u) not in fixed], key=lambda u: (-u[1], u[0])
        )
        if A:
            assert Q([[row[u] for u in unknown] for row in A]).rank() == len(A)
            for d, j in pol:
                relrows.append([r, d, j, lead(k, r, d) + j, *[a[d, j] for a in A]])
        counts.append(
            [
                model,
                r,
                b.n,
                b.N,
                b.W,
                b.size + b.aux,
                b.aux,
                len(pol),
                b.size,
                b.h,
                len(pol) - len(unknown),
                len(unknown) - b.h,
            ]
        )
        print(
            model,
            r,
            "poles",
            len(pol),
            "relations",
            b.h,
            "missing inputs",
            len(unknown) - b.h,
            "sec",
            round(time.perf_counter() - tic, 2),
            flush=True,
        )
    path = ROOT / "basis" / model
    write(
        path / "dimensions.csv",
        "X r sectors eta_power scalar_weight columns auxiliary polar dimension equations inputs free",
        counts,
    )
    h = max(row[9] for row in counts)
    write(
        path / "relations.csv",
        header + [f"w{i + 1}" for i in range(h)],
        [v + [""] * (4 + h - len(v)) for v in relrows],
    )
    return counts


if __name__ == "__main__":
    with ProcessPoolExecutor(3) as pool:
        rows = [row for block in pool.map(measure, MODELS.keys()) for row in block]
    write(
        ROOT / "basis" / "dimensions.csv",
        "X r sectors eta_power scalar_weight columns auxiliary polar dimension equations inputs free",
        rows,
    )
