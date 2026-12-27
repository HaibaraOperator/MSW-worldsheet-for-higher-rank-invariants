"""Polynomial part and normalized moments of a rational MSW series."""

from functools import cache
from math import lcm

from flint import fmpq
from flint import fmpq_mat as Q
from flint import fmpz_mat as Z

from common import F, key, name, polar, read
from cusp_basis import load
from interpolate import Inverse, rat, recip, scaled
from principal import Basis, Poly, frac, idz, mono
from read_six import locate


def normalized(b, m, A, L):
    """The power series F with U=diag(q^alpha) F, keeping terms through q^L."""
    base = min(m)
    hi = L + max(m)
    n = b.n
    assert L >= 0
    den = lcm(*(int(x.numer_denom()[1]) for x in A))
    result = Z(n * (hi - base + 1), n)
    for t in range(base, 1 + min(hi, max(b.T))):
        sub = Z(n, n)
        for i in b.D:
            if b.T[i] >= t:
                for j in b.D:
                    v = A[b.T[i] - t][i, j] * den
                    assert v.q == 1
                    sub[i, j] = v.p
        if sub.is_zero():
            continue
        W = Z(result.nrows(), n)
        for d, i, f in b.cols(t, hi - t):
            for z in range(hi - t + 1):
                W[(t - base + z) * n + d, i] = f[z]
        result += W * sub
    for d in b.D:
        for j in b.D:
            assert all(not result[z * n + d, j] for z in range(m[d] - base))
    blocks = [
        Z(n, n, [result[(z + m[d] - base) * n + d, j] for d in b.D for j in b.D])
        for z in range(L + 1)
    ]
    assert blocks[0] == idz(n) * den
    return [Q(M) / den for M in blocks]


def action(A, vec):
    """Matrix polynomial times a Laurent polynomial in J."""
    if not vec:
        return {}
    cols = {}
    n = A[0].nrows()
    for (i, p), v in vec.items():
        if p not in cols:
            cols[p] = Q(n, 1)
        cols[p][i, 0] = rat(v)
    out = {}
    for p, V in cols.items():
        for j, B in enumerate(A):
            if j + p not in out:
                out[j + p] = Q(n, 1)
            out[j + p] += B * V
    return {(i, t): frac(X[i, 0]) for t, X in out.items() for i in range(n) if X[i, 0]}


@cache
def factors(L, first, last):
    S = mono(3, 0, -24, L)
    Si = recip(L)
    pows = {0: Poly([1])}
    for base, direction, limit in ((S, 1, last), (Si, -1, -first)):
        for j in range(1, limit + 1):
            pows[j * direction] = pows[(j - 1) * direction].mul_low(base, L + 1)
    return pows


class Cusp:
    """Change basis on a complete initial interval in each component."""

    def __init__(self, k, r, extra=0, src=None):
        self.b = b = Basis(k, r)
        self.src = src or locate(name(k))
        self.m, self.p, self.A, self.R = load(self.src, b)
        self.end = [t + x for t, x in zip(self.m, b.off, strict=True)]
        self.pivot = [int(d in dict(self.p)) for d in b.D]
        self.first = -max(self.end)
        self.extra = extra
        self.last = extra + int(bool(self.p))
        self.indices = {
            (d, j) for d in b.D for j in range(self.end[d] + self.pivot[d] + 1 + extra)
        }
        self.indep = set(polar(k, r)) - set(self.p)
        self.moments = {
            (d, u) for d in b.D for u in range(1, extra + 1 + self.pivot[d])
        }
        self.terms = normalized(b, self.m, self.A, self.last - self.first)
        self.integer = all(M.numer_denom()[1] == 1 for M in self.terms)
        if self.integer:
            self.terms = [M.numer_denom()[0] for M in self.terms]
        self.powers = factors(self.last - self.first, -self.last, -self.first)

    def transform(self, data, independent=False):
        """Return the J polynomial and only the moments justified by the input range."""
        b = self.b
        if set(data) != (self.indep if independent else self.indices):
            raise ValueError("Supply every required coefficient exactly once")
        h = 0 if independent else self.last
        E = [0] * b.n if independent else [self.extra + v for v in self.pivot]
        nums, den = scaled(
            data.get((d, t + self.end[d]), 0)
            for t in range(self.first, h + 1)
            for d in b.D
        )
        work = []
        coeff = []
        P = {}
        M = {}
        for a, t in enumerate(range(self.first, h + 1)):
            v = Z(b.n, 1, nums[b.n * a : b.n * (a + 1)])
            if not self.integer:
                v = Q(v)
            for j in range(a):
                v -= self.terms[a - j] * work[j]
            work.append(v)
            z = v * 1
            for j in range(a):
                z -= coeff[j] * self.powers[-self.first - j][a - j]
            coeff.append(z)
            for d in b.D:
                if t > E[d]:
                    continue
                x = frac(fmpq(z[d, 0], den) if self.integer else z[d, 0] / den)
                if t > 0:
                    M[d, t] = x
                elif x:
                    P[d, -t] = x
        assert set(M) == (set() if independent else self.moments)
        return P, M

    def expand(self, P, M):
        """Evaluate via the original theta columns, cancelling auxiliary powers exactly."""
        b = self.b
        if set(M) != self.moments:
            raise ValueError("Incomplete or excess moment data")
        if not all(t >= 0 for i, t in P):
            raise ValueError("Expected a polynomial")
        V = action(self.A, {**P, **{(i, -u): v for (i, u), v in M.items()}})
        assert all(t <= b.T[i] for i, t in V)
        pos = {(i, b.T[i] - t): v for (i, t), v in V.items() if t >= 0}
        neg = {(i, -t): v for (i, t), v in V.items() if t < 0}
        inv = self.old()
        cold = inv.expand(pos, neg)
        assert all(not v for (d, j), v in cold.items() if j < 0)
        return {u: cold[u] for u in self.indices}

    def old(self):
        if not hasattr(self, "_inv"):
            self._inv = Inverse(self.b, self.p, self.b.top + self.extra)
        return self._inv

    def cross_check(self, data, P, M):
        b = self.b
        assert self.expand(P, M) == data
        indep = {z: data[z] for z in self.indep}
        if M:
            assert self.transform(indep, True) == (P, {})
        alt = self.old().inverse(indep)
        assert action(self.R, {(i, b.T[i] - t): v for (i, t), v in alt.items()}) == P
        if self.p:
            weights = [t for t in read(self.src / "weights.csv") if int(t["r"]) == b.r]
            for n, (d, j) in enumerate(self.p, 1):
                assert M[d, 1] == sum(
                    (F(t[f"w{n}"] or 0) * data[key(t)[1:]] for t in weights), F(0)
                )
        return len(P), len(M)
