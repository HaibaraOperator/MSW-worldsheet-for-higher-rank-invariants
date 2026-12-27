"""Exact inversion and continuation of the theta principal-part map.

Index (i,t) denotes column V_i times J^(T_i-t). A positive excess
t-T_i indexes one Cauchy moment. The dependent polar rows are solved,
not set to zero. See PERIODS.md for the inhomogeneous term.
"""

from functools import cache
from math import lcm

from flint import fmpq, fmpz

from common import ROOT, F, key, lead, name, polar, read
from principal import Basis, Poly, Q, Z, frac, mono


def rat(x):
    if isinstance(x, F):
        return fmpq(x.numerator, x.denominator)
    return fmpq(x)


def scaled(arr):
    vals = list(map(rat, arr))
    den = lcm(*(int(a.q) for a in vals))
    return [fmpz((v * den).p) for v in vals], fmpz(den)


@cache
def recip(n):
    a = mono(3, 0, -24, n)
    b = [fmpz(1)]
    for i in range(1, n + 1):
        b.append(-sum(a[h] * b[i - h] for h in range(1, i + 1)))
    ans = Poly(b)
    assert ans.mul_low(a, n + 1) == Poly([1])
    return ans


def physical(b, d, t):
    return (d, b.off[d] + t)


def periods(b, L=None):
    L = b.top if L is None else L
    return [(i, t - b.T[i]) for i in b.D for t in range(b.T[i] + 1, L + 1)]


def late_maps(b):
    R = b.tail_rows
    width = b.top - b.cut
    if not R:
        return {}
    inv = recip(width)
    vals = [Poly([1])]
    for t in range(1, width + 1):
        vals.append(vals[-1].mul_low(inv, width + 1))
    v = {(d, i): a for d, i, a in b.cols(b.cut, width)}
    res = {}
    for i, u in periods(b):
        t = u + b.T[i]
        res[i, u] = {
            physical(b, d, s): sum(
                v[d, i][h] * vals[t - b.cut][s - t - h] for h in range(s - t + 1)
            )
            for d, s in R
        }
    return res


def select_pivots(b, rel, known):
    if not rel:
        return []
    k, r = b.k, b.r
    if r == 2:
        preferred = [(4 if k == 5 else 0, 5 if k == 5 else 4)]
    elif r == 3:
        preferred = [(1, {2: 7, 3: 8, 5: 11}[k])]
    else:
        preferred = []
    candidates = [physical(b, d, t) for d, t in b.tail_rows]
    p = []
    order = sorted(candidates, key=lambda v: (-lead(k, r, v[0]) - v[1], v[0]))
    for u in preferred + order:
        if u not in candidates or u in known or u in p:
            continue
        A = Z([[row[v] for v in p + [u]] for row in rel])
        if A.rank() == len(p) + 1:
            p.append(u)
        if len(p) == len(rel):
            break
    if len(p) != len(rel):
        raise ArithmeticError((k, r, "no independent tail pivots"))
    if preferred:
        return p

    # Reduce the minors, then check saturation on the entire polar matrix.
    def volume(cols):
        if len(set(cols)) != b.h:
            return 0
        return abs(int(Z([[a[u] for u in cols] for a in rel]).det()))

    while True:
        best = volume(p)
        z = p
        for j in range(len(p)):
            for u in order:
                if u in known:
                    continue
                new = p[:j] + [u] + p[j + 1 :]
                det = volume(new)
                if det and det < best:
                    z, best = new, det
        if z == p:
            return p
        p = z


def normalize(b, rel, pivots):
    if not rel:
        return []
    c = Z([[a[u] for u in pivots] for a in rel])
    inv = c.inv()
    slots = polar(b.k, b.r)
    z, d = (inv * Z([[a[u] for u in slots] for a in rel])).numer_denom()
    assert d == 1 or b.r == 2, (b.k, b.r, d)
    m = [{u: F(int(z[i, j]), int(d)) for j, u in enumerate(slots)} for i in range(b.h)]
    assert all(
        row[v] == int(i == j) for i, row in enumerate(m) for j, v in enumerate(pivots)
    )
    return m


def load_rel(b, folder=None):
    if not b.h:
        return []
    folder = folder or ROOT / "basis" / name(b.k)
    rows = [q for q in read(folder / "relations.csv") if int(q["r"]) == b.r]
    assert len(rows) == len(polar(b.k, b.r))
    return [{key(t)[1:]: int(t[f"w{i + 1}"]) for t in rows} for i in range(b.h)]


class Inverse:
    def __init__(self, b, pivots, L=None):
        self.b = b
        self.pivots = pivots
        self.L = max(b.top, L or 0)
        self.W = b.block(self.L)
        self.A, self.B = self.W[0].inv().numer_denom()
        self.tail = [
            j for j, (d, t) in enumerate(b.tail_rows) if physical(b, d, t) not in pivots
        ]
        self.pows = {0: Poly([1])}
        for direction, base, count in [
            (1, mono(3, 0, -24, self.L), b.cut),
            (-1, recip(self.L), self.L - b.cut),
        ]:
            v = self.pows[0]
            for power in range(1, count + 1):
                v = v.mul_low(base, self.L + 1)
                self.pows[direction * power] = v
        self.I = None
        if self.tail:
            full = b.tail()
            minor = Z(
                [[full[i, j] for j in range(len(b.tail_cols))] for i in self.tail]
            )
            assert minor.nrows() == minor.ncols()
            self.I = minor.inv()

    def inverse(self, values, moments=None):
        """Return rational polynomial coefficients for given independent polar values."""
        b = self.b
        moments = {} if moments is None else moments
        assert set(moments) <= set(periods(b, self.L))
        allvals = list(values.values()) + list(moments.values())
        _, den = scaled(allvals)

        def num(v):
            return (rat(v) * den).p

        target = [
            Z([[num(values.get(physical(b, d, s), 0))] for d in b.D])
            for s in range(b.top + 1)
        ]
        coeff = {}
        B = [Z(b.n, 1) for t in range(b.top + 1)]
        scale = fmpz(1)
        # Forward elimination of the early coefficient blocks. B[t] is
        # the coefficient already generated by earlier powers of J.
        for t in range(b.cut + 1):
            rhs = target[t] * scale
            for s in range(t):
                rhs -= self.W[t - s] * B[s]
            c = self.A * rhs
            if any(c[d, 0] % self.B for d in b.D):
                # Normally the denominator stabilizes in the first block.
                c, q = (Q(c) / self.B).numer_denom()
                for s in range(b.top + 1):
                    B[s] *= q
                scale *= q
            else:
                c = Z(b.n, 1, [c[d, 0] // self.B for d in b.D])
            y = c - B[t]
            for i in b.D:
                if y[i, 0]:
                    coeff[i, t] = fmpq(y[i, 0], den * scale)
            J = self.pows[b.cut - t]
            for s in range(t, b.top + 1):
                if J[s - t]:
                    B[s] += y * J[s - t]
            assert B[t] == c
        for (i, u), v in moments.items():
            t = b.T[i] + u
            if t > b.top:
                continue
            J = self.pows[b.cut - t]
            for s in range(t, b.top + 1):
                B[s][i, 0] += J[s - t] * num(v) * scale
        residual = []
        cache = {}
        for row in self.tail:
            d, t = b.tail_rows[row]
            if t not in cache:
                c = target[t] * scale
                for s in range(t + 1):
                    c -= self.W[t - s] * B[s]
                cache[t] = c
            residual.append(cache[t][d, 0])
        if self.I is not None:
            ans = self.I * Z(len(residual), 1, residual)
            for j, it in enumerate(b.tail_cols):
                if ans[j, 0]:
                    coeff[it] = ans[j, 0] / (den * scale)
        return coeff

    def expand(self, coeff, moments=None):
        """Return every Fourier coefficient up to the chosen row precision."""
        b = self.b
        allterms = dict(coeff)
        if moments:
            for (i, u), v in moments.items():
                assert u >= 1
                allterms[i, b.T[i] + u] = v
        nm, den = scaled(allterms.values())
        B = [Z(b.n, 1) for s in range(self.L + 1)]
        for (i, t), c in zip(allterms, nm):
            if not c or t > self.L:
                continue
            J = self.pows[b.cut - t]
            for s in range(t, self.L + 1):
                B[s][i, 0] += J[s - t] * c
        out = {}
        for t in range(self.L + 1):
            v = Z(b.n, 1)
            for s in range(t + 1):
                v += self.W[t - s] * B[s]
            for d in b.D:
                out[physical(b, d, t)] = frac(fmpq(v[d, 0], den))
        return out


def decompose(inv, series):
    """Change Fourier jet to J-polynomial terms and negative J moments.

    For diagnostics only. Assumes every required Fourier entry is supplied.
    Never use this to complete a partially specified series.
    """
    b = inv.b
    n = b.n
    L = inv.L
    terms = {}
    offsets = [physical(b, d, t) for t in range(L + 1) for d in b.D]
    vals = [0 if j < 0 else series[d, j] for d, j in offsets]
    nums, den = scaled(vals)
    target = [Z(n, 1, nums[t * n : (t + 1) * n]) for t in range(L + 1)]
    A = inv.W[0].inv()
    B = [Q(n, 1) for _ in range(L + 1)]
    for t in range(L + 1):
        u = Q(target[t]) / den
        for s in range(t):
            u -= inv.W[t - s] * B[s]
        c = A * u
        v = c - B[t]
        for i in b.D:
            terms[i, t] = frac(v[i, 0])
        J = inv.pows[b.cut - t]
        for s in range(t, L + 1):
            B[s] += v * J[s - t]
    return (
        {(i, t): v for (i, t), v in terms.items() if t <= b.T[i]},
        {(i, t - b.T[i]): v for (i, t), v in terms.items() if t > b.T[i]},
    )


def low_jet(k, r, L, folder=None):
    if folder is None:
        folder = ROOT / "basis" / name(k)
        if not (folder / f"{name(k)}_r1_j1000.csv").is_file():
            from read_six import locate

            folder = locate(name(k))
    n = 1000 if r < 3 else 100
    rows = read(folder / f"{name(k)}_r{r}_j{n}.csv")
    if r == 3 and L > n:
        rows.extend(read(folder / f"{name(k)}_r3_extended.csv"))
    field = "bar_Omega_constant" if "bar_Omega_constant" in rows[0] else "bar_Omega"
    return {key(t)[1:]: F(t[field]) for t in rows if int(t["j"]) <= L}


def diagnostics(k, r, L, folder=None):
    b = Basis(k, r)
    A = load_rel(b, folder)
    pivots = select_pivots(b, A, {})
    inv = Inverse(b, pivots, L)
    jet = low_jet(k, r, L, folder)
    poly, mu = decompose(inv, jet)
    nums = {u: jet[u] for u in polar(k, r) if u not in pivots}
    pred = inv.inverse(nums, mu)
    assert all(frac(pred.get(u, fmpq(0))) == v for u, v in poly.items())
    check = inv.expand(poly, mu)
    assert all(v == (0 if u[1] < 0 else jet[u]) for u, v in check.items())
    return poly, mu
