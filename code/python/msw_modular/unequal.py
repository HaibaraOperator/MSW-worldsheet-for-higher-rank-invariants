"""Anomalous triple (s,1,1), for s >= 1. See Alexandrov-Bendriss (5.99), Appendix G. See TRIPLE.md."""

import sys
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import permutations
from math import ceil, isqrt, lcm
from time import perf_counter

from flint import fmpz_poly as P

from common import ROOT

sys.path.insert(0, str(ROOT / "low"))
import lattice11
import primitive

dtheta, thN = lattice11.dtheta, lattice11.thN
eisenstein, eta = primitive.eisenstein, primitive.eta


def sg(x):
    return (x > 0) - (x < 0)


def orbit(s, L):
    # Argument order is unit, heavy, unit.
    @cache
    def canon(x, y, z):
        if s == 1:
            return min(
                tuple(sorted((x, y, z))), tuple(sorted((-v) % L for v in (x, y, z)))
            )
        return min(
            (y, min(x, z), max(x, z)), ((-y) % (s * L), *sorted(((-x) % L, (-z) % L)))
        )

    def f(x, y):
        return canon(x % L, y % (s * L), (-x - y) % L)

    return f


def axes(k, s, top, verbose=False):
    r = s + 2
    L = k * r
    N = L * s
    t0 = perf_counter()
    lim = N * top + N * L // 8
    f = orbit(s, L)
    mult = Counter()
    for x in range(L):
        for z in range(s * x % r, N, r):
            mult[f(x, z)] += 1
    gen = defaultdict(lambda: defaultdict(int))
    e2 = defaultdict(lambda: defaultdict(int))
    # Half lattice by simultaneous charge inversion.
    for u in range(1, isqrt(4 * lim // (s * r)) + 1):
        rad = isqrt(4 * lim - s * r * u * u)
        for v in range((s * u - rad + 1) // 2, (s * u + rad) // 2 + 1):
            if v == 0 or v == s * u:
                continue
            av = abs(v)
            sv = sg(v)
            n0 = s * (s + 1) // 2 * u * u + v * v - s * u * v
            dx = (r - 1) * u - v
            dz = 2 * v - s * u
            for i in range(1, (lim - n0) // (s * u) + 1):
                x = -i
                n1 = n0 + s * u * i
                for j in range((-sv * s * x) % r, (lim - n1) // av + 1, r):
                    z = -sv * j
                    g = (s * x + (s + 1) * z) // r
                    if g:
                        h = n1 + av * j
                        gen[f(x, z), f(x - dx, z - dz)][h] += (
                            8 * x * g * sv * (1 + (j != 0))
                        )
    if verbose:
        print(
            "gen",
            len(gen),
            sum(map(len, gen.values())),
            round(perf_counter() - t0, 1),
            flush=True,
        )
    # G.2: collect the six orders of the single coincidences.
    D = 24 * 12 * (k * s * (s + 1)) ** 2 * 2
    for table in gen.values():
        for n in table:
            table[n] *= D // 24
    orders = Counter(permutations((s, 1, 1)))
    for (a, b, c), order in orders.items():
        if s == 1 or a == s:
            project = lambda x, z: f(z, x)
        elif b == s:
            project = lambda x, z: f(x, z)
        else:
            project = lambda x, z: f(x, -x - z)
        M = k * a * b * (a + b)
        hmax = lim // (s // c)
        for t in range(-isqrt(2 * hmax // (a + b)), isqrt(2 * hmax // (a + b)) + 1):
            if not t:
                continue
            q0 = (a + b) * t * t * (s // c) // 2
            step = 2 if c % 2 == 0 else 1
            for h in range(0, (lim - q0) // (abs(t) * (s // c)) + 1, step):
                y = -sg(t) * h
                diff = sg(y) - sg(t)
                n = q0 + h * abs(t) * (s // c)
                cap = max(M, h * max(a, b) // r)
                period = (a + b) // step
                A0 = (-a * y * pow(r, -1, period)) % period
                for A in range(A0 - ((cap + A0) // period) * period, cap + 1, period):
                    x = (a * y + r * A) // (a + b)
                    z = y - x
                    g = (b * y - c * A) // (a + b)
                    v = order * diff * x * g * (sg(x) - sg(A)) * (D // 24)
                    e = 0
                    if 1 <= A <= M:
                        w = M * order * diff * y * (D // (24 * 12 * 2 * M * M))
                        v += w * (M * M - 3 * (M - 2 * A) ** 2)
                        e = -w * M
                    if v or e:
                        pair = project(x, z), project(x - a * t, z - b * t)
                        if v:
                            gen[pair][n] += v
                        if e:
                            e2[pair][n] += e
    if verbose:
        print(
            "single",
            len(gen),
            sum(map(len, gen.values())),
            round(perf_counter() - t0, 1),
            flush=True,
        )
    return gen, e2, mult, D


def double(k, ranks, V):
    a, b, c = ranks
    r = a + b + c
    i = k * r * a * b
    j = k * r * b * c
    p = k * a * b * (a + b) // 2
    q = k * b * c * (b + c) // 2

    def p1(t):
        return 7 - 120 * t**2 + 240 * t**4

    def p2(t):
        return 1 - 12 * t**2

    def p3(t):
        return t * (1 - 4 * t * t)

    def p4(t):
        return 2 * t + int(t == -Q(1, 2))

    for d in range(b):
        x = Q((-V[0] - k * r * a * c * d) % i, i) - Q(1, 2)
        y = Q((V[2] - k * r * a * c * d) % j, j) - Q(1, 2)
        v = (
            Q((k * b) ** 2, 360)
            * (
                Q(a**3 * (r**3 - (a + b) ** 3), c * (b + c)) * p1(x)
                + Q(c**3 * (r**3 - (b + c) ** 3), a * (a + b)) * p1(y)
            )
            - Q(p * q, 9) * p2(x) * p2(y)
            + Q(4, 3) * (p**2 * p3(x) * p4(y) + q**2 * p3(y) * p4(x))
        )
        yield v, (i * p2(x) + j * p2(y)) / 36, -Q(r + b, 72 * b)


def aux(k, s, U, n):
    L = k * (s + 2)
    ans = defaultdict(lambda: [Q(0)] * (n + 1))
    for a in range((-U[1]) % (s + 2), L, s + 2):
        p, t = thN(L, a, n)
        for ri, u in zip((s, 1, 1), U):
            assert (u + a * ri) % (s + 2) == 0
            w, seq = dtheta(k * ri, ((u + a * ri) // (s + 2)) % (k * ri), n)
            p += w
            t = [sum(t[j] * seq[i - j] for j in range(i + 1)) for i in range(n + 1)]
        for i, x in enumerate(t):
            ans[p][i] += x
    nonzero = [p for p, v in ans.items() if any(v)]
    if not nonzero:
        return None
    p0 = min(nonzero)
    out = [Q(0)] * (n + 1)
    for p in nonzero:
        m = int(p - p0)
        assert m == p - p0
        for i in range(n + 1 - m):
            out[i + m] += ans[p][i]
    D = lcm(*(x.denominator for x in out))
    return p0, P([int(x * D) for x in out]), D


def triple_h(k, s, top, verbose=False):
    assert s >= 1
    t0 = perf_counter()
    L = k * (s + 2)
    N = L * s
    gen, e2, mult, D = axes(k, s, top, verbose)
    n = top + ceil(Q(L, 8))
    A = {U: aux(k, s, U, n) for U in mult}
    if verbose:
        print("aux", len(A), round(perf_counter() - t0, 1), flush=True)
    E = P([int(a) for a in eisenstein(2, n)])
    EE = E.mul_low(E, n + 1)
    out = {V: defaultdict(Q) for V in mult}
    for V, U in gen.keys() | e2.keys():
        if A[U] is None:
            continue
        p, t, den = A[U]
        c = gen[V, U]
        g = e2[V, U]
        start = min((*c, *g))
        end = n + 1 - start // N
        assert all(not (j - start) % N for j in (*c, *g))
        w = P([c.get(start + N * i, 0) for i in range(end)])
        if g:
            w += E.mul_low(P([g.get(start + N * i, 0) for i in range(end)]), end)
        for i, x in enumerate(t.mul_low(w, end).coeffs()):
            if x:
                out[V][p + Q(start, N) + i] += Q(int(x), den * D * mult[V])
    for V in mult:
        if A[V] is None:
            continue
        p, t, den = A[V]
        cc = [Q(0)] * 3
        lift = (V[0], V[1], -V[0] - V[1])
        for perm in permutations(range(3)):
            for vals in double(
                k, tuple((s, 1, 1)[i] for i in perm), tuple(lift[i] for i in perm)
            ):
                for j, x in enumerate(vals):
                    cc[j] -= x / (6 * 64)
        scale = lcm(*(x.denominator for x in cc))
        q = P([int(scale * cc[0])]) + int(scale * cc[1]) * E + int(scale * cc[2]) * EE
        for i, x in enumerate(t.mul_low(q, n + 1).coeffs()):
            if x:
                out[V][p + i] += Q(int(x), den * scale)
    if verbose:
        print("end", round(perf_counter() - t0, 1), flush=True)
    phase = -1 if k % 2 and not s % 2 else 1
    return {
        V: {p: phase * x for p, x in v.items() if x and p <= top}
        for V, v in out.items()
    }


if __name__ == "__main__":
    from triple import triple

    for k in [2, 3, 5]:
        top = 3
        t = triple(k, top)
        G = triple_h(k, 1, top)
        f = orbit(1, 3 * k)
        assert set(G) == {f(*u[:2]) for u in t}
        assert all(G[f(*u[:2])] == g for u, g in t.items())
        print(k, "g111 passed")
