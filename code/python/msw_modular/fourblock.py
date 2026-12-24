"""Consecutive contractions and Laurent coefficients of the refined lattice sum."""

from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import accumulate, pairwise, permutations, product
from math import comb, factorial, gcd, isqrt, lcm, prod

from unequal import sg


@cache
def bern(n):
    if not n:
        return Q(1)
    return -sum(comb(n + 1, j) * bern(j) for j in range(n)) / (n + 1)


def B(n, t):
    return sum(comb(n, j) * bern(j) * t ** (n - j) for j in range(n + 1))


@cache
def folded(r, L, U):
    groups = set(r)

    def via(e):
        return tuple(
            t
            for s in sorted(groups, reverse=True)
            for t in sorted(e * u % (L * s) for u, a in zip(U, r) if a == s)
        )

    return min(via(1), via(-1))


def states(k, r):
    # gcd==1, last rank 1
    R = sum(r)
    L = R * k
    assert r == tuple(sorted(r, reverse=True)) and r[-1] == 1
    ans = set()
    for t in range(R):
        for v in product(*(range(k * a) for a in r[:-1])):
            u = tuple(R * i - t * a for a, i in zip(r, v))
            ans.add(folded(r, L, u + (-sum(u),)))
    return sorted(ans)


@cache
def prefactor(k, block):
    n = len(block)
    S = sum(block)
    v = Q(gcd(*block), S) * Q(2, k) ** (n - 1)
    for s in list(accumulate(block))[:-1]:
        v /= s * (S - s)
    return v, -k * (S**3 - sum(t**3 for t in block)) // 6


def lifts(r, V, L):
    len(r)
    g = [gcd(*b) for b in r]
    t = [sum(b) for b in r]
    h = list(accumulate(V))[:-1]
    stride = [lcm(x, y) for x, y in pairwise(g)]
    for z in product(*(range(x) for x in stride)):
        if all(not (a - b) % c for a, b, c in zip((0, *z), (*z, 0), g)):
            yield [
                ((v + L * a) % (u * L), u * L, t[i] + t[i + 1])
                for i, (v, a, u) in enumerate(zip(h, z, stride))
            ]


@cache
def series(R, delta, base, stride, j, maxpow):
    # Gamma=X, delta sign tau, sum over negative Gamma when delta=0
    if delta:
        val = Q(base * j, R)
        return tuple(
            (i, (sg(base) - delta) * val**i / factorial(i)) for i in range(maxpow + 1)
        )
    gap = Q(stride * j, R)
    x = Q(base % stride, stride)
    t = x if x else Q(1)
    return tuple(
        (i, -2 * gap**i * B(i + 1, t) / factorial(i + 1) + int(not x and not i))
        for i in range(-1, maxpow + 1)
    )


def lat(k, r, V, limit):
    n = len(r)
    R = sum(r)
    L = R * k
    s = lcm(*r)
    N = 2 * s * L
    hmax = int(N * limit)
    res = defaultdict(Q)
    vl = (*V[:-1], -sum(V[:-1]))
    imax = n - 1
    ords = []
    for pm in permutations(range(n)):
        rho = tuple(r[i] for i in pm)
        g = tuple(vl[i] for i in pm)
        for mask in range(1 << imax):
            bounds = [0] + [j for j in range(1, n) if mask >> (j - 1) & 1] + [n]
            blocks = tuple(rho[a:b] for a, b in pairwise(bounds))
            vi = tuple(sum(g[a:b]) for a, b in pairwise(bounds))
            cc = tuple(prefactor(k, b) for b in blocks)
            fac = prod(t[0] for t in cc)
            exp = sum(t[1] for t in cc)
            shifts = list(lifts(blocks, vi, L))
            ords.append((pm, rho, bounds, fac, exp, shifts))
    # difference to last unit, via weighted pair squares
    mx = [isqrt(hmax * a // s) for a in r[:-1]]
    for D in product(*(range(-b, b + 1) for b in mx)):
        d = D + (0,)
        z = sum(d)
        h0 = R * sum((s // a) * b * b for a, b in zip(r, d)) - s * z * z
        if h0 > hmax:
            continue
        U = folded(r, L, tuple(t - R * c + a * z for a, c, t in zip(r, d, vl)))
        ratios = tuple(c * (s // a) for c, a in zip(d, r))
        for pm, rho, bounds, fac, exp, shifts in ords:
            tau = tuple(ratios[i] - ratios[j] for i, j in pairwise(pm))
            if any(t and i + 1 not in bounds for i, t in enumerate(tau)):
                continue
            m = len(bounds) - 1
            for sh in shifts:
                axes = []
                for i, (a, b, j) in zip(bounds[1:-1], sh):
                    t = tau[i - 1]
                    if not t:
                        axes.append([(0, series(R, 0, a, b, j, 2 * imax - 1), a == 0)])
                        continue
                    delta = sg(t)
                    axes.append(
                        [
                            (
                                2 * abs(t) * u,
                                series(R, delta, -delta * u, b, j, 2 * imax - 1),
                                u == 0,
                            )
                            for u in range(
                                (-delta * a) % b, (hmax - h0) // abs(2 * t) + 1, b
                            )
                        ]
                    )
                for choices in product(*axes):
                    power = h0 + sum(v[0] for v in choices)
                    if power > hmax:
                        continue
                    for J in range(1 << (m - 1)):
                        if J.bit_count() % 2 or any(
                            not t[2] and (J >> i) & 1 for i, t in enumerate(choices)
                        ):
                            continue
                        f = fac / Q(J.bit_count() + 1)
                        vals = {m - n: f}
                        for i, (_, y, _) in enumerate(choices):
                            if (J >> i) & 1:
                                continue
                            b = defaultdict(Q)
                            for j, u in vals.items():
                                for a, v in y:
                                    if a + j <= imax + m - 2 - i and v:
                                        b[j + a] += u * v
                            vals = b
                        for j, u in vals.items():
                            if not u:
                                continue
                            for e in range((imax - j) // 2 + 1 if exp else 1):
                                res[U, power, j + 2 * e, e] += (
                                    u * Q(exp, 12) ** e / factorial(e)
                                )
    return {a: v / (factorial(n) * 4 ** (n - 1)) for a, v in res.items() if v}
