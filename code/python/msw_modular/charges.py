"""Homogeneous input operators and lower modular blocks."""

from collections import defaultdict
from functools import cache
from itertools import product
from math import ceil, gcd, isqrt, lcm

from flint import fmpq_poly as QP
from flint import fmpz_poly as P

from common import F, integral, lead, name, sectors, sgn
from direct4 import expansion, folded
from interpolate import low_jet, rat
from jacobi import kernels
from response import coupling, fold
from stream import Dtheta, fast_adjacent
from unequal import eisenstein, lattice11

Q = F


def pair_lattice(k, s, t0, top):
    """General (s,t0) two-charge kernel, numerators over one denominator."""
    h = gcd(s, t0)
    R = s + t0
    K = k * s * t0 * R // (2 * h * h)
    L = k * R
    phase = (-1) ** ((k * s % 2 + k * t0 % 2 + L % 2) // 2)
    n = top + ceil(Q(L, 8)) + 1
    E = P(eisenstein(2, n))
    alt = lattice11.ALTERNATE
    aux = []
    for y in range(2 * K):
        terms = []
        for t in range((-y * pow(s // h, -1, R // h)) % (R // h), L, R // h):
            i = (s * t + h * y) // R % (k * s)
            j = (t0 * t - h * y) // R % (k * t0)
            assert not (t0 * t - h * y) % R
            a, v, d = Dtheta(k * s, i, n, alt)
            b, w, e = Dtheta(k * t0, j, n, alt)
            c, z = lattice11.thN(L, t, n)
            product = v.mul_low(w, n + 1).mul_low(P([int(x) for x in z]), n + 1)
            if product:
                terms.append((a + b + c, product, d * e))
        if terms:
            g = min(p for p, _, _ in terms)
            assert all((p - g).denominator == 1 for p, v, d in terms)
            D = lcm(*(d for p, v, d in terms))
            seq = sum(
                (v.left_shift(int(p - g)) * (D // d) for p, v, d in terms), P([])
            ).truncate(n + 1)
            aux.append((g, seq, D))
        else:
            aux.append(None)
    d0 = lcm(*(v[2] for v in aux if v))
    B = [(v[0], v[1] * (d0 // v[2])) if v else None for v in aux]
    den = 24 * K * K * d0
    out = []
    for x in range(K + 1):
        u = Q(-x * x, 4 * K)
        base = u + ceil(-Q(L, 8) - u)
        degree = top + 1 - int(base.__ceil__())
        seq = P([])
        if B[x]:
            off, g = B[x]
            d = off - base
            assert d.denominator == 1 and d >= 0
            a = P([2 * K * K - 6 * (K - x) ** 2]) - K * E
            if degree > d:
                seq += g.mul_low(a, degree - int(d)).left_shift(int(d))
        profile = defaultdict(lambda: defaultdict(int))
        for sign in (-1, 1):
            m0 = (sign * x - 1) % (2 * K) + 1
            for h in range(1, isqrt(4 * K * n) + 1):
                y = (x + sign * h) % (2 * K)
                if not B[y]:
                    continue
                t, j = B[y]
                pos = Q(h * (2 * m0 + h), 4 * K) + t - base
                assert pos.denominator == 1 and pos >= 0
                c = m0
                for z in range(int(pos), degree, h):
                    profile[y][z] += c
                    c += 2 * K
        for y, terms in profile.items():
            seq += B[y][1].mul_low(
                P([terms.get(j, 0) for j in range(degree)]), degree
            ) * (24 * K)
        out.append((base, seq * (phase * gcd(s, t0) * K)))
    return den * 2, out


def jet(k, r, n):
    data = low_jet(k, r, n)
    return [QP([rat(data[d, j]) for j in range(n + 1)]) for d in sectors(k, r)]


def lift(op):
    d, g = op
    return {x: QP(f) / d for x, f in g.items()}


def tensor(op, vec, m, n):
    out = [QP([]) for _ in range(m)]
    for (d, b), p in op.items():
        if vec[b] and p:
            out[d] += p.mul_low(vec[b], n + 1)
    return out


def compose(A, B, n):
    out = defaultdict(lambda: QP([]))
    for (d, e), g in A.items():
        if not g:
            continue
        for (u, b), h in B.items():
            if u == e and h:
                out[d, b] += g.mul_low(h, n + 1)
    return out


def combine(*ops):
    out = defaultdict(lambda: QP([]))
    for fac, K in ops:
        for ij, g in K.items():
            out[ij] += fac * g
    return {ij: p for ij, p in out.items() if p}


def push(f, t, n):
    if t > n:
        return QP([])
    if t >= 0:
        return f.truncate(n + 1 - t).left_shift(t)
    assert not any(f[j] for j in range(-t))
    return f.right_shift(-t).truncate(n + 1)


def binary(k, s, b, h, n, lat=True):
    """Both orders. Output target by input-sector matrix, normalized grades."""
    r = s + b
    g = gcd(s, b) if lat else 1
    D = k * s * b * r
    top = max(
        2,
        ceil(
            n
            + max(lead(k, r, d) for d in sectors(k, r))
            - lead(k, s, 0)
            - lead(k, b, 0)
        )
        + 1,
    )
    den, G = pair_lattice(k, s, b, top) if lat else kernels(D // 2, top)
    out = defaultdict(lambda: QP([]))
    for d in sectors(k, r):
        for j in range(k * s * b // g):
            gamma = r * j + b * d - D // 2
            x = fold(j, k * b)
            z = fold(-d - j, k * s)
            assert not gamma % g
            off, q = G[fold(gamma // g, D // (g * g))]
            t = integral(lead(k, s, z) + lead(k, b, x) + off - lead(k, r, d))
            if t <= n:
                f = QP(q).mul_low(h[x], n + 1 - t)
                out[d, z] += push(f, t, n) * sgn(gamma) * 2
    return {ij: p / den for ij, p in out.items() if p}


def multi(k, ranks, blocks, n, table):
    """Contract all factors except the first. Last rank must be 1."""
    R = sum(ranks)
    L = k * R
    assert ranks[-1] == 1 and len(blocks) + 1 == len(ranks)
    out = defaultdict(lambda: QP([]))

    @cache
    def coeff(V):
        data = table[V]
        if not data:
            return F(0), QP([])
        b = min(data)
        assert all((v - b).denominator == 1 for v in data)
        return b, QP(
            [rat(data.get(b + j, F(0))) for j in range(int(max(data) - b) + 1)]
        )

    @cache
    def factors(t):
        ans = QP([1])
        for G, j in zip(blocks, t):
            ans = ans.mul_low(G[j], n + 1)
        return ans

    base = {b: [lead(k, b, d) for d in sectors(k, b)] for b in ranks}
    for d in sectors(k, R):
        mu = k * R * (R - 1) // 2 - d
        for t in product(*(range(k * a) for a in ranks[:-1])):
            j = (*t, mu - sum(t))
            v = tuple(R * u - a * mu for a, u in zip(ranks, j))
            z = tuple(fold(u - k * a * (a - 1) // 2, k * a) for u, a in zip(j, ranks))
            sign = sgn((R - 1) * mu + sum((a - 1) * u for a, u in zip(ranks, j)))
            b, p = coeff(folded(ranks, L, v))
            if not p:
                continue
            delta = integral(
                b + sum(base[a][e] for a, e in zip(ranks, z)) - lead(k, R, d)
            )
            if delta <= n:
                h = p.mul_low(factors(z[1:]), n + 1 - delta)
                out[d, z[0]] += push(h, delta, n) * sign
    return dict(out)


def block3(k, n, H1, B2, lib):
    H3 = jet(k, 3, n)
    two = binary(k, 2, 1, H1, n, True)
    q21 = tensor(two, B2, len(H3), n)
    # All units
    full = expansion(k, (1, 1, 1), n, lib)
    three = multi(k, (1, 1, 1), [H1, H1], n, full)
    q111 = tensor(three, H1, len(H3), n)
    return [a - b - c for a, b, c in zip(H3, q21, q111)]


def block2(k, n, H1):
    H2 = jet(k, 2, n)
    Q11 = binary(k, 1, 1, H1, n)
    direct = tensor(Q11, H1, len(H2), n)
    return [a - b / 2 for a, b in zip(H2, direct)]


def same(a, b, n):
    for ij in a.keys() | b.keys():
        assert not (a.get(ij, QP([])) - b.get(ij, QP([]))).truncate(n + 1), ij


def check(k, lib):
    for alt in (True, False):
        lattice11.select_alternate(alt)
        H1 = jet(k, 1, 30)
        B2 = block2(k, 25, H1)
        B3 = block3(k, 25, H1, B2, lib)
        print("base", k, alt, len(B3), [x[0] for x in B3])
        for s in (1, 2, 3):
            same(binary(k, s, 1, H1, 15), lift(coupling(k, s + 1, 15, 2)), 15)
            if s >= 3:
                same(binary(k, s, 1, H1, 15, False), lift(coupling(k, s + 1, 15)), 15)
    return True


def third(k, rn, top, lib, shared, alt=True, verbose=False):
    """Exact linear block multiplying the rank-(r-3) input in the subtraction."""
    from common import polar
    from export import found
    from next_two import assemble
    from reduce_two import span

    assert rn >= 6
    s = rn - 3
    lattice11.select_alternate(alt)
    L = max(j for d, j in polar(k, rn)) + top
    lower = found(k)
    xmin = min(lead(k, s, d) + j for d, j in polar(k, s) if (s, d, j) not in lower)
    ymin = lead(k, 1, 0)
    prefix = ceil(top - xmin - 3 * ymin)
    other = ceil(top - xmin - ymin - lead(k, 2, 0))
    upper = ceil(top - xmin + 1 - lead(k, 3, 0)) + 2
    order = max(L, upper + 2)
    if verbose:
        print("orders", name(k), rn, L, xmin, prefix, other, upper, flush=True)
    H1 = jet(k, 1, order + 3)
    B2 = block2(k, order + 2, H1)
    B3 = block3(k, upper, H1, B2, lib)
    G3 = binary(k, s, 3, B3, L, False)
    # First exterior charge is the varying rank s, other blocks fixed.
    tri = expansion(k, (s, 2, 1), other, lib, verbose)
    T = multi(k, (s, 2, 1), [B2, H1], L, tri)
    quad = expansion(k, (s, 1, 1, 1), prefix, lib, verbose)
    U = multi(k, (s, 1, 1, 1), [H1, H1, H1], L, quad)
    Z = combine((1, G3), (6, T), (4, U))
    del G3, tri, quad, T, U
    L5 = ceil(top - ymin + 1 - lead(k, s + 2, 0))
    Q311 = lift(assemble(k, s, L5, library=shared))
    # Match both lower kernels in these subtractions to the chosen lattice.
    A = binary(k, s, 2, B2, L5, True)
    B = binary(k, s, 2, B2, L5, False)
    Qalt = combine((1, Q311), (1, A), (-1, B))
    K15 = lift(coupling(k, rn, L))
    M0 = lift(span(k, s + 1, L, shared, alt))
    K13 = lift(fast_adjacent(k, s, L))
    N0 = combine((1, Z), (-1, compose(K15, Qalt, L)), (-1, compose(M0, K13, L)))
    return K15, M0, N0


def back(Q, forms):
    from next_two import back as dual

    den = lcm(*(int(v.denom()) for v in Q.values()))
    H = {u: (v * den).numer() for u, v in Q.items()}
    return dual((den, H), forms)


def pack_kernel(file, data):
    from common import write

    out = []
    for idx, q in enumerate(data, 1):
        for (d, z), v in sorted(q.items()):
            c = v.numer()
            den = int(v.denom())
            out.append((idx, d, z, den, " ".join(map(str, c.coeffs()))))
    write(file, "steps d source_d denominator coefficients", out)


def load_kernel(file):
    from common import read

    out = []
    for row in read(file):
        while len(out) < int(row["steps"]):
            out.append({})
        c = P(list(map(int, row["coefficients"].split())))
        out[int(row["steps"]) - 1][int(row["d"]), int(row["source_d"])] = QP(c) / int(
            row["denominator"]
        )
    return out
