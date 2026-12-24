"""Unit-charge triple anomaly from the A2 lattice, k=2,3,5.

Uses the S3 symmetry of the ordered sum of three primitive factors. See
Alexandrov and Bendriss (2411.17699), (5.99)-(5.100), App. G.2. The arrays
are in physical powers of q. The kernel has no hypersurface data.
"""

from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import permutations, product
from math import floor, isqrt

from geometry import sign
from lattice11 import dtheta
from primitive import eisenstein, mul


def sgn(x):
    return (x > 0) - (x < 0)


def double(k, a, b):
    """Fully coincident C-hat_2 / pi^2, in the basis 1,E2,E2^2."""
    L = 3 * k
    x = Q(a, L) % 1
    y = Q(-b, L) % 1
    x, y = Q(1, 2) - (x or 1), Q(1, 2) - (y or 1)

    def P(t):
        return 7 - 120 * t * t + 240 * t**4

    def R(t):
        return 1 - 12 * t * t

    def S(t):
        return (1 - 4 * t * t) * t

    def T(t):
        return 2 * t + int(t == -Q(1, 2))

    c = (
        k
        * k
        * (
            Q(19, 720) * (P(x) + P(y))
            - Q(1, 9) * R(x) * R(y)
            + Q(4, 3) * (S(x) * T(y) + S(y) * T(x))
        )
    )
    return c, Q(k, 12) * (R(x) + R(y)), -Q(1, 18)


def kernels(k, top):
    """Group terms by physical and auxiliary residue orbits and by power.

    Input V=(X,Z,-X-Z). Set u=Omega13*k, v=Omega23*k and
    U=V-(2u-v,2v-u,-u-v). Store 3k times the power as an integer.
    """
    L = 3 * k
    bound = floor(L * (top + Q(L, 8)))
    W = defaultdict(lambda: defaultdict(lambda: [0, 0, 0]))

    def orbit(x, z):
        return tuple(sorted([x % L, z % L, (-x - z) % L]))

    # For the first generic summand, X and u have opposite signs.
    # Z and v have opposite signs or Z=0. The second summand is a
    # relabelling of the first under interchange of 1 and 3.
    R = isqrt(4 * bound // 3)
    for u, v in product(range(-R, R + 1), repeat=2):
        if u == 0 or v == 0 or u == v:
            continue
        q = u * u - u * v + v * v
        if q >= bound:
            continue
        for a in range(1, (bound - q) // abs(u) + 1):
            x = -sgn(u) * a
            pq = q + abs(u) * a
            for b in range((-sgn(v) * x) % 3, (bound - pq) // abs(v) + 1, 3):
                z = -sgn(v) * b
                g = (x + 2 * z) // 3
                if g:
                    c = x * g * 2 * sgn(u) * sgn(v) * (1 + int(b != 0))
                    V = orbit(x, z)
                    U = orbit(x - 2 * u + v, z - 2 * v + u)
                    W[V, U][pq + abs(v) * b][0] += c
    # Generic factor 2/(4*6); each of the three single coincidences
    # below gives the same result after permutation, with factor 3/(4*6).
    for table in W.values():
        for row in table.values():
            row[0] = Q(row[0], 12)
    for t in range(-isqrt(bound), isqrt(bound) + 1):
        if not t:
            continue
        for h in range((bound - t * t) // abs(t) + 1):
            y = -h * sgn(t)
            d = sgn(y) - sgn(t)
            # Delta12=0, A=Gamma12. The sign polynomials vanish
            # for 3|A|>|y| except for the finite Bernoulli correction.
            cap = max(h // 3, 2 * k)
            for A in range(-cap + (cap - y) % 2, cap + 1, 2):
                x = (y + 3 * A) // 2
                z = y - x
                B = (x + 2 * z) // 3
                c = Q(
                    d * (x * B * (sgn(x) - sgn(A)) + z * (A + B) * (sgn(z) + sgn(A))), 8
                )
                e = 0
                if 1 <= abs(A) <= 2 * k:
                    beta = Q(1, 2) - Q(abs(A), 2 * k)
                    f = Q(-y * d, 24)
                    c += f * Q(k, 4) * (-1 + 12 * beta**2)
                    e = f / 8
                if c or e:
                    row = W[orbit(x, z), orbit(x - t, z - t)][t * t + h * abs(t)]
                    row[0] += c
                    row[1] += e
    # U=V: average over admissible ordered triples. Division by the
    # orbit size is applied to all three contributions at the end.
    for x in range(L):
        for z in range(x % 3, L, 3):
            V = orbit(x, z)
            row = W[V, V][0]
            for i, c in enumerate(double(k, x, -x - z)):
                row[i] -= c / 64
    return W


def unary(L, a, n):
    """Shifted one-dimensional theta times the common i factors of DTheta."""
    v = (L - 2 * a) ** 2
    R = isqrt(v + 8 * L * n)
    seq = [0] * (n + 1)
    for t in range(-R, R + 1):
        if (t - L - 2 * a) % (2 * L) == 0:
            seq[(t * t - v) // (8 * L)] += sign((t + 3 * (L % 2)) // 2)
    return Q(v, 8 * L), seq


def auxiliary(k, U, n):
    """Contract all glue choices for one relative residue U."""
    L = 3 * k
    powers = defaultdict(lambda: [0] * (n + 1))
    for a in range((-U[0]) % 3, L, 3):
        s, t = unary(L, a, n)
        for y in U:
            assert (y + a) % 3 == 0
            b, w = dtheta(k, ((y + a) // 3) % k, n)
            s += b
            t = mul(t, w)
        row = powers[s]
        for j, c in enumerate(t):
            row[j] += c
    return powers


@cache
def triple(k, top):
    """Return g111 indexed by sorted relative residues, through q^top."""
    L = 3 * k
    n = top + (L + 7) // 8
    W = kernels(k, top)
    E = eisenstein(2, n)
    EE = mul(E, E)
    G = defaultdict(lambda: defaultdict(Q))
    aux = {}
    for (V, U), table in W.items():
        if U not in aux:
            aux[U] = auxiliary(k, U, n)
        mult = len(set(permutations(V)))
        for b, t in aux[U].items():
            if not any(t):
                continue
            e1 = mul(E, t)
            e2 = mul(EE, t)
            for p, (c0, c1, c2) in table.items():
                base = b + Q(p, L)
                for j in range(min(n, floor(top - base)) + 1):
                    y = c0 * t[j] + c1 * e1[j] + c2 * e2[j]
                    if y:
                        G[V][base + j] += Q(y, mult)
    return {V: {s: x for s, x in row.items() if x} for V, row in G.items()}


def g111(k, lam, residues, top):
    if (lam - sum(residues)) % k:
        raise ValueError("Incompatible triple")
    V = tuple(sorted((3 * a - lam) % (3 * k) for a in residues))
    row = triple(k, top)[V]
    start = min(row)
    assert all((s - start).denominator == 1 for s in row)
    return start, [row.get(start + j, Q(0)) for j in range(floor(top - start) + 1)]
