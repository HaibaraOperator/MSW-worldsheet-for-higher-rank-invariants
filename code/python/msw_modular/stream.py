"""Bounded memory evaluation of the same triple sums as unequal.py."""

import sys
from collections import defaultdict
from ctypes import CDLL, POINTER, c_int, c_int64
from fractions import Fraction as Q
from functools import cache
from itertools import permutations
from math import ceil, factorial, isqrt, lcm
from pathlib import Path
from time import perf_counter

from flint import fmpz_poly as P
from unequal import double, eisenstein, eta, lattice11, orbit


def min_sq(d, m):
    u, v = divmod(m, d)
    return d * u * u + (2 * u + 1) * v


@cache
def theta_powers(d, n):
    """Theta series of Z^d at fixed sum a, with q^(a/2) removed."""
    if d == 1:
        return (P([1]),)
    v = theta_powers(d - 1, n)
    out = []
    for a in range(d // 2 + 1):
        t = P([])
        b = isqrt(2 * n + a)
        for m in range(-b, b + 1):
            i = (min_sq(d - 1, a - m) + m * m - a) // 2
            if i <= n:
                f = (a - m) % (d - 1)
                t += v[min(f, d - 1 - f)].left_shift(i)
        out.append(t.truncate(n + 1))
    return tuple(out)


@cache
def fast_theta(d, a, n):
    """An exact alternative calculation for the one-exceptional-coordinate t."""
    shift = Q(a * (d - a), 2 * d) - Q(d, 8)
    if a > d // 2:
        _, v, den = fast_theta(d, d - a, n)
        return shift, v * ((-1) ** d), den
    if not a and d % 2:
        return shift, P([]), 1
    block = theta_powers(d - 1, n)
    h = d // 2
    M = []
    b = isqrt(2 * n + a)
    for m in range(-b, b + 1):
        i = (min_sq(d - 1, -a - m) + m * m - a) // 2
        if i <= n:
            f = (-a - m) % (d - 1)
            M.append(
                (a + d * m, block[min(f, d - 1 - f)].left_shift(i).truncate(n + 1))
            )
    scales = [
        Q((-1) ** ((d + 1) // 2), (1 - d) * factorial(j) * factorial(d - 2 * j))
        * Q(-d * (d - 1), 24) ** j
        for j in range(h + 1)
    ]
    den = lcm(*(x.denominator for x in scales))
    E = P(eisenstein(2, n))
    value = P([])
    for j in range(h, -1, -1):
        moment = sum((x ** (d - 2 * j) * g for x, g in M), P([]))
        value = value.mul_low(E, n + 1) + int(den * scales[j]) * moment
    return shift, value.mul_low(P(eta(-3 * d, n)), n + 1), den


@cache
def Dtheta(d, a, n, alt):
    if alt:
        return fast_theta(d, a, n)
    return symmetric_theta(d, a, n)


@cache
def symmetric_theta(d, a, n):
    """Two balanced blocks, and the single -2 coordinate in odd dimension."""
    if d < 4:
        shift, v = lattice11.dtheta(d, a, n)
        den = lcm(*(x.denominator for x in v))
        return shift, P([int(x * den) for x in v]), den
    a %= d
    shift = Q(a * (d - a), 2 * d) - Q(d, 8)
    if 2 * a > d:
        _, v, h = symmetric_theta(d, d - a, n)
        return shift, v * ((-1) ** d), h
    if not a and d % 2:
        return shift, P([]), 1
    pos = (d + 1) // 2
    neg = d // 2 - d % 2
    odd = d % 2
    left = theta_powers(pos, n)
    right = theta_powers(neg, n)
    stop = 2 * n + a
    radius = isqrt(stop) if odd else 0
    # Cache by total charge before taking the d+1 possible powers.
    charges = defaultdict(lambda: P([]))
    for last in range(-radius, radius + 1):
        bound = isqrt(pos * (stop - last * last))
        for x in range(-bound, bound + 1):
            y = -a - last - x
            power = (min_sq(pos, x) + min_sq(neg, y) + last * last - a) // 2
            if power > n:
                continue
            r = x % pos
            t = y % neg
            u = left[min(r, pos - r)]
            v = right[min(t, neg - t)]
            charges[y - x + 2 * last] += u.mul_low(v, n + 1 - power).left_shift(power)
    phase = (-1) ** ((d + 1) // 2)
    product = (-1) ** neg * (-2) ** odd
    correction = Q(-d - 3 * odd, 24)
    scales = [
        phase * correction**j / (product * factorial(j) * factorial(d - 2 * j))
        for j in range(d // 2 + 1)
    ]
    den = lcm(*(w.denominator for w in scales))
    E = P(eisenstein(2, n))
    w = P([])
    for j in range(d // 2, -1, -1):
        term = sum((f * (x ** (d - 2 * j)) for x, f in charges.items()), P([]))
        w = w.mul_low(E, n + 1) + int(scales[j] * den) * term
    return shift, w.mul_low(P(eta(-3 * d, n)), n + 1), den


def auxiliary(k, s, U, n):
    z, x, w = U
    r = s + 2
    alt = lattice11.ALTERNATE
    L = k * r
    terms = []
    for a in range((-x) % r, L, r):
        p, t = lattice11.thN(L, a, n)
        y = P([int(i) for i in t])
        scale = 1
        for b, u in ((1, x), (1, w), (s, z)):
            assert not (u + b * a) % r
            off, v, den = Dtheta(k * b, ((u + b * a) // r) % (k * b), n, alt)
            scale *= den
            p += off
            y = y.mul_low(v, n + 1)
        if y:
            terms.append((p, y, scale))
    if not terms:
        return None
    base = min(p for p, t, d in terms)
    den = lcm(*(d for p, t, d in terms))
    assert all((p - base).denominator == 1 for p, t, d in terms)
    y = sum(((den // d) * t.left_shift(int(p - base)) for p, t, d in terms), P([]))
    return base, y.truncate(n + 1), den


def band_table(path, k, s, top, VS):
    assert 3 <= s <= 8 and k in (2, 3, 5) and 0 <= top <= 320
    fn = CDLL(str(Path(path).resolve())).bands
    fn.argtypes = [c_int] * 5 + [POINTER(c_int)] * 2 + [POINTER(c_int64)] * 3
    fn.restype = c_int
    f = orbit(s, k * (s + 2))
    M = k * s * (s + 1)
    L = k * (s + 2)
    N = L * s
    n = top + L // 8 + 1
    J = {u: j for j, u in enumerate(VS)}
    index = (c_int * (L * N))(*(J.get(f(x, z), -1) for z in range(N) for x in range(L)))
    m = len(VS)
    E = P(eisenstein(2, n))

    def one(V):
        z, x, _ = V
        offset = (c_int * m)(*([-1] * m))
        size = n * m
        g = (c_int64 * size)()
        b = (c_int64 * size)()
        e = (c_int64 * size)()
        result = fn(k, s, top, x, z, index, offset, g, b, e)
        if result:
            raise ArithmeticError((result, k, s, top, x, z))
        for j, w in enumerate(offset):
            if w < 0:
                continue
            t = j * n
            v = P(g[t : t + n]) * (24 * M) + P(b[t : t + n])
            ev = P(e[t : t + n])
            if ev:
                v += ev.mul_low(E, n) * M
            if v:
                yield j, Q(w, N), v, 24 * 24 * M

    return one


def block_double(k, s, V):
    lift = (V[0], V[1], -V[0] - V[1])
    cc = [Q(0)] * 3
    for perm in permutations(range(3)):
        for vals in double(
            k, tuple((s, 1, 1)[i] for i in perm), tuple(lift[i] for i in perm)
        ):
            for j, x in enumerate(vals):
                cc[j] -= x / (6 * 64)
    return cc


def streamed(k, s, top, path, verbose=False):
    L = k * (s + 2)
    r = s + 2
    N = L * s
    n = top + ceil(Q(L, 8))
    tic = perf_counter()
    f = orbit(s, L)
    VS = sorted({f(x, z) for x in range(L) for z in range((s * x) % r, N, r)})
    A = [auxiliary(k, s, V, n) for V in VS]
    if verbose:
        print("aux", k, r, top, len(VS), round(perf_counter() - tic, 1), flush=True)
    scale = lcm(*(t[2] for t in A if t is not None))
    B = [(a[0], (scale // a[2]) * a[1]) if a is not None else None for a in A]
    del A
    E = P(eisenstein(2, n))
    EE = E.mul_low(E, n + 1)
    total = {}
    den0 = 24 * 24 * k * s * (s + 1)
    table = band_table(path, k, s, top, VS)
    phase = -1 if k % 2 and not s % 2 else 1
    for i, V in enumerate(VS):
        if verbose and i % 100 == 0:
            print(
                "triple", k, r, i, len(VS), round(perf_counter() - tic, 1), flush=True
            )
        z, x, _w = V
        y0 = -Q(s * x * x + z * z + s * (x + z) ** 2, 2 * k * s * r * r)
        base = y0 + ceil(-Q(L, 8) - y0)
        lim = top + 1 - ceil(base)
        ans = P([])
        for j, offset, g, den in table(V):
            if not B[j]:
                continue
            bg, h = B[j]
            shift = bg + offset - base
            assert shift.denominator == 1 and shift >= 0 and den == den0
            if shift < lim:
                ans += g.mul_low(h, lim - int(shift)).left_shift(int(shift))
        p, q, t = block_double(k, s, V)
        den = lcm(den0, p.denominator, q.denominator, t.denominator)
        ans *= den // den0
        if B[i]:
            bg, h = B[i]
            shift = bg - base
            assert shift.denominator == 1 and shift >= 0
            if shift < lim:
                ans += (
                    (P([int(den * p)]) + int(den * q) * E + int(den * t) * EE)
                    .mul_low(h, lim - int(shift))
                    .left_shift(int(shift))
                )
        total[V] = {
            base + j: Q(phase * int(u), den * scale)
            for j, u in enumerate(ans.coeffs())
            if u
        }
    if verbose:
        print("end", k, r, round(perf_counter() - tic, 1), flush=True)
    return total


def pair_fast(k, s, top):
    """Coprime (s,1) two-charge kernel, numerators over one denominator."""
    K = k * s * (s + 1) // 2
    L = k * (s + 1)
    n = top + ceil(Q(L, 8)) + 1
    E = P(eisenstein(2, n))
    alt = lattice11.ALTERNATE
    aux = []
    for y in range(2 * K):
        terms = []
        for t in range(y % (s + 1), L, s + 1):
            i = (s * t + y) // (s + 1) % (k * s)
            j = (t - y) // (s + 1) % k
            a, v, d = Dtheta(k * s, i, n, alt)
            b, w, e = Dtheta(k, j, n, alt)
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
        out.append((base, seq * ((-1) ** k * K)))
    return den * 2, out


def fast_adjacent(k, s, top):
    from common import integral, lead, sectors, sgn
    from interpolate import low_jet
    from response import fold

    r = s + 1
    shift = lead(k, 1, 0) + lead(k, s, 0) - max(lead(k, r, d) for d in sectors(k, r))
    m = k * s * r // 2
    den, G = pair_fast(k, s, ceil(top - shift) + 1)
    h = low_jet(k, 1, top + 1)
    H = [P([integral(h[d, j]) for j in range(top + 2)]) for d in sectors(k, 1)]
    out = defaultdict(lambda: P([]))
    for d in sectors(k, r):
        for j in range(k * s):
            gamma = r * j + d - m
            a = fold(j, k)
            z = fold(k * s - d - j, k * s)
            base, g = G[fold(gamma, 2 * m)]
            off = integral(lead(k, 1, a) + lead(k, s, z) + base - lead(k, r, d))
            if off > top:
                continue
            assert off >= -1
            v = g.mul_low(H[a], top + 1 - off) * (2 * sgn(gamma))
            if off < 0:
                assert not v[0]
                v = v.right_shift(-off)
            else:
                v = v.left_shift(off)
            out[d, z] += v
    return den, out


if __name__ == "__main__":
    from unequal import triple_h

    lattice11.select_alternate(False)
    for d in range(2, 21):
        for a in range(d):
            p, t, den = symmetric_theta(d, a, 7)
            b, v = lattice11.dtheta(d, a, 7)
            assert b == p and all(x * den == int(t[j]) for j, x in enumerate(v))
    print("Balanced DTheta checked", flush=True)
    lattice11.select_alternate(True)
    for d in range(2, 21):
        for a in range(d):
            p, t, den = fast_theta(d, a, 7)
            b, v = lattice11.dtheta(d, a, 7)
            assert b == p and all(x * den == int(t[j]) for j, x in enumerate(v))
    print("DTheta checked", flush=True)
    for k, s, n in [(2, 3, 8), (2, 4, 9), (3, 5, 4), (3, 6, 3), (5, 3, 6)]:
        a = streamed(k, s, n, sys.argv[1])
        b = triple_h(k, s, n)
        assert a == b, (k, s, next((u, a[u], b[u]) for u in a if a[u] != b[u]))
        print(k, s, len(a), "passed", flush=True)
    from response import coupling

    for k, s, n in [(2, 1, 7), (3, 3, 10), (5, 3, 8), (2, 4, 12)]:
        d, a = fast_adjacent(k, s, n)
        e, b = coupling(k, s + 1, n, 2)
        for j in a.keys() | b.keys():
            assert ((e * a.get(j, P([])) - d * b.get(j, P([]))).truncate(n + 1)) == 0
    print("two-charge products passed")
