"""Exact finite Taylor expansion of ordered lattice sums. See BLOCKS.md."""

from collections import defaultdict
from ctypes import CDLL, POINTER, Structure, c_int, c_int64, c_void_p
from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import factorial, isqrt, lcm
from pathlib import Path
from time import perf_counter

from flint import fmpz_poly as P
from fourblock import folded, lat, states
from traces import scale, shape
from unequal import eisenstein, lattice11

from stream import Dtheta


class Frame(Structure):
    _fields_ = [("perm", c_int * 4), ("start", c_int * 9)]


class Rule(Structure):
    _fields_ = [
        ("pos", c_int * 3),
        ("gap", c_int * 3),
        ("shift", c_int * 3),
        ("count", c_int),
        ("coef", c_int64 * 144),
    ]


class Diff(Structure):
    _fields_ = [("d", c_int * 4), ("energy", c_int)]


@cache
def cfunc(lib):
    f = CDLL(str(Path(lib).resolve())).blocks722
    f.argtypes = (
        [c_int] * 11
        + [POINTER(c_int)] * 3
        + [POINTER(Frame), POINTER(Rule), POINTER(Diff), POINTER(c_int), c_void_p]
    )
    f.restype = c_int
    return f


def gauge322(k, V):
    L = 7 * k
    assert sum(V) % L == 0
    w = sum(V) // L
    return (V[0] - 3 * L * w, V[1] + 2 * L * w, V[2])


def setup322(k, limit):
    r = (3, 2, 2)
    L = 7 * k
    # A charge-t representative is specified by i1 mod 3k, i2 mod
    # 2k and i3 mod 2k with i3 == t-i1-i2 mod k.
    keys = []
    for t in range(7):
        for i in range(3 * k):
            for j in range(2 * k):
                for z in range(2):
                    h = (t - i - j) % k + z * k
                    keys.append(
                        folded(r, L, (7 * i - 3 * t, 7 * j - 2 * t, 7 * h - 2 * t))
                    )
    V = sorted(set(keys))
    index = {v: a for a, v in enumerate(V)}
    table = (c_int * len(keys))(*(index[u] for u in keys))
    # Gauge d1=d2 fixes the common translation because 3-2=1.
    H = int(84 * k * limit)
    mx = isqrt(15 * H // 21)
    my = isqrt(11 * H // 21)
    D = []
    for x in range(-mx, mx + 1):
        for y in range(-my, my + 1):
            h = 11 * x * x - 24 * x * y + 15 * y * y
            if 0 < h <= H:
                D.append(((x, x, y), h))
    delta = (Diff * len(D))()
    for i, (d, h) in enumerate(D):
        delta[i].d = d
        delta[i].energy = h
    return V, table, delta


def gauge332(k, V):
    L = 8 * k
    assert sum(V) % L == 0
    w = sum(V) // L
    return (V[0] - 3 * L * w, V[1], V[2] + 2 * L * w)


def setup332(k, limit):
    r = (3, 3, 2)
    L = 8 * k
    keys = []
    for t in range(8):
        for i in range(3 * k):
            for j in range(3 * k):
                for z in range(2):
                    h = (t - i - j) % k + z * k
                    keys.append(
                        folded(r, L, (8 * i - 3 * t, 8 * j - 3 * t, 8 * h - 2 * t))
                    )
    V = sorted(set(keys))
    index = {v: a for a, v in enumerate(V)}
    table = (c_int * len(keys))(*(index[u] for u in keys))
    H = int(96 * k * limit)
    mx = isqrt(10 * H // 16)
    my = isqrt(H)
    D = []
    for x in range(-mx, mx + 1):
        for y in range(-my, my + 1):
            h = 16 * x * x - 24 * x * y + 10 * y * y
            if 0 < h <= H:
                D.append(((x, y, x), h))
    delta = (Diff * len(D))()
    for i, (d, h) in enumerate(D):
        delta[i].d = d
        delta[i].energy = h
    return V, table, delta


def setup(k, r, limit):
    if r == (3, 3, 2):
        return setup332(k, limit)
    if r == (3, 2, 2):
        return setup322(k, limit)
    n = len(r)
    s = lcm(*r)
    R = sum(r)
    L = k * R
    N = 2 * s * L
    H = int(N * limit)
    assert n <= 4 and r[-1] == 1
    V = states(k, r)
    index = {v: i for i, v in enumerate(V)}
    table = []
    for t in range(R):
        for z in product(*(range(k * a) for a in r[:-1])):
            v = tuple(R * i - t * a for a, i in zip(r, z))
            table.append(index[folded(r, L, (*v, -sum(v)))])
    # Enumerate the ellipsoid by exact intervals in the long axis.
    # A x^2 - 2 B x + C <= H. The origin is the all-zero base.
    mx = [isqrt(H * a // s) for a in r[1:-1]]
    A = R * (s // r[0]) - s
    coarse = []
    count = 0
    for d in product(*(range(-b, b + 1) for b in mx)):
        B = s * sum(d)
        C = R * sum(x * x * (s // a) for x, a in zip(d, r[1:])) - s * sum(d) ** 2
        h = B * B + A * (H - C)
        if h < 0:
            continue
        b = isqrt(h)
        lo = -((b - B) // A)
        hi = (B + b) // A
        if hi >= lo:
            coarse.append((d, B, C, lo, hi))
            count += hi - lo + 1
    delta = (Diff * (count - 1))()
    i = 0
    for d, B, C, lo, hi in coarse:
        for j in range(lo, hi + 1):
            z = (A * j - 2 * B) * j + C
            if z:
                delta[i].d = (j, *d)
                delta[i].energy = z
                i += 1
    assert i == count - 1
    return V, (c_int * len(table))(*table), delta


def pack(k, r, V, power, den):
    base, items = shape(
        k,
        r,
        gauge322(k, V) if r == (3, 2, 2) else gauge332(k, V) if r == (3, 3, 2) else V,
        power,
    )
    # For the leading coefficient the reversed ordering has identical weight.
    # At lower powers keep both orientations to test cancellation directly.
    double = power == len(r) - 1
    if double:
        items = [(pm, g) for pm, g in items if pm[0] < pm[-1]]
    frames = (Frame * len(items))()
    height = sum(len(g) for pm, y in items for g in y)
    rules = (Rule * height)()
    cursor = 0
    for i, (pm, groups) in enumerate(items):
        frames[i].perm = pm
        for mask, g in enumerate(groups):
            frames[i].start[mask] = cursor
            for axes, w in g:
                x = rules[cursor]
                x.pos, x.gap, x.shift = map(tuple, zip(*axes))
                for j, e, b, v in w:
                    h = (2 if double else 1) * den * v
                    assert h.denominator == 1 and -(2**81) < h < 2**81
                    assert 0 <= j < 4 and 0 <= e < 3 and 0 <= b < 6
                    if len(axes) == 3:
                        assert abs(h) < 2**43
                    slot = 2 * (j * 18 + e * 6 + b)
                    x.coef[slot] = int(h) % 2**64
                    x.coef[slot + 1] = int(h) >> 64
                    x.count = max(e, x.count)
                cursor += 1
        frames[i].start[len(groups)] = cursor
    return base, frames, rules


def raw(k, r, limit, lib, power=None):
    n = len(r)
    s = lcm(*r)
    R = sum(r)
    N = 2 * s * k * R
    H = int(N * limit)
    if power is None:
        power = n - 1
    den = scale(k, r, power)
    V, lookup, delta = setup(k, r, limit)
    m = len(V)
    f = cfunc(lib)
    size = H // N + 1
    params = (k, s, R, H, power)

    def one(v):
        base, frames, rules = pack(k, r, v, power, den)
        num = 3 * m * size
        out = (c_int64 * (2 * num))()
        mod = (c_int * m)(*([-1] * m))
        ret = f(
            n,
            *params,
            len(frames),
            len(delta),
            len(rules),
            len(lookup),
            m,
            (c_int * n)(*r),
            (c_int * n)(*v),
            lookup,
            frames,
            rules,
            delta,
            mod,
            out,
        )
        if ret:
            raise ArithmeticError((k, r, v, ret))
        for j, y in enumerate(mod):
            if y < 0:
                continue
            vals = []
            for e in range(3):
                h = (3 * j + e) * 2 * size
                a = out[h : h + 2 * size]
                vals.append(
                    P(
                        [
                            (a[i] % (1 << 64)) + (a[i + 1] << 64)
                            for i in range(0, len(a), 2)
                        ]
                    )
                )
            if any(vals):
                yield V[j], y, vals, den
        if base:
            z = lcm(*(u.denominator for u in base.values()))
            yield v, 0, [P([int(z * base.get(e, 0))]) for e in range(n)], z

    return V, one


def check(k, r, limit, lib, nb=3):
    n = len(r)
    N = 2 * lcm(*r) * sum(r) * k
    val = {}
    for power in reversed(range(1 - n, n)):
        V, one = raw(k, r, limit, lib, power)
        for v in sorted(set(V[:1] + V[1 :: max(1, len(V) // nb)])):
            data = defaultdict(Q)
            for u, c, seq, den in one(v):
                for e, t in enumerate(seq):
                    for i, x in enumerate(t.coeffs()):
                        if x:
                            data[u, c + i * N, power, e] += Q(
                                int(x), den * factorial(n) * 4 ** (n - 1)
                            )
            data = {j: x for j, x in data.items() if x}
            if v not in val:
                val[v] = lat(k, r, v, limit)
            ref = {j: x for j, x in val[v].items() if j[2] == power}
            assert data == ref, (
                k,
                r,
                power,
                v,
                list(data.items())[:3],
                list(ref.items())[:3],
            )
            assert power == n - 1 or not data, (k, r, power, v, list(data.items())[:3])
    print(k, r, len(val), "passed", flush=True)


if __name__ == "__main__":
    import sys

    for r in [(3, 1), (1, 1, 1), (2, 1, 1), (3, 2, 1), (3, 1, 1, 1)]:
        check(2, r, Q(4, 5), sys.argv[1])


def glue(k, r, U, n):
    R = sum(r)
    L = k * R
    ans = []
    for t in range(
        ((-U[0]) * 3 if r == (3, 3, 2) else (-U[-1]) * pow(r[-1], -1, R)) % R, L, R
    ):
        power, w = lattice11.thN(L, t, n)
        g = P([int(j) for j in w])
        D = 1
        for u, a in zip(U, r):
            assert not (u + t * a) % R
            b, v, e = Dtheta(
                k * a, ((u + t * a) // R) % (k * a), n, lattice11.ALTERNATE
            )
            power += b
            D *= e
            g = g.mul_low(v, n + 1)
        if g:
            ans.append((power, g, D))
    if not ans:
        return None
    d = lcm(*(z[2] for z in ans))
    b = min(x for x, _, _ in ans)
    g = P([])
    for x, y, den in ans:
        q = x - b
        assert q.denominator == 1
        g += y.left_shift(int(q)) * (d // den)
    return b, g.truncate(n + 1), d


def expansion(k, r, top, lib, progress=False):
    t0 = perf_counter()
    n = len(r)
    R = sum(r)
    s = lcm(*r)
    L = k * R
    N = 2 * s * L
    phase = 1j ** ((L % 2) + sum(x * k % 2 for x in r))
    assert not phase.imag
    den = int(phase.real) * factorial(n) * 4 ** (n - 1)
    V, one = raw(k, r, Q(top) + Q(L, 8), lib)
    order = top + (L + 7) // 8
    E = P(eisenstein(2, order))
    H = [P([1])]
    for _ in range(1, n):
        H.append(H[-1].mul_low(E, order + 1))
    aux = {u: glue(k, r, u, order) for u in V}
    scale = lcm(*(a[2] for a in aux.values() if a))
    for v, item in aux.items():
        if item:
            b, f, d = item
            aux[v] = b, (scale // d) * f
    res = {}
    for j, v in enumerate(V):
        if progress and not j % 25:
            print("block", k, r, j, len(V), round(perf_counter() - t0, 1), flush=True)
        y = (
            gauge322(k, v)
            if r == (3, 2, 2)
            else gauge332(k, v)
            if r == (3, 3, 2)
            else (*v[:-1], -sum(v[:-1]))
        )
        o = -Q(sum(a * a * (s // b) for a, b in zip(y, r)), N * R)
        start = o + int((-Q(L, 8) - o).__ceil__())
        m = top + 1 - int(start.__ceil__())
        g = P([])
        u = 1
        for q, p, t, z in one(v):
            if not aux[q]:
                continue
            power, a = aux[q]
            shift = power + Q(p, N) - start
            assert shift.denominator == 1 and shift >= 0, (k, r, v, q, p, start, shift)
            off = int(shift)
            if off >= m:
                continue
            w = sum((b.mul_low(h, m - off) for b, h in zip(t, H) if b), P([]))
            if not w:
                continue
            new = lcm(u, z)
            g *= new // u
            g += a.mul_low(w, m - off).left_shift(off) * (new // z)
            u = new
        res[v] = {
            start + i: Q(int(a), den * scale * u) for i, a in enumerate(g.coeffs()) if a
        }
    if progress:
        print("block time", k, r, len(res), round(perf_counter() - t0, 1), flush=True)
    return res
