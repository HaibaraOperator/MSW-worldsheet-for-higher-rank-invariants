"""Evaluate the complete affine rank-three family to grade 1000, in exact arithmetic."""

import argparse
import csv
import ctypes as ct
import gzip
import io
from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import permutations
from math import ceil, floor, isqrt, lcm
from pathlib import Path
from time import perf_counter

import lattice11 as lat
import rank_three
import reconstruct as rec
import triple
from flint import fmpz_poly as Poly
from readback import low_family

import verify


def scale(v):
    d = lcm(*(x.denominator for x in v))
    return Poly([x.numerator * (d // x.denominator) for x in v]), d


def mul(a, b):
    length = min(len(a), len(b))
    A, x = scale(a[:length])
    B, y = scale(b[:length])
    out = A.mul_low(B, length)
    if x * y == 1:
        return [int(out[i]) for i in range(length)]
    return [Q(int(out[i]), x * y) for i in range(length)]


@cache
def theta(size, res, n):
    """Reduced sum of A-lattice counts in a fixed residue, translated to 0..size-1."""
    if size == 1 or size == 0:
        return Poly([1])
    A = Poly([])
    for j in range(-isqrt(2 * n + res), isqrt(2 * n + res) + 1):
        v, x = divmod(res - j, size - 1)
        start = ((size - 1) * v * v + 2 * v * x + x + j * j - res) // 2
        assert start >= 0
        if start <= n:
            A += theta(size - 1, x, n).left_shift(start)
    return A.truncate(n + 1)


def split(total, size):
    if not size:
        return 0, 0
    p, j = divmod(total, size)
    return j, size * p * p + 2 * p * j + j


def moments(k, a, n):
    """Match either auxiliary convention by grouping translated equal-weight blocks."""
    A = (k + 1) // 2
    B = k // 2 - k % 2
    top = 2 * n + a
    if lat.ALTERNATE:
        A, B = k - 1, 0
    R = isqrt(top) if k % 2 or lat.ALTERNATE else 0
    blocks = defaultdict(lambda: [[0] * (n + 1) for _ in range(k // 2 + 1)])
    for end in range(-R, R + 1):
        bound = isqrt(A * (top - end * end))
        for low in range(-bound, bound + 1):
            high = -a - end - low
            if not B and high:
                continue
            v, e = split(low, A)
            w, f = split(high, B)
            start = (e + f + end * end - a) // 2
            assert start >= 0
            if start > n:
                continue
            val = a + k * end if lat.ALTERNATE else high - low + 2 * end
            for i, arr in enumerate(blocks[v, w]):
                arr[start] += val ** (k - 2 * i)
    ans = [Poly([]) for _ in range(k // 2 + 1)]
    for (v, w), t in blocks.items():
        p = theta(A, v, n).mul_low(theta(B, w, n), n + 1)
        for i, arr in enumerate(t):
            ans[i] += p.mul_low(Poly(arr), n + 1)
    return [[int(p[j]) for j in range(n + 1)] for p in ans]


@cache
def pair(k, r, x, n):
    K = k * r * (r + 1) // 2
    m = n + 4
    start = Q(-x * x, 4 * K)
    start += ceil(-Q(k * (r + 1), 8) - start)
    ans = [Q(0)] * (m + 1)
    for y, offsets in lat._glue(k, r, m).items():
        kernel = lat._kernel(K, x, y, m + 1)
        for offset, series in offsets.items():
            row = [0] * (m + 1)
            for power, v in kernel.items():
                s = power + offset - start
                assert s.denominator == 1 and s >= 0
                if s <= m:
                    row[int(s)] += v
            if any(row):
                p = mul(row, series)
                for j, h in enumerate(p):
                    ans[j] += h
    i = next(j for j, t in enumerate(ans) if t)
    assert i <= 4
    return start + i, [Q(lat.pm(k) * K, 2) * v for v in ans[i : i + n + 1]]


def triangle(k, top, library):
    """Pack all nonconstant terms into exact integer polynomials in q."""
    L = 3 * k
    bound = floor(L * (top + Q(L, 8)))
    width = bound // L + 1

    def orbit(x, z):
        return tuple(sorted([x % L, z % L, (-x - z) % L]))

    orbits = sorted({orbit(x, z) for x in range(L) for z in range(x % 3, L, 3)})
    count = len(orbits)
    index = {v: i for i, v in enumerate(orbits)}
    table = (ct.c_int * (L * L))(
        *[index.get(orbit(x, z), -1) for x in range(L) for z in range(L)]
    )
    offset = (ct.c_int * (count * count))(*([-1] * (count * count)))
    vec = ct.c_int64 * (width * count * count)
    g, h = vec(), vec()
    lib = ct.CDLL(str(library.resolve()))
    f = lib.triangle
    f.argtypes = (
        [ct.c_int] * 4 + [ct.POINTER(ct.c_int)] * 2 + [ct.POINTER(ct.c_int64)] * 2
    )
    f.restype = ct.c_int
    rc = f(k, bound, width, count, table, offset, g, h)
    if rc:
        raise ArithmeticError(f"Grouped triangle kernel returned {rc}")
    constant = defaultdict(lambda: [Q(0)] * 3)
    for x in range(L):
        for z in range(x % 3, L, 3):
            row = constant[orbit(x, z)]
            for i, c in enumerate(triple.double(k, x, -x - z)):
                row[i] -= c / 64
    for i, V in enumerate(orbits):
        for j, U in enumerate(orbits):
            pos = i * count + j
            shift = offset[pos]
            lo, hi = pos * width, (pos + 1) * width
            terms = [Poly(g[lo:hi]), Poly(h[lo:hi]), Poly([])]
            den = 192 * k
            if V == U:
                assert shift in (-1, 0)
                shift = 0
                z = constant[V]
                scale0 = lcm(den, *(t.denominator for t in z))
                for l in range(3):
                    terms[l] = terms[l] * (scale0 // den) + int(scale0 * z[l])
                den = scale0
            if shift >= 0:
                yield V, U, Q(shift, L), terms, den


def lattice_triple(k, top, library):
    L = 3 * k
    n = top + (L + 7) // 8
    E = Poly(triple.eisenstein(2, n))
    EE = E.mul_low(E, n + 1)
    cache_aux = {}
    out = defaultdict(lambda: defaultdict(Q))
    for V, U, s, cols, den in triangle(k, top, library):
        if U not in cache_aux:
            cache_aux[U] = [
                (b, *scale(t)) for b, t in triple.auxiliary(k, U, n).items() if any(t)
            ]
        weight = len(set(permutations(V)))
        column = cols[0] + cols[1].mul_low(E, n + 1) + cols[2].mul_low(EE, n + 1)
        for b, u, v in cache_aux[U]:
            start = b + s
            z = column.mul_low(u, n + 1)
            for j in range(min(n, floor(top - start)) + 1):
                if z[j]:
                    out[V][start + j] += Q(int(z[j]), weight * den * v)
    return {V: {s: t for s, t in row.items() if t} for V, row in out.items()}


def install(library):
    if library:

        @cache
        def evaluate(k, top):
            return lattice_triple(k, top, library)

        triple.triple = evaluate
    rec.fast_products()
    rec.two.hurwitz12 = cache(rec.two.hurwitz12)
    rec.two.hecke24 = cache(rec.two.hecke24)
    lat.mul = triple.mul = rank_three.mul = mul
    lat._pair = pair
    lat._moments = moments


def check(k, library):
    q = 18
    for r in (k, k * 2):
        for a in range(1 + r // 2):
            assert lat._moments(r, a, q) == moments(r, a, q)
    for r in (1, 2):
        for x in range(1 + k * r * (r + 1) // 2):
            assert lat._pair(k, r, x, q) == pair(k, r, x, q)
    if library:
        assert lattice_triple(k, q, library) == triple.triple(k, q)
    assert mul([1, 2, Q(-5, 13)], [Q(1, 3), 4, 0]) == [Q(1, 3), Q(14, 3), 8 - Q(5, 39)]


def run(k, n, library, out):
    tic = perf_counter()
    label = verify.MODELS[k][0]
    root = rec.ROOT.parent / "basis" / label
    if not (root / f"{label}_r3_extended.csv").exists():
        root = rec.ROOT.parents[3] / "data" / label / "modular"
    check(k, library)
    lat.select_alternate(True)
    triple.triple.cache_clear()
    pair.cache_clear()
    check(k, library)
    pair.cache_clear()
    lat.select_alternate(False)
    triple.triple.cache_clear()
    print(
        label,
        "short kernel comparisons passed",
        round(perf_counter() - tic, 1),
        flush=True,
    )
    install(library)
    h = verify.primitive.expand(k, n)
    expr = root / f"modular_form_{label}.csv"
    sol = verify.expressions(expr, k, 2)
    info, dirs = low_family(k, root)
    print(label, "lower ranks ready", round(perf_counter() - tic, 1), flush=True)
    _, c, data = rank_three.affine(k, n, h, sol, info, dirs)
    assert c == verify.expressions(expr, k, 3)
    published = verify.read(root / f"{label}_r3_j100.csv") + verify.read(
        root / f"{label}_r3_extended.csv"
    )
    base = {(int(t["d"]), int(t["j"])): list(t.values()) for t in published}
    rows = []
    for t in data:
        d, j = t[2], t[4]
        if j <= 200:
            assert base.pop((d, j)) == list(map(str, t))
        else:
            rows.append(t)
    assert not base and len(rows) == (n - 200) * (3 * k // 2 + 1)
    target = out / label
    target.mkdir(exist_ok=True, parents=True)
    lat.select_alternate(True)
    triple.triple.cache_clear()
    print(
        label,
        "recomputing with the second auxiliary vector",
        round(perf_counter() - tic, 1),
        flush=True,
    )
    _, alt, trial = rank_three.affine(k, n, h, sol, info, dirs)
    assert alt != c and trial == data
    dest = target / f"{label}_r3_j201_{n}.csv.gz"
    with (
        dest.open("wb") as stream,
        gzip.GzipFile(
            filename="", mode="wb", compresslevel=6, mtime=0, fileobj=stream
        ) as gz,
        io.TextIOWrapper(gz, encoding="ascii", newline="") as file,
    ):
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(list(published[0]))
        writer.writerows(rows)
    with gzip.open(dest, mode="rt", encoding="ascii", newline="") as file:
        reader = csv.reader(file)
        assert next(reader) == list(published[0])
        for expected, actual in zip(rows, reader, strict=True):
            assert list(map(str, expected)) == actual
    print(label, len(rows), "affine rows", round(perf_counter() - tic, 1), flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("k", type=int, choices=[5, 3, 2])
    cli.add_argument(
        "--n", type=int, default=1000, choices=range(201, 1001), metavar="N"
    )
    cli.add_argument("--library", type=Path)
    cli.add_argument("--dest", type=Path, required=True)
    args = cli.parse_args()
    run(args.k, args.n, args.library, args.dest)
