"""Finite Taylor weights for a consecutive contraction of the ordered lattice."""

from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import pairwise, permutations
from math import factorial, lcm, prod

from fourblock import lifts, prefactor, series


@cache
def templates(k, r, mask):
    """External cuts marked in mask have nonzero differences.
    A consecutive part may be contracted if all its internal differences vanish.
    """
    n = len(r)
    rules = []
    for m in range(1 << (n - 1)):
        if m & mask != mask:
            continue
        ends = (0, *(j for j in range(1, n) if m >> (j - 1) & 1), n)
        blocks = tuple(r[a:b] for a, b in pairwise(ends))
        common = tuple(prefactor(k, t) for t in blocks)
        p = prod(c for c, _ in common)
        e = sum(i for _, i in common)
        nz = tuple(i for i, j in enumerate(ends[1:-1]) if mask >> (j - 1) & 1)
        rules.append((ends, blocks, p, e, n - len(blocks), nz))
    return rules


def rules(k, r, V, mask):
    R = sum(r)
    for ends, blocks, p, e, loss, nz in templates(k, r, mask):
        U = tuple(sum(V[a:b]) for a, b in pairwise(ends))
        for axes in lifts(blocks, U, k * R):
            active = tuple(axes[j] for j in nz)
            infinite = tuple(v for i, v in enumerate(axes) if i not in nz)
            yield active, infinite, p, e, loss


@cache
def zero(R, axes, n):
    # Terms w^i t^j in the geometric-series factors, delta terms included.
    if not axes:
        return {(0, 0): Q(1)}
    x, z = axes[:-1], axes[-1]
    a = zero(R, x, n)
    out = defaultdict(Q)
    B = series(R, 0, *z, 2 * n - 3)
    for (i, j), v in a.items():
        for u, w in B:
            if v and w and u + i <= 2 * n - 2 - len(axes):
                out[i + u, j] += v * w
        if not z[0]:
            out[i, j + 1] += v
    return out


@cache
def weights(n, R, active, z, p, m, loss, power):
    # x=combined exponent times R on the nonzero external cuts.
    # Indexed by (t power in the active product, E2 power, x power).
    y = defaultdict(Q)
    for (j, h), v in zero(R, z, n).items():
        need = power + loss - j
        if need < 0 or not v:
            continue
        for a in range(h % 2, active + 1, 2):
            for e in range(1 + need // 2 if m else 1):
                b = need - 2 * e
                if not active and b:
                    continue
                y[a, e, b] += (
                    p
                    * v
                    * Q(m, 12) ** e
                    / Q((a + h + 1) * factorial(e) * factorial(b) * R**b)
                )
    return tuple((a, e, b, u) for (a, e, b), u in y.items() if u)


@cache
def zdenom(R, z, n):
    if not z:
        return {0: 1}
    out = defaultdict(lambda: 1)
    for j, v in zdenom(R, z[:-1], n).items():
        w, t = z[-1]
        d = defaultdict(lambda: 1)
        for b in range(min(2 * n + 1, w)):
            for a, y in series(R, 0, b, w, t, 2 * n - 3):
                d[a] = lcm(d[a], y.denominator)
        for i, u in d.items():
            if i + j <= 2 * n - 2 - len(z):
                out[i + j] = lcm(out[i + j], u * v)
    return out


def scale(k, r, power=None, active_only=True):
    R = sum(r)
    n = len(r)
    if power is None:
        power = n - 1
    den = 1
    for pm in sorted(set(permutations(r))):
        for mask in range(int(active_only), 1 << (n - 1)):
            for a, z, p, m, loss in rules(k, pm, (0,) * n, mask):
                for j, v in zdenom(R, tuple(q[1:] for q in z), n).items():
                    need = power + loss - j
                    for e in range(1 + need // 2 if m else int(need >= 0)):
                        b = need - 2 * e
                        den = lcm(
                            den,
                            (
                                p
                                * Q(m, 12) ** e
                                / Q(v * factorial(e) * factorial(b) * R**b)
                            ).denominator,
                        )
    return den * lcm(*range(1, n + 1, 2))


def shape(k, r, V, power=None):
    n = len(r)
    R = sum(r)
    if power is None:
        power = n - 1
    v = (*V[:-1], -sum(V[:-1]))
    base = defaultdict(Q)
    cats = []
    for perm in permutations(range(n)):
        rho = tuple(r[i] for i in perm)
        vals = tuple(v[i] for i in perm)
        groups = []
        for mask in range(1 << (n - 1)):
            out = []
            for a, z, p, m, loss in rules(k, rho, vals, mask):
                w = weights(n, R, len(a), z, p, m, loss, power)
                if mask:
                    if w:
                        out.append((a, w))
                else:
                    for h, e, b, u in w:
                        assert h == b == 0
                        base[e] += u
            groups.append(out)
        cats.append((perm, groups))
    return base, cats
