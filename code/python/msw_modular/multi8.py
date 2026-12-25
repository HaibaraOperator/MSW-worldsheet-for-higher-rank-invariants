"""Contract all fixed factors against an ordered lattice sum."""

from collections import defaultdict
from functools import cache
from itertools import product

from charges import push
from common import F, integral, lead, sectors, sgn
from flint import fmpq_poly as QP
from fourblock import folded
from interpolate import rat
from response import fold


def multi(k, ranks, blocks, n, table):
    """Contract all factors except the first. Also allow last rank 2 for (3,2,2)."""
    R = sum(ranks)
    L = k * R
    assert (ranks[-1] == 1 or ranks in [(3, 2, 2), (3, 3, 2), (4, 2, 2)]) and len(
        blocks
    ) + 1 == len(ranks)
    c = 2 if ranks == (4, 2, 2) else 1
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
        for t in product(
            *(
                range(k * a * (ranks[-1] // c if i == 0 else 1))
                for i, a in enumerate(ranks[:-1])
            )
        ):
            j = (*t, mu - sum(t))
            v = tuple(R * u - a * mu for a, u in zip(ranks, j))
            z = tuple(fold(u - k * a * (a - 1) // 2, k * a) for u, a in zip(j, ranks))
            sign = sgn((R - 1) * mu + sum((a - 1) * u for a, u in zip(ranks, j)))
            b, p = coeff(
                folded(tuple(a // c for a in ranks), L, tuple(x // c for x in v))
            )
            if not p:
                continue
            delta = integral(
                b + sum(base[a][e] for a, e in zip(ranks, z)) - lead(k, R, d)
            )
            if delta <= n:
                h = p.mul_low(factors(z[1:]), n + 1 - delta)
                out[d, z[0]] += push(h, delta, n) * (sign * c * c)
    return dict(out)
