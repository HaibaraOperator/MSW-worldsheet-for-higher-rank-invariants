"""Rank-three X5 filtration test when a generated layer fills its slope bound."""

from functools import cache
from itertools import accumulate
from math import ceil

# isort: off
from common import F
from prefix_height import layers, obstruction, reverse


@cache
def growth(n, h, i):
    """Admissible ordinary growth vectors after both commutativity tests."""
    return tuple(L for L in layers(5, 3, n, h, i) if not obstruction(5, L))


def saturated(n, h, i, L):
    """Return a strict numerical contradiction at the first sufficient full block."""
    alpha = F(h[i - 1][1], h[i - 1][0])
    mu = F(n, 15) - 3
    for j, total in enumerate(accumulate(L)):
        if not j or not L[j] or total == 15:
            continue
        prefix = tuple((r, d) for r, d in h if F(d, r) >= alpha - j)
        if total != sum(r for r, d in prefix):
            continue
        # From this step use the actual degree and minimum slope of the
        # whole prefix. Ordinary linear coordinates allow the restart.
        delta = sum(d for r, d in prefix)
        beta = F(prefix[-1][1], prefix[-1][0])
        bound = delta + sum(ceil((beta - t) * v) for t, v in enumerate(L[j + 1 :], 1))
        if bound > sum(L) * mu:
            return j, total, delta, beta, bound, sum(L) * mu
    return None


def proof(d, h):
    for i in range(1, len(h)):
        for tag, H, n in (("forward", h, d), ("dual", reverse(h, 6), -d)):
            if sum(r for r, e in H[:i]) > 10:
                continue
            rows = []
            for L in growth(n, H, i):
                result = saturated(n, H, i, L)
                if not result:
                    break
                rows.append((" ".join(map(str, L)), *result))
            else:
                if rows:
                    return tag, i, rows
    return None
