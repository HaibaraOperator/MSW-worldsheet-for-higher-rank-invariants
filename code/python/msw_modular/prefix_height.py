"""Unpruned layers of a whole HN prefix and of its dual. See PREFIX_CUTS.md."""

from functools import cache
from itertools import accumulate, pairwise
from math import ceil

# isort: off
from common import F, name
from projection import cyclic_quotients, reverse


@cache
def generate(k, s, g, n):
    """Possible weighted layers with g generators and n total dimensions."""
    if g == 1:
        return frozenset(cyclic_quotients(k, s).get(n, ()))
    return frozenset(
        tuple(x + y for x, y in zip(L, M, strict=True))
        for j in range(1, n - g + 2)
        for L in generate(k, s, 1, j)
        for M in generate(k, s, g - 1, n - j)
    )


def unweight(k, L):
    """Adjoin a root of the second coordinate in the generic plane fibre."""
    w = 4 // (k - 1)
    return tuple(sum(L[max(0, j - w + 1) : j + 1]) for j in range(len(L) + w - 1))


def obstruction(k, L):
    """Return the first forced invariant rank that violates divisibility."""
    w = 4 // (k - 1)
    v = unweight(k, L)
    for j in range(1, len(v) - 1):
        if v[j : j + 2] == (2, 3):
            r = sum(v[:j]) - 1
        elif j >= 2 and v[j : j + 2] == (3, 4):
            r = sum(v[:j]) - 3
        else:
            continue
        assert r >= 0
        if r % (k * w):
            return (j, v[j], r)
    return None


def layers(k, a, n, h, i):
    """Use the minimum slope of the prefix for every positive layer."""
    g = sum(q for q, p in h[:i])
    p = sum(t for q, t in h[:i])
    alpha = F(h[i - 1][1], h[i - 1][0])
    mu = F(n, k * a) - F(a + 3, 2)
    caps = tuple(sum(q for q, u in h if F(u, q) >= alpha - j) for j in range(a + 5))
    for s in range(ceil(F(g, k)), a + 1):
        for L in sorted(generate(k, s, g, k * s)):
            if (
                p + sum(ceil(alpha * v) - j * v for j, v in enumerate(L) if j)
                > mu * k * s
            ):
                continue
            if any(t > caps[j] for j, t in enumerate(accumulate(L))):
                continue
            yield L


def witness(k, a, n, h):
    """Each successful test rules out a full list. No assumption on other prefixes."""
    assert sum(q for q, p in h) == k * a
    assert 2 * sum(p for q, p in h) == 2 * n - k * a * (a + 3)
    assert all(p * r > z * q for (q, p), (r, z) in pairwise(h))
    if a > 5:
        return None
    for i in range(1, len(h)):
        for d, c in ((n, h), (-n, reverse(h, a + 3))):
            g = sum(q for q, p in c[:i])
            if g > 10:
                continue
            proof = []
            for t in layers(k, a, d, c, i):
                item = obstruction(k, t)
                if item is None:
                    break
                proof.append((t, *item))
            else:
                return ("forward" if d == n else "dual", i, g, tuple(proof))
    return None


def kernel(k, a, n, h, w, logs, i):
    z = witness(k, a, n, h)
    if z is None:
        return False
    side, length, g, rows = z
    code = " ".join(f"{r}/{p}" for r, p in h)
    trial = len(logs["prefix"]) + 1
    key = (name(k), n, i, a, trial)
    logs["prefix"].append((*key, w, code, side, length, g, len(rows)))
    for L, j, b, r in rows:
        logs["growth"].append(
            (*key, " ".join(map(str, L)), " ".join(map(str, unweight(k, L))), j, b, r)
        )
    return True
