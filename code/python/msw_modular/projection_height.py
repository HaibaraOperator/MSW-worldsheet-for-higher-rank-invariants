"""Exclude residual curves whose first equation has degree above two. See DUAL.md."""

from functools import cache
from math import ceil, floor

# isort: off
from common import F
from incidence import P
from lift import first, m, primitive_bound, tail
from minimal_surface import avoid, moment, sections, semistable
from projection import nextopts, cuts_ok, paths, finaltest, pairs, plane_norm, reverse
from geometry import MODELS
from surface_flags import cap2


def ceil_div(x, y):
    return -((-x) // y)


def no_section(k, a, n, v, b, *, allow_unit=False):
    """Exclude sections, or all except a primitive complement with unit image."""
    if allow_unit:
        assert (k, a, b) == (5, 4, 1) and n in (38, 39)
    g = n - k * a * b
    if g < 0:
        return True
    if b >= a:
        return False
    if g:
        w = v - k * a * b * (a + b) // 2 - b * g
        residual = max(
            [first(k, g, j) for j in range(a - b, a + 1)]
            + [a * g - m(k, a) + tail(k, g, a + 1, g)]
        )
        if w <= residual:
            return False
    if 2 * g < k * a:
        return True
    if g >= k * a:
        return False
    minimum = m(k, a) + v - (a + b) * n + k * a * b * (a + b) // 2
    s = a - 1
    for x in range(floor(s * (F(g, a) - F(k, 2))) + 1):
        d = g - k * s - x
        A = m(k, s) + P(k, x) - s * x
        if A + primitive_bound(k, d) < minimum:
            continue
        chi = minimum - A + (b + 1) * d + k * b * (b + 1) // 2
        upper = sections(k, 1, d + b * k)
        if chi > upper:
            continue
        if x:
            return False
        if allow_unit:
            continue
        t = s - (b + 1)
        if t < 0 or chi + (m(k, t) if t else 1) <= upper:
            return False
    return True


class Layers(dict):
    """Compute the available layer vectors only when the path search needs them."""

    def __init__(self, k, a, n):
        super().__init__()
        self.args = k, a, n

    def __missing__(self, v):
        x = nextopts(*self.args, *v)
        self[v] = x
        return x


def half_graph(k, a, d, t):
    """Prefixes with slope above -(a+3)/2, subject to H^0(A(t))=0."""
    L = a + 3
    N = k * a
    w = MODELS[k][3]
    blocks = [{} for _ in range(N + 1)]
    blocks[0][0, None] = ()
    scores = {(): 0}
    edges = {(): []}
    for g in range(1, N + 1):
        bound = [
            (k * s, 2 * s * d - k * s * L * a + 2 * a * moment(k, s, g, k * s))
            for s in range(ceil_div(g, k), a + 1)
        ]
        for q in range(1, g + 1):
            j = g - q
            if not blocks[j]:
                continue
            for p in range((-L * q) // 2 + 1, d * q // N + 1):
                if not j and ((q == 1 and p + t >= 0) or (q > 1 and p * N == q * d)):
                    continue
                norm = plane_norm(q, p, False)
                if p + t * q >= 0:
                    # Charge the Euler constraint to the entire nonnegative prefix.
                    norm = -(2 * t + 3) * p - (2 + 3 * t + t * t) * q
                v = 4 * norm + 4 * L * p + L * L * q
                U = max(
                    (q * lim - 2 * a * (n - g) * p) // (2 * a * q) for n, lim in bound
                )
                if U < ceil_div(g * p, q):
                    continue
                for (h, last), old in blocks[j].items():
                    if (
                        last is not None
                        and not 0 < last[1] * q - last[0] * p <= w * q * last[0]
                    ):
                        continue
                    u = h + p
                    if u > U:
                        continue
                    z = (q, p)
                    state = g, u, z
                    score = scores[old] + v
                    if state not in scores:
                        blocks[g][u, z] = state
                        edges[state] = []
                        scores[state] = score
                    elif score > scores[state]:
                        scores[state] = score
                    edges[state].append((score, old))
    for rows in edges.values():
        rows.sort(reverse=True)
    return scores, edges, Layers(k, a, d)


@cache
def layers_without_pruning(s, g, n):
    """All sums of g allowed cyclic vectors. Retain even the dominated ones."""
    from projection import cyclic_quotients

    if g == 1:
        return frozenset(cyclic_quotients(5, s).get(n, ()))
    return frozenset(
        tuple(x + y for x, y in zip(L, M, strict=True))
        for j in range(1, n - g + 2)
        for L in layers_without_pruning(s, 1, j)
        for M in layers_without_pruning(s, g - 1, n - j)
    )


def first_layers(a, n, h):
    """Unpruned layer constraints for a first term on X5. See COMMUTING.md."""
    from itertools import accumulate

    g, p = h[0]
    alpha = F(p, g)
    mu = F(n, 5 * a) - F(a + 3, 2)
    for s in range(ceil(F(g, 5)), a + 1):
        for L in sorted(layers_without_pruning(s, g, 5 * s)):
            if (
                p + sum(ceil(alpha * v) - j * v for j, v in enumerate(L) if j)
                > mu * 5 * s
            ):
                continue
            if any(
                size > sum(b for b, u in h if F(u, b) >= alpha - j)
                for j, size in enumerate(accumulate(L))
            ):
                continue
            yield L


def excluded_by_commutation(k, a, n, h):
    """A nonzero invariant space of plane rank below five is impossible."""
    if k != 5 or not 2 <= h[0][0] <= 4 or a > 5:
        return False
    return all(L[1:3] == (2, 3) for L in first_layers(a, n, h))


def possible(
    k,
    a,
    n,
    b,
    target,
    *,
    rank_three=False,
    commuting=False,
    unit=False,
    one_only=False,
    kernel=None,
):
    """Keep every possible list until one passes both no-section tests."""
    single = one_only or (
        unit
        and k == 5
        and a == 4
        and n in (38, 39)
        and b == 2
        and no_section(k, a, n, target, 1, allow_unit=True)
    )
    A, E, o = half_graph(k, a, n, -b)
    B, D, y = half_graph(k, a, -n, a - 1)
    L = a + 3
    c = F(a * n, 2) + F(n * n, 2 * k * a) - target
    excluded = 0
    for slack, t, s, M in pairs(k, a, n, c, A, B):
        if M and 2 * (a - 1) >= L:
            q, p = M[0]
            z = plane_norm(q, p, False)
            debit = 4 * (z + (2 * a + 1) * p + a * (a + 1) * q)
            assert debit >= 0
            slack -= debit
        if slack < 0:
            continue
        tail = M + (reverse((s[2],), L) if s else ())
        if s and not cuts_ok(y, s, M + (reverse((t[2],), L) if t else ())):
            continue
        for u, C in paths(t, slack, E, o, tail=tail):
            tb = M + reverse(C, L)
            for v, J in paths(s, u, D, y, tail=tb):
                full = M + reverse(J, L)
                if not finaltest(o, C, full):
                    continue
                assert v % 8 == 0
                h = C + full
                # A saturated rank-two first block with determinant zero after
                # twist has zero dual sections as well. Test the next block.
                if k == 5 and b == 1 and v <= 8 and h[0] == (2, 2) and h[1][1] == 0:
                    excluded += 1
                    continue
                # A rank-three zero-slope prefix can have at most one
                # independent functional. See CHARGED_HEIGHT.md.
                if (
                    rank_three
                    and k == 5
                    and a == 4
                    and b == 1
                    and v == 0
                    and h[0] == (3, 3)
                    and h[1][1] == 0
                ):
                    assert F(2, 5) > F(n, 20) - F(7, 2)
                    excluded += 1
                    continue
                # A first term of slope one has at least rank minus unused cost
                # sections after twisting by -1. See COMMUTING.md.
                if single and h[0][0] == h[0][1] and h[0][0] - v // 8 >= 2:
                    excluded += 1
                    continue
                if commuting and excluded_by_commutation(k, a, n, h):
                    excluded += 1
                    continue
                if kernel is not None and kernel(k, a, n, h, v):
                    excluded += 1
                    continue
                return True, excluded
    return False, excluded


@cache
def test(k, n, v, cutoff=None, *, rank_three=False, commuting=False, unit=False):
    """No curve with g-1 >= v that avoids the large hyperplane cut can start at a >= 3."""
    e = ceil(F(n - k, 2)) - 1 if cutoff is None else cutoff
    if 10 * n - m(k, 10) + tail(k, n, 11, n) >= v:
        return False, []
    audit = []
    for a in range(3, 11):
        old = avoid(k, n, a, e)
        if old < v:
            continue
        splits = []
        for b in range(1, a):
            right = a - b
            for j in range(1, ceil(F(b * n, a) - F(k * b * right, 2))):
                left = avoid(k, j, b, max(-1, e - (n - j)))
                other = avoid(k, n - j, right, max(-1, e - j))
                splits.append(left + right * j + other)
        top = max(splits, default=-(10**7))
        before = semistable(k, n, a)
        assert top >= v or before >= v
        if top >= v or a > 5:
            return False, audit
        cut = next(b for b in range(1, a + 5) if no_section(k, a, n, v, b))
        survives, removed = possible(
            k, a, n, cut, v, rank_three=rank_three, commuting=commuting, unit=unit
        )
        audit.append((n, v, a, old, top, cut, removed, int(survives)))
        if survives:
            return False, audit
    return True, audit


@cache
def above_quadric(k, n):
    """Best of two checked thresholds, or no improvement."""
    v = n + cap2(k, n)
    assert v.denominator == 1 and n > 4 * k
    attempts = []
    for goal in (int(v), int(v) + 1):
        good, rows = test(k, n, goal)
        attempts.extend(rows)
        if good:
            return goal, attempts
    return None, attempts


@cache
def better(k, n, loss, e):
    from minimal_surface import residual

    v = P(k, n) - loss
    t = residual(k, n, loss, e)
    if t is not None:
        return t
    if e < 0 or n <= 4 * k or avoid(k, n, 2, e) >= v:
        return None
    if test(k, n, v, e)[0]:
        return e
    return None
