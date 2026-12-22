"""Fixed-slope projection to P^2, with the ordinary coordinates of weight 1
and the remaining coordinate of weight 1, 2 or 4 on X5, X6 or X8.
Each profile records the ranks and degrees of the filtration factors.
"""

from fractions import Fraction as Q
from functools import lru_cache as memo
from itertools import accumulate
from math import floor

from bounds import middle, primitive_bound, proper_lift, section_gap
from geometry import P, exact, m, start


def V(n):
    return Q(n**3 - n, 12)


@memo(None)
def cyclic_quotients(k, s):
    """Necessary Hilbert vectors for one generator.

    A weighted binary complete intersection has degrees s and k*w.
    Substitute z=y^w and test the normalized Hilbert function of the
    ordinary binary quotient.  One extra tuple index per degree.
    """
    w = 4 // (k - 1)
    ref = [sum(1 for j in range(k) if 0 <= i - w * j < s) for i in range(s + w * (k - 1))]
    st = [min(i + 1, s, w * k, s + w * k - 1 - i) for i in range(s + w * k - 1)]

    def step(A):
        j = len(A)
        if j == len(ref):
            v = [sum(A[max(0, t - w + 1) : t + 1]) for t in range(len(st))]
            if any(a * y < b * x for a, b, x, y in zip(v, v[1:], st, st[1:])):
                return
            yield tuple(A)
            return
        if not j:
            low = up = 1
        else:
            low = 0
            prev = sum(A[max(0, j - w) : j])
            up = min(ref[j], prev * st[j] // st[j - 1] - sum(A[max(0, j - w + 1) : j]))
        for q in range(low, up + 1):
            yield from step(A + [q])

    ret = {}
    for A in step([]):
        ret.setdefault(sum(A), []).append(A)
    return ret


def minimal_cumulatives(L):
    # At equal total rank, decreasing every cumulative position weakens
    # every prefix test and increases the available first moment.
    out = []
    for U in sorted({tuple(accumulate(a)) for a in L}):
        if any(all(a <= b for a, b in zip(V, U)) for V in out):
            continue
        out.append(U)
    return [tuple(x - y for x, y in zip(A, (0,) + A)) for A in out]


@memo(None)
def multiple(k, s, g, n):
    if g > n or g == 0:
        return []
    if g == 1:
        return minimal_cumulatives(cyclic_quotients(k, s).get(n, []))
    return minimal_cumulatives(
        tuple(x + y for x, y in zip(A, B))
        for j in range(1, n - g + 2)
        for A in multiple(k, s, 1, j)
        for B in multiple(k, s, g - 1, n - j)
    )


@memo(None)
def layers(k, s, g):
    return tuple(
        (sum(i * x for i, x in enumerate(A)), tuple(accumulate(A)))
        for A in multiple(k, s, g, k * s)
    )


def cdiv(a, b):
    return -((-a) // b)


@memo(None)
def plane_norm(n, p, no_section):
    """Upper bound on 2 ch_2 using the two plane Euler inequalities."""
    b, t = divmod(p, n)
    ans = n * b * b + 2 * b * t + (min(3 * t - 2 * n, -t) if t else 0)
    if no_section and p == 0:
        ans = -2 * n
    return ans


def score(n, p, L, no_section, k):
    # Four times the variance around -L/2 minus the plane penalty.
    z = plane_norm(n, p, no_section)
    assert (4 * z) % 1 == 0
    return int(4 * z) + 4 * L * p + L * L * n


def nextopts(k, r, d, g, u, a, p):
    # The prefix has total rank g and degree u, with final slope p/a.
    out = []
    N = k * r
    mm = -(r + 3) * N + 2 * d
    for s in range(cdiv(g, k), r + 1):
        need = (2 * u * r - s * mm) * a + 2 * r * (s * k - g) * p
        for sc, A in layers(k, s, g):
            if 2 * r * a * sc >= need:
                out.append(A)
    return tuple(out)


@memo(None)
def build(k, r, d, no_section):
    """Dynamic programming on the half strictly above the mean of the reference list.

    Store every predecessor, including the ones with suboptimal score.
    The optimum at a vertex is used only to prune branches that cannot
    reach the target even when all remaining scores are maximized.
    """
    L = r + 3
    w = 4 // (k - 1)
    N = k * r
    twist = d
    best = [{} for _ in range(N + 1)]
    best[0][(0, None)] = []
    scores = {(): 0}
    o = {}
    for g in range(1, N + 1):
        for a in range(1, g + 1):
            j = g - a
            if not best[j]:
                continue
            for p in range((-L * a) // 2 + 1, (a * twist) // N + 1):
                if not j and a == 1 and p >= 0 and no_section:
                    continue
                if j == 0 and a > 1 and p * N == a * twist:
                    continue
                if not nextopts(k, r, d, g, cdiv(g * p, a), a, p):
                    continue
                # For the two no-section windows the first slope is
                # automatically nonpositive by the generation bound.
                if no_section and j == 0:
                    assert p <= 0
                sc = score(a, p, L, no_section, k)
                for total, last in best[j]:
                    if last is not None:
                        b, x = last
                        if not 0 < x * a - b * p <= w * a * b:
                            continue
                    u = total + p
                    other = (g, u, a, p)
                    if other not in o:
                        o[other] = nextopts(k, r, d, g, u, a, p)
                    if not o[other]:
                        continue
                    state = (g, u, (a, p))
                    old = (j, total, last) if j else ()
                    val = scores[old] + sc
                    best[g].setdefault((u, (a, p)), []).append((val, old))
                    if state not in scores or val > scores[state]:
                        scores[state] = val
    edges = {(): []}
    for g in range(1, N + 1):
        for (u, last), items in best[g].items():
            edges[g, u, last] = sorted(items, key=lambda a: -a[0])
    return scores, edges, o


def pairs(k, r, d, cut, A, B):
    L = r + 3
    N = k * r
    w = 4 // (k - 1)
    a0 = 1
    target = 4 * (k * V(r) + r * w * w * V(k) + Q(a0 * a0 * d * d, N) - 2 * a0 * cut)
    assert target.denominator == 1, target
    target = int(target)
    rev = {}
    for state, sc in B.items():
        g, u, z = state if state else (0, 0, (1, 0))
        v = 2 * u + L * g
        rev.setdefault(v, []).append((g, z, state, sc))
    for state, sc in A.items():
        g, u, z = state if state else (0, 0, (1, 0))
        a, p = z
        for j, (b, q), s, ss in rev.get(2 * u + L * g - 2 * a0 * d, []):
            n = N - g - j
            if n < 0 or L * n % 2:
                continue
            if n and (
                (state and (2 * p + L * a) > w * 2 * a) or (s and (2 * q + L * b) > w * 2 * b)
            ):
                continue
            if not n and state and s and p * b + q * a + (L - w) * a * b > 0:
                continue
            v = score(n, -L * n // 2, L, False, k) if n else 0
            slack = sc + ss + v - target
            if slack >= 0:
                yield slack, state, s, (((n, -L * n // 2),) if n else ())


def reverse(B, L):
    return tuple((a, -L * a - p) for a, p in B[::-1])


def cuts_ok(o, state, suffix):
    """At every later slope count how many positions are available.

    If the later slope is t/b, then j=ceil(p/a-t/b)-1 is the last
    integer strictly before the descent. Its cumulative count must fit.
    """
    g, u, (a, p) = state
    v = o[g, u, a, p]
    if not v:
        return False
    if not suffix:
        return True
    j = 0
    for b, t in suffix:
        idx = cdiv(p * b - a * t, a * b) - 1
        if idx <= j:
            g += b
            continue
        if len(v) > 1:
            v = [X for X in v if X[min(idx, len(X) - 1)] <= g]
            if not v:
                return False
        elif v[0][min(idx, len(v[0]) - 1)] > g:
            return False
        j = idx
        g += b
    return True


def paths(state, slack, E, o, suffix=(), tail=()):
    if not state:
        yield slack, suffix
        return
    if not cuts_ok(o, state, suffix + tail):
        return
    new = (state[2],) + suffix
    maxi = E[state][0][0]
    for v, old in E[state]:
        if v + slack < maxi:
            break
        yield from paths(old, slack + v - maxi, E, o, new, tail)


def finaltest(o, A, tail):
    g = u = 0
    for i, (a, p) in enumerate(A):
        g += a
        u += p
        if not cuts_ok(o, (g, u, (a, p)), A[i + 1 :] + tail):
            return False
    return True


@memo(None)
def profiles(k, r, d, c, no_section=True):
    """Return all surviving lists, with their unused Euler allowances."""
    assert k in (2, 3, 5) and 0 <= d <= k * r // 2
    L = r + 3
    A, E, o = build(k, r, d, no_section)
    B, D, y = (A, E, o) if not d else build(k, r, -d, no_section)
    out = []
    for slack, t, s, M in pairs(k, r, d, c, A, B):
        tail = M + (reverse((s[2],), L) if s else ())
        if s and not cuts_ok(y, s, M + (reverse((t[2],), L) if t else ())):
            continue
        for u, Ba in paths(t, slack, E, o, tail=tail):
            tb = M + reverse(Ba, L)
            for v, Bb in paths(s, u, D, y, tail=tb):
                full = M + reverse(Bb, L)
                if not finaltest(o, Ba, full):
                    continue
                assert v % 8 == 0
                out.append((v // 8, Ba + full))
    assert len(out) == len(set(out))
    return sorted(out)


@memo(None)
def section_term(n, p, t):
    # Euler characteristic at minimal discriminant of a plane term.
    if p + n * t < 0:
        return 0
    s = plane_norm(n, p, True) + (2 * t + 3) * p + (2 + 3 * t + t * t) * n
    assert s % 2 == 0
    return s // 2


def sections(B, t):
    return sum(section_term(n, p, t) for n, p in B)


def kernel_test(k, r, d, i, missing):
    """The linear evaluation kernel exclusions in CALCULATION.md."""
    need = {
        (5, 3, 2, 2): 4,
        (3, 4, 2, 1): 3,
        (3, 4, 3, 2): 3,
        (5, 3, 3, 2): 4,
        (5, 3, 6, 1): 5,
        (3, 4, 2, 2): 2,
        (3, 4, 4, 1): 3,
        (3, 4, 5, 2): 3,
        (3, 4, 6, 2): 4,
        (2, 5, 5, 2): 3,
    }.get((k, r, d, i))
    return need and all(
        sections(B, 1) + sections(reverse(B, r + 3), 1) - u >= need for u, B in missing
    )


def projection_test(k, r, d, i, either=False):
    if not middle(k, r, d, i):
        return ["equal-slope stability"]
    z = profiles(k, r, d, start(k, r, d) + i)
    if not z:
        return []
    bad = []
    for u, B in z:
        G = reverse(B, r + 3)
        if G[0] == (1, -1) or sections(G, 1) > u:
            continue
        bad.append((u, B))
    if bad and not kernel_test(k, r, d, i, bad):
        return ["surviving filtered projections"]
    if either:
        return []
    D = k * r - d
    if section_gap(k, D) <= i:
        return ["complementary curve"]
    for u in range(floor((r - 1) * (Q(k, 2) - Q(d, r))) + 1):
        loss = (
            m(k, r)
            - r * D
            + P(k, D)
            - m(k, r - 1)
            + (r - 1) * u
            - P(k, u)
            - primitive_bound(k, k - d - u)
        )
        if loss <= i and (u or not proper_lift(k, d - k * (r - 1), i - exact(loss))):
            return ["saturated section on a proper support"]
    return []
