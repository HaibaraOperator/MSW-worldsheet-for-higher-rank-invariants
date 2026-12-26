"""Upper genus estimates for a curve avoiding a large hyperplane part.

See BOUNDARY.md for the projection and residual hypotheses. All inequalities
are over the rationals. No external spectrum is read.
"""

from functools import cache
from math import ceil, floor

# isort: off
from common import F
from lift import P, energy, first, gap, m, pencil_tail, tail
from projection import cyclic_quotients, plane_norm, profiles, reverse

IMPOSSIBLE = -(10**7)


@cache
def moment(k, s, g, n):
    """Largest possible sum of the degrees of g generator layers of length n."""
    if g == 1:
        return max(
            (
                sum(j * z for j, z in enumerate(v))
                for v in cyclic_quotients(k, s).get(n, [])
            ),
            default=IMPOSSIBLE,
        )
    return max(
        (moment(k, s, 1, u) + moment(k, s, g - 1, n - u) for u in range(1, n - g + 2)),
        default=IMPOSSIBLE,
    )


@cache
def sections(k, a, d, *, no_section_twist=None):
    """Upper bound on h^0(D_W(1)) if the degree-a surface ideal is semistable."""
    u = F(d, k * a)
    mean = u - F(a + 3, 2)
    total = 0
    end = floor(u) + 2
    if no_section_twist is not None:
        assert no_section_twist > 0
        end = min(end, no_section_twist + 1)
    for i in range(end):
        best = 0
        for s in range(1, a + 1):
            n = k * s
            for g in range(1, n + 1):
                # The last slope in this prefix is at least i - 1.
                p = min(
                    floor(g * u),
                    floor(n * mean + moment(k, s, g, n) - (n - g) * (i - 1)),
                )
                if p >= g * (i - 1):
                    best = max(best, p + (2 - i) * g)
        total += best
    return total


def surplus(profile, t):
    """Euler characteristic of the nonnegative prefix at full plane allowance."""
    twice = 0
    for u, p in profile:
        if p + t * u < 0:
            break
        twice += plane_norm(u, p, False) + (2 * t + 3) * p + (t + 1) * (t + 2) * u
    assert twice % 2 == 0
    return twice // 2


@cache
def possible(k, n, a, v):
    """Could a pure curve of genus v+1 on its first surface have this profile?"""
    b, u = divmod(n, k * a)
    if 2 * u > k * a:
        u -= k * a
        b += 1
    t = a - 1 - b
    if t < 0:
        return True
    e = F(a * n, 2) + F(n * n, 2 * k * a) - v
    for slack, profile in profiles(k, a, abs(u), e, False):
        opposite = reverse(profile, a + 3)
        dual, ideal = (profile, opposite) if u >= 0 else (opposite, profile)
        # The saturated first rank-one piece of a plane bundle is a line bundle.
        if ideal[0][0] == 1 and ideal[0][1] + t >= 0:
            continue
        debit = surplus(ideal, t)
        if debit > slack:
            continue
        if u >= 0 and 2 * u < k * a:
            loss = e - F(u * a, 2) - F(u * u, 2 * k * a) + P(k, u)
            # The dual section would supply an equation of lower degree.
            if (loss < 0 or t >= 1 and (u == 0 or loss < gap(k, u))) and (
                dual[0] == (1, 0) or surplus(dual, 0) + debit > slack
            ):
                continue
        return True
    return False


@cache
def semistable(k, n, a):
    top = min(P(k, n), floor(F(a * n, 2) + F(n * n, 2 * k * a) - energy(k, a, n)))
    if a >= 3:
        top = min(top, (a - 1) * n - m(k, a - 1) - m(k, 1) + sections(k, a, n))
    if 2 <= a <= 4 and k * a - 2 <= n <= 5 * k:
        for v in range(top, top - 8, -1):
            if possible(k, n, a, v):
                return v
        return top - 8
    return top


@cache
def avoid(k, n, a, e):
    """Genus minus one when each linear form has residual degree greater than e."""
    if n <= 0 or n <= e:
        return IMPOSSIBLE
    if a == 1:
        return P(k, n) if e < 0 else IMPOSSIBLE
    if n == 1:
        return IMPOSSIBLE
    if a <= 7 and e < 0:
        return first(k, n, a)
    hilbert = (a - 1) * n - m(k, a - 1) + tail(k, n, a, n)
    top = semistable(k, n, a)
    for b in range(1, a):
        v = a - b
        for x in range(1, ceil(F(b * n, a) - F(k * b * v, 2))):
            left = avoid(k, x, b, max(-1, e - (n - x)))
            right = avoid(k, n - x, v, max(-1, e - x))
            top = max(top, left + v * x + right)
    return min(P(k, n), hilbert, top)


@cache
def avoid_any(k, n, e):
    if n <= e:
        return IMPOSSIBLE
    v = max(
        [avoid(k, n, a, e) for a in range(2, 11)]
        + [10 * n - m(k, 10) + tail(k, n, 11, n)]
    )
    return min(v, P(k, n) - gap(k, n)) if n <= 10 * k else v


def residual(k, n, loss, maximum):
    """Return a sufficient residual bound or None if the test is inconclusive."""
    assert 0 < n <= 13 * k and loss >= 0
    for e in range(maximum + 1):
        if avoid_any(k, n, e) < P(k, n) - loss:
            return e
    return None


def genus_checks(k):
    """Check the auxiliary range used by the negative twists."""
    for n in range(1, 13 * k + 1):
        assert pencil_tail(k, n, 0) == P(k, n) + n
        if n <= 10 * k:
            assert gap(k, n) > 0
        else:
            # Retain only the earlier bound on auxiliary surfaces through rank seven.
            top = max(
                [first(k, n, a) for a in range(2, 8)]
                + [7 * n - m(k, 7) + tail(k, n, 8, n)]
            )
            separate = max(P(k, j) + P(k, n - j) for j in range(1, n))
            assert min(top, max(separate, tail(k, n, 0, n - 1) - n)) < P(k, n)
