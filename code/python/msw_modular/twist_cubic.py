"""Section and ordinary extension checks for W(3) in rank five. See TWIST_CUBIC.md."""

from functools import cache
from math import ceil, floor

# isort: off
from common import F
from incidence import P
from geometry import m
from bounds import refined_ch2
from projection import projection_test
from lift import first, tail
from section_axes import sections
from twist_ideal import euler
from twist_sections import extensions


test_fields = (
    "n M b g target allowance unstable torsion_max rank "
    "torsion_1 torsion_2 semistable last_min generated surface prefixes maximum"
)
prefix_fields = "a D DT ell effective DK w C h2 negative surface upper gap"


def bound(k, r, d):
    return k * refined_ch2(k, r, d)


def surface(k, r, g, b, hi=None):
    """All ordinary HN partitions with slopes >= -b, in decreasing order."""
    if not r:
        if g == 0:
            yield (), 0
        return
    for a in range(1, r + 1):
        z = F(k * a * a, 2)
        for j in range(ceil(z + g * a / r), floor(z + g + k * (r - a) * b) + 1):
            h = j - z
            if h < -b * k * a or (hi is not None and h >= hi * a * k):
                continue
            for sub, val in surface(k, r - a, g - h, b, h / (k * a)):
                yield ((a, j), *sub), euler(k, a, j) + val


def prefixes(k, b, g, N, target):
    """The last quotient has degree two. Enumerate its degree-one kernel."""
    for a in range(1, ceil(F(N, 3))):
        top = bound(k, a, 1)
        cap = bound(k, N - a, 2)
        for j in range(floor(top + cap - g) + 1):
            D = top - j
            DT = g - D
            assert a <= 3 and D > -F(k, 2) and DT <= -k
            # A torsion image with K in a trivial bundle would give D strictly smaller.
            assert D > max(-b * k, F(k, 2) - 2 * b * k)
            for ell in range(3 if a > 1 else 1):
                w = 2 - ell
                # K is reflexive of rank a-1 in a trivial bundle.
                # Split off every trivial summand before testing h^2.
                options = [(1, 0)] if not ell else [(2, F(k * ell * ell, 2))]
                if ell and a == 3:
                    # An unsplit rank-two kernel is semistable. Only c1=-2
                    # at Bogomolov equality can reach the lower bound.
                    max_K = bound(k, 2, -ell)
                    if max_K >= -b * k * w - DT:
                        assert ell == 2 and max_K == k == -DT
                        options.append((3, F(k)))
                for ar, DK in options:
                    C = DT + DK
                    if C < -b * k * w:
                        continue
                    if w:
                        # No curve in the degree-one case. At degree two
                        # the kernel is trivial, so Q is pure by Ext vanishing.
                        assert not ell or C + b * k * w < 1
                        R = max(t for _, t in surface(k, w, C, b))
                    else:
                        assert C.denominator == 1 and (ar == 2 or not C)
                        R = P(k, int(C)) - ell * int(C)
                    neg = 0 if not ell else 2 * m(k, 1) if ar == 3 else m(k, ell)
                    limit = next(p for p in range(4) if bound(k, ar + p + 1, 1) < D)
                    total = limit + neg + R
                    assert total < target
                    yield (
                        a,
                        D,
                        DT,
                        ell,
                        ar,
                        DK,
                        w,
                        C,
                        limit,
                        neg,
                        R,
                        total,
                        target - total,
                    )


@cache
def cubic(k, n, M, h):
    """Check the six remaining rank-five thresholds without GV or a tilt limit."""
    d = n - 5 * k
    if (k, d, M) not in {
        (5, 2, 59),
        (5, 3, 63),
        (5, 3, 62),
        (5, 4, 66),
        (3, 1, 35),
        (3, 2, 38),
    }:
        return None
    b = h - 3
    assert b == F(1, 2) + F(d, 5 * k)
    g = -F(k, 2) - d
    target = M + m(k, 3) - 3 * n
    assert -F(k + d, 1) < -2 * k * b
    # A section with a rank-one image gives a pure cubic quotient.
    un = max(v for a, v in surface(k, 3, g, b) if len(a) > 1)
    assert un < target
    allowance = euler(k, 3, 4 * k - d) - target
    assert allowance >= 0 and all(
        not projection_test(k, 3, k - d, i) for i in range(allowance + 1)
    )
    # A section in surface torsion can only lie on two units.
    y_max = floor(F(3 * d, 5))
    assert 0 < k - d <= k - d + y_max < k
    assert all(P(k, z) < z for z in range(1, k - d + y_max + 1))
    assert all(2 * P(k, z) < z for z in range(1, y_max + 1))
    torsion_max = m(k, 2) - 3
    assert torsion_max < target
    # No section. Extend by target independent classes.
    N = target + 1
    T = [g + k * b * j for j in (1, 2)]
    assert all(bound(k, N, 3 - j) < T[j - 1] for j in (1, 2))
    ss = bound(k, N, 3)
    assert ss < g
    last = N // 3 + 1
    gen = m(k, 1) - 1
    cap = sections(k, k)
    assert last > max(gen, cap)
    for t in range(last, N + 1):
        assert bound(k, t, 1) < F(k, 2) - y_max
        # Integral surface degree at least -b, or no such surface.
        assert ceil(-k * b + F(k, 2)) == 0 and bound(k, t, 1) <= -F(k, 2)
    # A rank-two kernel with degree -2 at equality is split.
    assert extensions(k, 2 + 2 * m(k, 1), 2, F(1)) < k
    assert (
        max(
            [first(k, k, j) for j in range(2, 11)]
            + [10 * k - m(k, 10) + tail(k, k, 11, k)]
        )
        < k
    )
    rows = tuple(prefixes(k, b, g, N, target))
    top = max((t[-2] for t in rows), default="")
    return (
        n,
        M,
        b,
        g,
        target,
        allowance,
        un,
        torsion_max,
        N,
        *T,
        ss,
        last,
        gen,
        cap,
        len(rows),
        top,
    ), rows
