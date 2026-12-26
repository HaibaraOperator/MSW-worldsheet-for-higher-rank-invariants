"""Fixed section counts on a quadric beyond the ground grade. See QUADRIC_FRAMES.md."""

from functools import cache
from math import ceil, floor

# isort: off
from common import F, integral, name
from incidence import P, sign, start
from geometry import m
from lift import energy
from projection_height import test
from surface_flags import cap2, primitive, threshold


def top(k, n):
    return integral(n + cap2(k, n))


def residual_cost(k, n):
    """First possible positive residual for a rank-two quotient."""
    return min(
        (top(k, n) - top(k, n - x) - P(k, x) - 2 * x, x)
        for x in range(1, ceil(F(n - 2 * k, 2)))
    )


def paired(k, n, j):
    """Unordered pairs of primitive factors with equal reduced degree."""
    if (n - k) % 2:
        return "", "", (), F(0)
    x = (n - k) // 2
    f = P(k, n) - top(k, n)
    # The primitive degree is determined on both factors before folding.
    g = threshold(k, n, x) - f
    w = m(k, 1) + P(k, x) - x
    L = m(k, 2) + top(k, n) - 2 * n
    assert g >= 0 and L - g == 2 * w
    h = min(x % k, -x % k)
    e = floor(start(k, 1, h))
    a = [(w - i) * primitive(k)[h, e + i] for i in range(j - g + 1)]
    assert all(w - i > 0 for i in range(len(a)))
    # Compute both with ordered pairs and with the diagonal separated.
    u = sum(b * c for b, c in zip(a, reversed(a)))
    extra = F(0)
    for i in range((len(a) + 1) // 2):
        r = len(a) - 1 - i
        extra += F(a[i] * a[r], 2 if i == r else 1)
    assert extra == F(u, 2)
    return x, g, tuple(a), sign(f + L) * extra


@cache
def section(k, n, j):
    from dual_curves import second

    f = P(k, n) - top(k, n)
    L = m(k, 2) + top(k, n) - 2 * n
    d = min(n % (2 * k), -n % (2 * k))
    grade = floor(energy(k, 2, n)) + j
    assert L > j
    h = second(k)[d, grade]
    direct = sign(f + L - 1) * (L - j) * h
    x, g, seq, pairs = paired(k, n, j)
    total = integral(direct + pairs)
    # The multicover part and the diagonal frame give a Grassmannian term.
    if len(seq) % 2:
        i = (len(seq) - 1) // 2
        width = (L - j) // 2
        assert width * 2 == L - j
        a = seq[i] // width
        assert (h - F(a, 4)).denominator == 1
        diag = F(seq[i] ** 2 - width * a, 2)
        assert (
            diag.denominator == 1
            and diag == a * F(width * (width - 1), 2) + F(a * (a - 1), 2) * width**2
        )
    else:
        assert h.denominator == 1
    return total, (
        name(k),
        n,
        f,
        j,
        d,
        grade,
        L - j,
        h,
        direct,
        x,
        g,
        " ".join(map(str, seq)),
        pairs,
        total,
    )


def through(k, n, original, rows, stops, detail):
    """Bound extra grades before trying the section formula."""
    zero, record = section(k, n, 0)
    assert zero == original
    rows.append(record)
    if n < 6 * k:
        return 0
    end, x = residual_cost(k, n)
    assert end > 0
    j = 0
    reason = "residual"
    for h in range(1, end):
        ok, pieces = test(k, n, top(k, n) - h)
        detail.extend(pieces)
        if not ok:
            reason = "height"
            break
        _, record = section(k, n, h)
        rows.append(record)
        j = h
    stops.append((name(k), n, end, x, j, j + 1, reason))
    return j
