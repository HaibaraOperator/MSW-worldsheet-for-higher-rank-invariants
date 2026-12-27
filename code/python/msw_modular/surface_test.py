"""Test fixed-slope presentations for additional numerical and shared polar data."""

from functools import cache
from math import ceil, floor

# isort: off
from common import F, lead
from incidence import P, start, support
from geometry import MODELS, m
from lift import energy, primitive_bound, proper_lift, raw_maps
from minimal_surface import residual
from surface_flags import cap2


@cache
def ceiling(k, r, d, x, y, strict=True, cap=cap2):
    """Euler bound for the rank-one extension via its pure restriction."""
    D = k * r - d + y
    h = F((r - 1) * (k * r - 2 * d), 2 * r)
    best = -(10**9)
    for b in range(x + 1):
        u = D - b
        if u <= k:
            return 10**9
        # Quotients of the restriction also occur as surface quotients.
        delta = y - F(d * (r - 2), r)
        if b < delta or strict and b == delta:
            continue
        v = 2 * m(k, 1) + cap(k, u)
        lo = floor(h + y - b) + 1 if strict else ceil(h + y - b)
        for z in range(max(x - b, lo), ceil(F(u - k, 2))):
            v = max(v, 2 * m(k, 1) + P(k, z) + P(k, u - z) - (u - z))
        best = max(best, v - m(k, 1) + b + P(k, b))
    return best


def removed(k, r, d, i, x, y, kernel, ceiling=ceiling):
    if kernel:
        return (
            m(k, r - 1) + P(k, y) - (r - 1) * y + ceiling(k, r, d, x, y)
            < support(k, r, d) - i
        )
    e = k * r - d
    return (
        m(k, r - 1) + P(k, x) - (r - 1) * x + ceiling(k, r, e, y, x, False)
        < support(k, r, e) - i
    )


@cache
def torsion(k, t, beta, u):
    """Upper chi for pure surface torsion of degree t, slope <= beta, deficit u."""
    if not t:
        return 0 if not u else None
    best = None
    for j in range(1, t + 1):
        f0 = F(k * j * j, 2)
        z0 = k * beta * j + f0
        for z in range(ceil(z0 - u), floor(z0) + 1):
            v = torsion(k, t - j, beta, u - (z0 - z))
            if v is None:
                continue
            h = z - f0
            c = (
                F(k * j**3, 24)
                + F(MODELS[k][1] * j, 12)
                + h * h / (2 * k * j)
                - energy(k, j, z)
            )
            assert c.denominator == 1
            if best is None or best < v + c:
                best = v + int(c)
    return best


def negative(
    k,
    r,
    d,
    i,
    t,
    s,
    left,
    right,
    ceiling=ceiling,
    paired=None,
    resolve=residual,
    *,
    proposal=False,
):
    """All rank-one maps of twist -1 with at most two missing surface units."""
    e = d + k * r
    beta = F(e, k * r) - F(r, 2)
    c = s - t
    v = r - s
    dual = -c - beta
    # The proposal switch only reconstructs the pre-audit search files.
    # The corrected test is the default and the final table uses twist_audit.
    minimum = support(k, r, e) - i
    if not proposal:
        minimum -= (r - 1) * d
        assert minimum == support(k, r, d) - i + d - k * r * (r - 1) // 2
    assert right - left == k * c * (beta + F(c, 2))
    offset = (k * beta * t + F(k * t * t, 2)) % 1
    for p0 in range(floor(left - offset) + 1):
        p = p0 + offset
        q = right - left + p
        if q < 0:
            continue
        for x in range(floor(p) + 1):
            A = torsion(k, t, beta, p - x)
            if A is None:
                continue
            A += P(k, x)
            for y in range(floor(q) + 1):
                R = torsion(k, v, dual, q - y)
                if R is None:
                    continue
                R += P(k, y)
                total = (
                    A
                    + R
                    + m(k, c)
                    - c * y
                    + c * (k * dual * v - q + y)
                    + F(k * c * c * v, 2)
                )
                if total < minimum:
                    continue
                if t == 1 and v == 0 and total - A + ceiling(k, r, e, x, y) < minimum:
                    continue
                if (
                    v == 1
                    and t == 0
                    and total - R + ceiling(k, r, -d, y, x, False) < minimum
                ):
                    continue
                if t == v == 1 and paired is not None:
                    total -= max(0, A - paired(k, beta, x, p, True))
                    total -= max(0, R - paired(k, dual, y, q, False))
                    if total < minimum:
                        continue
                if t == v == 0:
                    assert y - x == e and total.denominator == 1
                    budget = int(total - minimum)
                    mx = ceil(F((r - 1) * (k * r - 2 * d), 2 * r)) - 1
                    z = resolve(k, y, budget, mx + d)
                    if z is not None:
                        yield "divide", x, y, i - budget, budget, max(0, z - d), ""
                        continue
                yield (
                    "block",
                    x,
                    y,
                    i - int(total - minimum),
                    int(total - minimum),
                    t,
                    v,
                )


def check(k, r, d, i):
    """Return all surviving full signatures, lift data and a stopping reason."""
    if 2 * d >= k * r:
        return [], [], "middle"
    cert = []
    entries = []
    limit = ceil(F((r - 1) * (k * r - 2 * d), 2 * r)) - 1
    for n, a, t, s, left, right in raw_maps(k, r, d, i, F(0)):
        if max(left, right) >= 13 * k + 1:
            return [], [], "degree_limit"
        if n == 1 and a == -1 and t + r - s <= 2:
            for item in negative(k, r, d, i, t, s, left, right, proposal=True):
                if item[0] == "block":
                    return [], [], f"negative_{t}_{r - s}"
                cert.append(item)
            continue
        if n != 1 or (a, t, r - s) not in ((0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)):
            return [], [], "other_map"
        if not t and s == r:
            e = d - k * r * a
            for x in range(max(-e, 0), min(floor(left), floor(right) - e) + 1):
                y = x + e
                cost = r * min(x, y) + P(k, abs(e)) - P(k, x) - P(k, y)
                if cost > i:
                    continue
                if a:
                    z = residual(k, x, i - cost, limit)
                    if z is None:
                        return [], [], "twist"
                    cert.append(("twist", x, y, cost, i - cost, z, ""))
                else:
                    if (x and cost <= 0) or support(k, r, d) <= i + r * x:
                        return [], [], "width"
                    if any(
                        2 * max(y * r - b * d, x * r + b * d) >= k * b * r * (r - b)
                        for b in range(1, r)
                    ):
                        return [], [], "support_slope"
                    if any(2 * P(k, b) >= r * b for b in range(1, y + 1)):
                        return [], [], "uniqueness"
                    entries.append(("full", x, y, cost, 0))
                    cert.append(("full", x, y, cost, i - cost, "", ""))
        else:
            for x in range(floor(left) + 1):
                for y in range((floor(right) if t else x) + 1):
                    if not t and 2 * r * (x - y) < (r - 1) * (k * r - 2 * d):
                        continue
                    h = d - k * (r - 1) + x - y
                    low = (
                        support(k, r, d)
                        - m(k, r - 1)
                        - P(k, x)
                        - P(k, y)
                        + (r - 1) * y
                        - primitive_bound(k, h)
                    )
                    assert low.denominator == 1
                    if low > i or removed(k, r, d, i, x, y, t):
                        continue
                    loss = i - int(low)
                    if x or (not t and y) or (t and not proper_lift(k, h, loss)):
                        return [], [], "kernel" if t else "proper"
                    cert.append(
                        ("kernel" if t else "proper", x, y, int(low), loss, "", h)
                    )
    if not entries or entries[0] != ("full", 0, d, 0, 0):
        return [], [], "no_map"
    assert len(entries) == len(set(entries))
    # Recheck the entire strict range, independently of the initial map list.
    present = {v[1] for v in entries}
    for x in range(limit + 1):
        if r * x + P(k, d) - P(k, x) - P(k, x + d) <= i and x not in present:
            return [], [], "unlisted_pole"
    return entries, cert, "ok"


def tests(k):
    for r in range(3, 11):
        for d in range(k * r // 2 + 1):
            j0 = floor(start(k, r, d))
            stop = ceil(-lead(k, r, d))
            for j in range(j0, stop):
                entries, cert, reason = check(k, r, d, j - j0)
                yield (r, d, j), j - j0, entries, cert, reason
                if not entries:
                    break
            else:
                yield (r, d, stop), stop - j0, [], [], "end_polar"
