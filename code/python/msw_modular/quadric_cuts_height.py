"""Bounds on a first surface for the extended quadric test. See QUADRIC_CUTS.md."""

from functools import cache
from math import floor

from common import F, name
from incidence import P
from lift import energy, m, primitive_bound, tail
from minimal_surface import avoid
from near_quadric import exclude, quadratic_limit
from projection_height import first_layers
from quadric_frames import top
from quadric_line_height import quartic
from surface_flags import reverse


def small(k, s, t, x):
    """No extra section of a saturated unit with gain at most x."""
    return all(2 * P(k, u) < (s - t) * u for u in range(1, x + 1))


def sharpen(k, n, a, v, b, one_only, q, log, *, weighted=False, full_upper=None):
    """Full and proper sections of D(-1). Return the usable vanishing and cap."""
    if (k != 5 and not weighted) or a not in (4, 5):
        return b, one_only
    g = n - k * a
    if g <= 0:
        return b, one_only
    tag = (name(k), n, P(k, n) - v, a, q)
    # For a full section, a short plane residual on W would give a
    # quadric with residual smaller than q on the original curve.
    e = 0
    while e + 1 < q and e + 1 < g and small(k, a, 2, e + 1):
        e += 1
    residual = max(
        avoid(k, g, a - 1, e), avoid(k, g, a, e), a * g - m(k, a) + tail(k, g, a + 1, g)
    )
    if full_upper is not None:
        residual = min(residual, full_upper(g, e, residual))
    required = v - k * a * (a + 1) // 2 - g
    log.append(
        (*tag, a, e, required, residual, "full" if required > residual else "open")
    )
    if required <= residual:
        return b, one_only
    minimum = m(k, a) + v - (a + 1) * n + k * a * (a + 1) // 2
    limit = 0
    for s in range(1, a):
        top = s * (F(g, a) - F(k * (a - s), 2))
        for x in range(floor(top) + 1):
            z = a - s
            d = g - k * s * z - x
            need = minimum - (m(k, s) + P(k, x) - s * x)
            bound = ""
            if z == 1:
                bound = primitive_bound(k, d)
            elif x == top:
                # The saturated subobject is of equal slope, hence so is the quotient.
                bound = m(k, z) + F(d * d - k * z * z * d, 2 * k * z) - energy(k, z, d)
            if bound != "" and need > bound:
                why = "energy"
            elif z == 1 and n - 2 * k * s < q and small(k, s, 2, x):
                why = "quadric"
            elif small(k, s, 0, x):
                why = "one"
                limit = max(limit, 1)
            else:
                why = "open"
                limit = 2
            log.append((*tag, s, x, need, bound, why))
    if limit == 0:
        return 1, False
    if limit == 1:
        return 2, True
    return b, one_only


def relations(k, a, n, h, w, log, i):
    if k != 5 or a > 5 or h[0][0] != 2:
        return False
    # Only two initial generators. A relation in degree one and one
    # additional relation in degree two force an invariant subspace.
    rows = list(first_layers(a, n, h))
    if any(t[1:3] != (2, 3) and t[:4] != (2, 3, 3, 4) for t in rows):
        return False
    for t in rows:
        log.append(
            (
                name(k),
                n,
                i,
                a,
                w,
                " ".join(f"{r}/{p}" for r, p in h),
                " ".join(map(str, t)),
            )
        )
    return True


def onset(k, n, x):
    return P(k, n) - top(k, n - x) - P(k, x) - 2 * x


def cubic(k, n):
    """First possible loss at the semistable cubic bound."""
    loss = P(k, n) - F(3 * n, 2) - F(n * n, 6 * k) + energy(k, 3, n)
    assert loss.denominator == 1
    return int(loss)


def entered(k, n, i):
    # Use only short presentations. A separate support test is mandatory.
    return tuple(x for x in range((n - 3 * k - 1) // 3 + 1) if onset(k, n, x) <= i)


@cache
def test(k, n, i):
    v = P(k, n) - i
    e = (n - k - 1) // 2
    if i >= cubic(k, n):
        return "cubic", ()
    xs = entered(k, n, i)
    assert xs and n >= 6 * k and 2 * e < n - k
    x = max(xs)
    if n - 2 * x <= 4 * k or k + 2 * x > e:
        return "uniqueness", ()
    if 10 * n - m(k, 10) + tail(k, n, 11, n) >= v:
        return "Hilbert", ()
    if not all(reverse(k, n, j, e, ideal=True) for j in range(onset(k, n, 0))):
        return "reverse", ()
    split, plane, bounds, extra, layers = [], [], [], [], []
    q = quadratic_limit(n, v, k, e, x)

    def old(k, n, v, b):
        return quartic(k, n, v, b, bounds)

    def check(k, n, a, v, b, one_only):
        return sharpen(k, n, a, v, b, one_only, q, extra)

    def kernel(k, a, n, h, w):
        return relations(k, a, n, h, w, layers, i)

    logs = (split, plane, bounds, extra, layers)
    for a in range(3, 11):
        if not exclude(
            n,
            v,
            a,
            split,
            plane,
            k=k,
            e=e,
            through=x,
            quartic=old,
            kernel=kernel,
            section_test=check,
        ):
            return "first_" + str(a), logs
    return "ok", logs
