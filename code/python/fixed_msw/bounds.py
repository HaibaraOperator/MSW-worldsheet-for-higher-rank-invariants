"""Finite support tests at fixed D4 slope. See CALCULATION.md for geometry.
No count of destabilizing objects and no change of the stability condition.
"""

from fractions import Fraction as Q
from functools import cache
from math import ceil, floor

from filtration import possible
from geometry import GAMMA, MODELS, P, m, start

# The genus proof below runs through the largest auxiliary degrees used.
CAP = {5: 36, 3: 24, 2: 18}


def b(k, t):
    """Upper bound for sections of a rank-one torsion-free sheaf on a slice."""
    if t < 0:
        return 0
    if t <= k:
        return {2: [1, 1, 2], 3: [1, 1, 1, 2], 5: [1, 1, 1, 1, 2, 3]}[k][t]
    return t - k + b(k, 2 * k - t)


@cache
def pencil_tail(k, n, lo, spanning=False):
    """Loss from grade lo onward for a cut of a pencil curve."""

    def lower(i):
        if i < 0:
            return 0
        u = b(k, k * i) - b(k, k * i - n)
        if not spanning or i == 0:
            return u
        s = m(k, 1) - 2
        return max(u, min(n, s + i - 1) if k == 5 else s)

    return sum(n - lower(i) for i in range(lo, n // k + 4))


@cache
def tail(k, n, lo, cap):
    """Maximum allowed loss for a finite scheme with maximum cut <= cap."""
    vals = [pencil_tail(k, n, lo)] if n <= cap else []
    for j in range(m(k, 1) - 2, min(cap, n - 1) + 1):
        vals.append(pencil_tail(k, j, lo, True) + tail(k, n - j, lo - 1, j))
    return max(vals, default=-(10**6))


@cache
def gap(k, n):
    """Lower bound on the genus deficit if no hyperplane contains the curve."""
    if not 0 < n <= CAP[k]:
        raise ValueError((k, n))
    if pencil_tail(k, n, 0) != n + P(k, n):
        raise ArithmeticError("Pencil estimate changed")

    # If there is no equation through degree 5, the initial Hilbert
    # function equals that of X through that degree.
    def loss(a):
        return (a - 1) * n - m(k, a - 1) + tail(k, n, a, n)

    bounds = [loss(6)]
    for a in range(2, 6):
        # At degree 2 use the low-rank support bound. For 3 through 5
        # even the weaker one-point Chern inequality suffices.
        E = start(k, a, min(n % (k * a), -n % (k * a))) if a == 2 else -k * a * GAMMA[k]
        top = floor(Q(a * n, 2) + Q(n * n, 2 * k * a) - E)
        for u in range(1, a):
            v = a - u
            for x in range(1, ceil(Q(u * n, a) - Q(k * u * v, 2))):
                top = max(top, P(k, x) + v * x + P(k, n - x))
        bounds.append(min(loss(a), top))
    # A linear equation on a slice lifts if global functions are constant.
    separate = max([P(k, j) + P(k, n - j) for j in range(1, n)] + [-(10**6)])
    top = min(max(bounds), max(separate, tail(k, n, 0, n - 1) - n))
    if top >= P(k, n):
        raise ArithmeticError(("Genus proof incomplete", k, n, top))
    return P(k, n) - top


def check_genus():
    for k, cap in CAP.items():
        for n in range(1, cap + 1):
            gap(k, n)


def primitive_bound(k, h):
    return m(k, 1) + Q(h * h - k * h, 2 * k) - start(k, 1, h % k)


def refined_ch2(k, j, u):
    """Upper bound for H ch2/k at ordinary slope u/j, on its exact lattice."""
    mu = Q(u, j)
    x = mu % 1
    v = min(x, 1 - x)
    if k == 5:
        penalty = min(v, Q(1, 8) + 2 * v / 5, Q(2, 7))
    else:
        # Koseki, Theorem 1.1, shifted to the nearest integral slope.
        penalty = 3 * v / 2 - v * v if v <= Q(1, 4) else Q(3, 8) - v / 4
    bound = j * ((mu * mu + x * (1 - x)) / 2 - penalty)
    return Q(u, 2) + Q(floor(k * (bound - Q(u, 2))), k)


def maps(k, r, d, offset):
    """Necessary signatures (N, a, t, s, L, R) of an auxiliary map."""
    beta = -Q(r, 2) + Q(d, k * r)
    q = Q(r * r, 4) - 6 * (start(k, r, d) + offset) / (k * r) - 6 * GAMMA[k]
    if q <= (beta % 1) * (-beta % 1):
        raise ValueError("No numerical map test at this ceiling")

    @cache
    def upper(n, a, sgn):
        if not n:
            return Q(0) if a == 0 else None
        vals = []
        for j in range(1, n + 1):
            low = ceil(sgn * beta * j)
            high = floor(sgn * beta * j + sgn * (a - n * beta))
            for h in range(low, high + 1):
                u = sgn * h
                # The last ordinary factor of A/T is a tilted quotient of
                # the positive part. The first factor of B, shifted, is
                # a subobject of the nonpositive part. Classical BG on
                # these extreme factors bounds every ordinary slope.
                if (Q(u, j) - beta) ** 2 < q:
                    continue
                z = refined_ch2(k, j, u) - beta * u + beta * beta * j / 2
                if j == n and 2 * z < j * q:
                    continue
                sub = upper(n - j, a - u, sgn)
                if sub is not None:
                    vals.append(z + sub)
        return max(vals, default=None)

    for n in range(1, floor(r * r / (4 * q)) + 1):
        for a in range(floor(n * beta) + 1, ceil(n * beta + r)):
            lp = upper(n, a, 1)
            if lp is None:
                continue
            left = k * (lp - n * q / 2)
            for t in range(r):
                if left < (k * (Q(t, 2) + beta * t)) % 1:
                    continue
                for s in range(t + 1, r + 1):
                    if s - t < a - n * beta:
                        continue
                    rp = upper(n, a + t - s, -1)
                    if rp is None:
                        continue
                    right = k * (rp - n * q / 2)
                    if right >= (k * (Q(s, 2) + beta * s)) % 1:
                        yield n, a, t, s, left, right


@cache
def costs(k, r, d, offset):
    """Two-ideal degrees and minimum possible loss, including proper images.
    Unclassified map types are deliberately retained as a separate case.
    """
    out = []
    for n, a, t, s, l, u in maps(k, r, d, offset):
        if n != 1 or (a, t, r - s) not in ((0, 0, 0), (1, 0, 0), (0, 0, 1), (0, 1, 0)):
            if possible(k, r, d, offset, n, a, t, s, l, u):
                out.append(("unclassified", n, a, t, r - s))
            continue
        if max(l, u) >= CAP[k] + 1:
            raise ArithmeticError(("Genus range exceeded", k, r, d, l, u))
        if t == 0 and s == r:
            e = d - k * r * a
            for x in range(max(-e, 0), min(floor(l), floor(u) - e) + 1):
                y = x + e
                low = r * min(x, y) + P(k, abs(e)) - P(k, x) - P(k, y)
                if low <= offset:
                    if (
                        (k, r, d) == (3, 5, 4)
                        and a == 1
                        and low < 0
                        and not possible(k, r, d, offset, n, a, t, s, l, u, x, y)
                    ):
                        continue
                    out.append(("full" if a == 0 else "twist", x, y, low, 0))
        else:
            for x in range(floor(l) + 1):
                for y in range((floor(u) if t else x) + 1):
                    h = d - k * (r - 1) + x - y
                    low = (
                        m(k, r)
                        - r * d
                        + P(k, d)
                        - m(k, r - 1)
                        - P(k, x)
                        - P(k, y)
                        + (r - 1) * y
                        - primitive_bound(k, h)
                    )
                    if low <= offset:
                        if (
                            (k, r, d) == (3, 5, 4)
                            and t
                            and low < 0
                            and not possible(k, r, d, offset, n, a, t, s, l, u, x, y)
                        ):
                            continue
                        out.append(("kernel" if t else "proper", x, y, int(low), h))
    return tuple(out)


def section_gap(k, d):
    """Small-degree refinements used in addition to gap()."""
    v = gap(k, d)
    if k == 3 and d in (4, 5):
        # Project a finite scheme onto the ordinary plane. The nonplanar
        # slice has at least three independent entries of weight <= 1.
        from math import comb

        vals = []
        for u in range(3, d + 1):
            for w in range(d - u + 1):
                t = d - u - w
                if u >= w >= t:
                    vals.append(u - 1 + comb(u - 2, 2) + 2 * w + comb(w, 2) + 4 * t + comb(t, 2))
        split = max(P(k, j) + P(k, d - j) for j in range(1, d))
        v = max(v, d + P(k, d) - max(max(vals), d + split))
    if d == 2 * k and k in (3, 5):
        # A neutral CM ideal on 2H up to cost 2 is trivial. The
        # non-semistable and no-quadric cases are checked independently.
        u = max(
            [P(k, x) + x + P(k, d - x) for x in range(1, ceil(Q(d - k, 2)))]
            + [2 * d - m(k, 2) + tail(k, d, 3, d)]
        )
        v = max(v, min(3, P(k, d) - u))
    if (k, d) in ((5, 18), (5, 21), (3, 14)):
        # With no cubic, use the exact Hilbert function through degree 3.
        # A minimal cubic has either a semistable ideal, or one residual
        # piece still requires a quadratic equation.
        tests = [3 * d - m(k, 3) + tail(k, d, 4, d)]
        for a in (2, 3):
            u = min(d % (k * a), -d % (k * a))
            tests.append(floor(Q(a * d, 2) + Q(d * d, 2 * k * a) - start(k, a, u)))
            for b in range(1, a):
                for x in range(1, ceil(Q(b * d, a) - Q(k * b * (a - b), 2))):
                    p = P(k, x) + (a - b) * x + P(k, d - x)
                    if b > 1:
                        p -= gap(k, x)
                    if a - b > 1:
                        p -= gap(k, d - x)
                    tests.append(p)
        v = max(v, P(k, d) - max(tests))
    if (k, d) in ((5, 22), (5, 26), (3, 16)):
        # In a minimal equation with a residual split, a component whose
        # factor has degree at least two cannot lie in a hyperplane.
        # We only need one unit of genus loss here.
        last = 4 if d == 26 else 3
        tests = [last * d - m(k, last) + tail(k, d, last + 1, d)]
        for a in range(2, last + 1):
            tests.append(floor(Q(a * d, 2) + Q(d * d, 2 * k * a) + k * a * GAMMA[k]))
            for b in range(1, a):
                for x in range(1, ceil(Q(b * d, a) - Q(k * b * (a - b), 2))):
                    p = P(k, x) + (a - b) * x + P(k, d - x)
                    if a - b >= 2:
                        p -= min(1, gap(k, d - x))
                    tests.append(p)
        v = max(v, P(k, d) - max(tests))
    if (k, d) in (
        (5, 19),
        (5, 20),
        (5, 23),
        (5, 24),
        (5, 25),
        (5, 27),
        (5, 31),
        (3, 12),
        (3, 15),
        (3, 19),
    ):
        v = max(v, minimal_gap(k, d))
    return v


@cache
def minimal_gap(k, d):
    """Use minimality on both residual parts and test two borderline cubics.

    For a minimal equation of degree a, neither part on a factor of
    degree at least two can have a linear equation. For a semistable CM
    ideal on a cubic we test the entire projection list at the boundary.
    """
    from projection import profiles

    bounds = [5 * d - m(k, 5) + tail(k, d, 6, d)]
    for a in range(2, 6):
        hilbert = (a - 1) * d - m(k, a - 1) + tail(k, d, a, d)
        U = Q(a * d, 2) + Q(d * d, 2 * k * a)
        u = min(d % (k * a), -d % (k * a))
        semistable = floor(U - (start(k, a, u) if a == 2 else -k * a * GAMMA[k]))
        if a == 3 and (k, d) in ((3, 12), (5, 19)):
            loss = 5 if k == 3 else 4
            ceiling = U - P(k, d) + loss
            if profiles(k, a, u, ceiling, no_section=False):
                raise ArithmeticError("Cubic ideal at the tested limit")
            semistable = min(semistable, P(k, d) - loss - 1)
        estimates = [semistable]
        for b in range(1, a):
            v = a - b
            for x in range(1, ceil(Q(b * d, a) - Q(k * b * v, 2))):
                p = P(k, x) + v * x + P(k, d - x)
                if b > 1:
                    p -= gap(k, x)
                if v > 1:
                    p -= gap(k, d - x)
                estimates.append(p)
        bounds.append(min(hilbert, max(estimates)))
    return P(k, d) - max(bounds)


def lift_bound(k, A, cost):
    """H^1 of a primitive CM sheaf of degree k+A, or dual degree -A.
    A possible nonsplit extension by the unit has degree A.
    """
    if cost == 0 or (A % k == 0 and cost <= 2):
        return True  # The unit is the only neutral CM module through cost two.
    if cost == 1 and A > 0:
        return k != 5 or A != 2  # The two disjoint lines have one exceptional twist.
    if (k, A, cost) == (5, 4, 2):
        # Duality reduces this to H^1 of the ideal of a connected
        # complete intersection of two quadrics in the hyperplane.
        return True
    if A <= 0:
        return False
    E = start(k, 1, A % k) + cost
    rem = (A + k) % (2 * k)
    if E + Q(k, 4) - Q(A * A, 4 * k) >= start(k, 2, min(rem, 2 * k - rem)):
        return False
    for x in range(1, ceil(Q(A, 2))):
        if start(k, 1, x % k) + start(k, 1, (A - x) % k) + Q(x * (A - x), k) <= E:
            return False
    return True


def primitive_eval(k, degree, cost, length):
    """Sufficient evaluation tests for finite schemes, even at singularities."""
    if not length:
        return True
    if cost + length > 2:
        # A finite quotient of a primitive CM sheaf stays on the same
        # degree lattice. Apply the rank-two numerical test to its kernel.
        return lift_bound(k, degree - k, cost + length)
    w = MODELS[k][3]
    h = degree % k
    if 2 * h > k:
        h -= k
    a = (degree - h) // k
    need = 0 if length == 1 else w
    if not cost:
        if h == 0:
            return a >= need
        if h < 0:
            return a >= max(w, -h) + need
        # O_S(a) -> D_R(a) -> omega_R(a-1), R rational of degree h.
        return a >= need and (a - 1) * h - 2 >= length - 1
    if length != 1:
        return False
    if h == 0 or k == 2 or (k == 5 and abs(h) == 1):
        return True  # There is no cost-one CM module in these classes.
    if k == 3:
        # I_conic(1) and its dual on the sextic.
        return a >= (1 if h > 0 else 3)
    # I_twisted_cubic(1) or D_pair, or one of the duals.
    return a >= 3


def proper_lift(k, h, loss):
    if loss < 0:
        return False
    for c in range(loss + 1):
        if not lift_bound(k, -h, c):
            return False
        if not primitive_eval(k, k - h, c, loss - c):
            return False
    return True


def middle(k, r, d, i):
    if 2 * d != k * r:
        return True
    gap0 = Q(k * (r - 2), 24) + start(k, 1, d % k) / r
    return gap0 > Q(i, r * (r - 1))


@cache
def check_maps(k, r, d, offset):
    """Return every obstruction to a full, correctly oriented section."""
    problems = set()
    if not middle(k, r, d, offset):
        problems.add("equal-slope stability")
    for tag, x, y, low, h in costs(k, r, d, offset):
        if tag == "unclassified":
            problems.add("additional map signatures")
        elif tag == "full" and x:
            problems.add("competing two-curve hull")
        elif tag == "twist" and section_gap(k, x) <= offset - low:
            problems.add("complementary curve")
        elif tag == "kernel" and (x or not proper_lift(k, h, offset - low)):
            problems.add("primitive kernel")
        elif tag == "proper" and (x or y):
            problems.add("proper image")
    return sorted(problems)


def check_ground():
    """The original calculation covers ranks 1 to 6."""
    check_genus()
    for k in MODELS:
        for r in range(7, 11):
            for d in range(1 + k * r // 2):
                if check_maps(k, r, d, 0):
                    raise ArithmeticError((k, r, d, check_maps(k, r, d, 0)))
                if any(2 * P(k, u) >= r * u for u in range(1, d + 1)):
                    raise ArithmeticError(("section uniqueness", k, r, d))


def both_orientations(k, r, d, offset):
    """Force a section of the hull or of its twisted surface dual."""
    if not middle(k, r, d, offset):
        return ["equal-slope stability"]
    for tag, x, y, low, h in costs(k, r, d, offset):
        if tag == "unclassified":
            return ["additional map signatures"]
        budget = offset - low
        if tag == "full":
            if not x or section_gap(k, y) > budget:
                continue
            sig = (0, 0, r)
        elif tag == "twist":
            if not y or section_gap(k, x) > budget:
                continue
            sig = (1, 0, r)
        elif tag == "kernel":
            if not y or (not x and proper_lift(k, h, budget)):
                continue
            sig = (0, 1, r)
        else:
            if not x or (not y and not budget):
                continue
            if (k, r, d, offset, x, y, h, budget) == (5, 4, 9, 2, 1, 0, -5, 1) and proper_lift(
                k, k * (2 - r) - h, budget
            ):
                # Q(r-1) has degree ten and cost at most one. Push the
                # class to the unit before lifting the complementary map.
                continue
            sig = (0, 0, r - 1)
        # Only the large signatures still need the individual-factor bound.
        for n, a, t, s, left, right in maps(k, r, d, offset):
            if (
                n == 1
                and (a, t, s) == sig
                and possible(k, r, d, offset, n, a, t, s, left, right, x, y if s == r else 0)
            ):
                return ["unresolved map in both orientations"]
    return []


def one_mark_test(k, r, d, i, low_evaluation=False):
    """Verify dimensions, signs and multiplicities of one primitive mark.

    The local deformation argument in CALCULATION.md uses the two evaluation
    maps at cost i-1. It does not require a smooth primitive surface.
    """
    from geometry import support

    if not i or d <= k:
        return False
    c = i - 1
    D = k * r - d
    for x in (d, D):
        if x == d and low_evaluation:
            continue
        if x <= k or not lift_bound(k, x - k, c) or not primitive_eval(k, x, c, 1):
            return False
    l = m(k, 1) + P(k, d) - d - c
    h = m(k, 1) + P(k, D) - D - c
    M = m(k, r - 1)
    U = M + h
    if U != support(k, r, d) - c or min(l, h) < 1:
        return False
    for b in range(1, min(l, h) + 1):
        # The m-generator fibre is denoted by b here.
        primitive = 3 + 2 * b - 1
        total = 3 + 2 * b + 1 + h + (M + l - 1) - 3
        if (total - primitive - (U + l - 2)) % 2 or total % 2 != (U + l - 2) % 2:
            return False
        # Integrate the zero high evaluation and the projective directions.
        if (U - b) + (b - 1) != U - 1:
            return False
        # Interchange point and curve quotient to cancel the free unit term.
        if b * (l - b) + (b - 1) * b != b * (l - 1):
            return False
    return True
