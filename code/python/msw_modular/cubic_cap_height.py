"""Support tests at two semistable cubic thresholds. See CUBIC_CAP.md."""

from math import ceil

# isort: off
from common import F, name
from incidence import P
from lift import m, tail
from minimal_surface import avoid, surplus
from near_quadric import exclude, quadratic_limit
from projection import projection_test
from projection_height import first_layers
from quadric_cuts_height import cubic, entered, onset, relations, sharpen, small
from quadric_line_height import quartic
from section_axes import sections
from surface_flags import reverse


def equality(k, n, v, e, q, log):
    """Compute every surviving unstable split of a first cubic."""
    survivors = []
    for b in [1, 2]:
        c = 3 - b
        for x in range(1, ceil(F(b * n, 3) - F(k * b * c, 2))):
            lo = max(-1, e - n + x)
            left = avoid(k, x, b, lo)
            right = avoid(k, n - x, c, max(-1, e - x))
            total = left + c * x + right
            if total < v:
                continue
            if x < q:
                why = "quadric" if c == 2 else "two_planes"
                bound = ""
            else:
                if c == 1:
                    left = min(left, avoid(k, x, b, q - 1))
                bound = left + c * x + right
                if bound >= v:
                    why = "equality" if bound == v else "open"
                    survivors.append((b, c, x, left, right))
                else:
                    why = "two_planes"
            log.append((name(k), n, P(k, n) - v, 3, b, c, x, total, q, why, bound))
    if n == 7 * k:
        assert e == 3 * k - 1 and q >= k + 1
        assert survivors == [(2, 1, 3 * k, 5 * k, 10 * k)]
    elif n == 9 * k:
        assert q == 2 * k and e == 4 * k - 1
        assert survivors == [(2, 1, 4 * k, 8 * k, 15 * k)]
        # A first quadric at this bound cannot have an unstable split.
        assert ceil(F(4 * k, 2) - F(k, 2)) <= q
        assert projection_test(k, 2, 0, 0) == []
    else:
        assert not survivors


def support(k, n, logs):
    i = cubic(k, n)
    v = P(k, n) - i
    e = (n - k - 1) // 2
    xs = entered(k, n, i)
    x = max(xs)
    assert 0 in xs and x <= k and n - 2 * x > 4 * k
    if n == 7 * k:
        # At this equality the two short quadrics can share a plane.
        assert x == k and k + 2 * x == e + 1
    else:
        assert k + 2 * x <= e
    q = quadratic_limit(n, v, k, e, x)
    assert 10 * n - m(k, 10) + tail(k, n, 11, n) < v
    assert all(reverse(k, n, j, e, ideal=True) for j in range(onset(k, n, 0)))
    equality(k, n, v, e, q, logs["splits"])
    if n == 7 * k:
        assert (v, i) == (18 * k, 10 * k)
        shift = 2
        why = "mixed"
    elif n == 9 * k:
        assert v == 27 * k and i == 18 * k
        shift = 3
        why = "pencils"
    else:
        assert 6 * k < n < 7 * k and x == n - 6 * k
        shift = 2
        assert v == P(k, x) + 15 * k + 2 * x
        if small(k, 3, 2, x):
            why = "quadrics"
        else:
            assert (k, x) == (5, 4)
            why = "Pfaffian"
    u = n - 3 * k * shift
    assert 2 * u < 3 * k and not projection_test(k, 3, u, 0)

    def old(k, n, v, b):
        return quartic(k, n, v, b, logs["quartics"])

    def check(k, n, a, v, b, one_only):
        local = []
        ans = sharpen(k, n, a, v, b, one_only, q, local)
        logs["sections"].extend(local)
        if (k, n, a) == (5, 45, 5):
            assert ans == (2, True)
            assert [(z[5], z[6], z[-1]) for z in local if z[-1] in ("one", "open")] == [
                (4, 5, "one")
            ]
        return ans

    def kernel(k, a, n, h, w):
        if relations(k, a, n, h, w, logs["layers"], i):
            return True
        arg = " ".join(f"{r}/{p}" for r, p in h)
        if (k, n, a) == (5, 34, 4) and h[0] == (7, 0):
            L = list(first_layers(a, n, h))
            if not all(t[1:3] == (2, 3) for t in L):
                return False
            assert (h[0][0] - 1) % k
            for t in L:
                logs["layers"].append((name(k), n, i, a, w, arg, " ".join(map(str, t))))
            return True
        if (k, n, a) == (5, 45, 5):
            assert small(k, 4, 1, 5)
            lower = surplus(h, 0) - w // 8
            upper = m(k, 1) + sections(k, 0)
            if lower > upper:
                logs["prefix"].append((name(k), n, i, a, w, arg, lower, upper))
                return True
        return False

    for a in range(4, 11):
        if not exclude(
            n,
            v,
            a,
            logs["splits"],
            logs["profiles"],
            k=k,
            e=e,
            through=x,
            quartic=old,
            kernel=kernel,
            section_test=check,
        ):
            return e, q, xs, why, "open_" + str(a)
    return e, q, xs, why, "passed"
