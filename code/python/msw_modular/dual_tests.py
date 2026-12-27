"""Necessary tests for the two fixed-polynomial orientations. See DUAL.md."""

from math import ceil, floor

# isort: off
from common import F, lead
from incidence import P, start, support
from bounds import middle
from geometry import m
from lift import proper_lift, raw_maps, primitive_bound
from minimal_surface import avoid_any
from projection_height import better as residual
from surface_test import negative, removed
from hyperplane_rank2 import bound
from surface_flags import threshold, cap2, reverse


def strong(k, r, d, x, y, strict=True):
    beta = F(d, k * r) - F(r, 2)
    p = F((r - 1) * (k * r - 2 * d), 2 * r) + y
    assert k * (F(1, 2) - beta) + p == k * r - d + y
    return bound(k, beta, x, p, strict)


def limit(k, r, d):
    return max(0, ceil(F((r - 1) * (k * r - 2 * d), 2 * r)) - 1)


def slice_bound(k, r, d, a, x, y, loss):
    """An auxiliary ideal on either side admits a pure hyperplane quotient.

    The positive ideal has a strict quotient inequality and the reflected
    one a weak inequality. See CHARGED.md for the corresponding hypotheses.
    """
    beta = F(d, k * r) - F(r, 2)
    if x and a - 1 > beta:
        cap = k * (a - F(1, 2) - beta)
        end = floor(x - cap)
        if end >= 0:
            z = residual(k, x, loss, end)
            if z is not None:
                assert x - z >= cap
                return "positive_slice", z, cap
    if y and -a - 1 > -r - beta:
        cap = k * (-a - F(1, 2) + r + beta)
        end = ceil(y - cap) - 1
        if end >= 0:
            z = residual(k, y, loss, end)
            if z is not None:
                assert y - z > cap
                return "negative_slice", z, cap
    return None


def primitive_line(k, A, loss):
    """At the first failure of the extension bound allow a ground line quotient."""
    if A <= 2 or loss < 1:
        return False
    E = start(k, 1, A % k) + loss
    h = min((A + k) % (2 * k), -(A + k) % (2 * k))
    if E + F(k, 4) - F(A * A, 4 * k) >= start(k, 2, h):
        return False
    possible = [
        (x, start(k, 1, x % k) + start(k, 1, (A - x) % k) + F(x * (A - x), k))
        for x in range(1, ceil(F(A, 2)))
    ]
    return [(x, q) for x, q in possible if q <= E] == [(1, E)]


def quotients(k, A, loss):
    """List every quotient not ruled out and the energy slack at that degree."""
    if A <= 2 or loss < 1:
        return ()
    E = start(k, 1, A % k) + loss
    h = min((A + k) % (2 * k), -(A + k) % (2 * k))
    if E + F(k, 4) - F(A * A, 4 * k) >= start(k, 2, h):
        return ()
    result = []
    for b in range(1, ceil(F(A, 2))):
        z = E - start(k, 1, b % k) - start(k, 1, (A - b) % k) - F(b * (A - b), k)
        if z >= 0:
            assert z.denominator == 1
            result.append((b, int(z)))
    return tuple(result)


def quotient_bound(k, A, loss, depth):
    feasible = quotients(k, A, loss)
    return bool(feasible) and max(x for x, d in feasible) <= depth


def inspect(
    k,
    r,
    d,
    i,
    *,
    quadric_neutral=False,
    slices=False,
    line=False,
    depth=None,
    restriction=None,
    discard=None,
    either_slice=False,
    terminal=False,
):
    new = depth is not None
    if new:
        assert line and isinstance(depth, int) and depth >= 1
    else:
        depth = int(line)
    if terminal:
        assert new and depth >= 2
    complement_depth = depth - int(terminal)
    if line:
        assert slices and d > 0 and not quadric_neutral
    if quadric_neutral:
        assert d == 0 and 4 <= r <= 10 and i >= P(k, k * r) - k * r - cap2(k, k * r)
    H = F((r - 1) * (k * r - 2 * d), 2 * r)
    h = limit(k, r, d)
    if d == 0 and not quadric_neutral:
        n = k * r
        assert r >= 5 and h == ceil(F(n - k, 2)) - 1
        if i >= P(k, n) - n - cap2(k, n):
            return [], [], "quadric"
        if residual(k, n, i, h) is None or not reverse(k, n, i, h):
            return [], [], "common_flag"
    if not middle(k, r, d, i):
        return [], [], "middle"
    D = k * r - d
    if 2 * h >= D - k:
        return [], [], "intersect"
    cert = []
    if min(support(k, r, d), support(k, r, D)) <= i:
        return [], [], "width0"
    if any(2 * P(k, b) >= r * b for b in range(1, d + h + 1)):
        return [], [], "lowuniq"
    for b in range(1, D + 1):
        if 2 * P(k, b) >= r * b and (
            h < D - b or 2 * avoid_any(k, b, h - D + b) >= r * b
        ):
            if quadric_neutral and r == 4 and b == D:
                cert.append(("second_section", b, b, 2 * k, i - 2 * k, "", ""))
                continue
            return [], [], "dualuniq"
    for n, a, t, s, left, right in raw_maps(k, r, d, i, F(0)):
        if discard is not None:
            decision = discard(k, r, d, i, n, a, t, s, left, right)
            # A named failure vetoes the map even if a legacy proposal would pass.
            if isinstance(decision, str):
                return [], [], decision
            if decision:
                cert.append(("filtered", n, a, i, 0, t, r - s))
                continue
        if max(left, right) >= 13 * k + 1:
            return [], [], "degree"
        if quadric_neutral and r == 4 and n > 1:
            if (n, a, t, r - s) == (2, -2, 0, 0) and floor(left) == floor(
                right
            ) == i - 2 * k <= 1:
                cert.append(("matrix", 0, 0, 2 * k, i - 2 * k, "", ""))
                continue
            if (
                k == 2
                and i == 5
                and (n, a, t, r - s) == (3, -4, 0, 0)
                and floor(left) == floor(right) == 0
            ):
                cert.append(("octic_check", 0, 0, 5, 0, "", ""))
                continue
        if n == 1 and a == -1 and t + r - s <= 2:
            for item in negative(
                k, r, d, i, t, s, left, right, strong, bound, residual, proposal=True
            ):
                tag, x, y, cost, loss, _, _ = item
                if tag == "block":
                    if quadric_neutral and x == 0:
                        kind = {
                            (0, 0): "reverse_unit",
                            (0, 1): "reverse_proper",
                            (0, 2): "quadric_image",
                            (2, 0): "quadric_kernel",
                        }.get((t, r - s))
                        if kind and (
                            (t == r - s == 0 and y == D)
                            or (t + r - s == 2 and y == 0)
                            or t + r - s == 1
                        ):
                            cert.append((kind, x, y, cost, loss, "", ""))
                            continue
                    if (
                        H == 0
                        and t == r - s == 0
                        and residual(k, y, loss, d) is not None
                    ):
                        cert.append(("divide0", x, y, cost, loss, 0, ""))
                        continue
                    return [], [], f"negative_{t}_{r - s}"
                cert.append(item)
            continue
        if n != 1 or (a, t, r - s) not in ((0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)):
            return [], [], f"other{n}_{a}_{t}_{r - s}"
        if not t and s == r:
            e = d - k * r * a
            for x in range(max(-e, 0), min(floor(left), floor(right) - e) + 1):
                y = x + e
                cost = r * min(x, y) + P(k, abs(e)) - P(k, x) - P(k, y)
                if cost > i:
                    continue
                loss = i - cost
                if slices and ((a and y) or (not a and x > h)):
                    returned = slice_bound(k, r, d, a, x, y, loss)
                    if returned:
                        reason, z, cap = returned
                        cert.append((reason, x, y, cost, loss, z, cap))
                        continue
                if a:
                    if not y:
                        cert.append(("complement", x, y, cost, loss, "", ""))
                        continue
                    if y <= complement_depth:
                        cert.append(
                            (
                                "line_complement" if y == 1 else "extra_complement",
                                x,
                                y,
                                cost,
                                loss,
                                h + y,
                                "",
                            )
                        )
                        continue
                    z = residual(k, x, loss, h + depth)
                    if z is None:
                        return [], [], f"twist_pair{y}"
                    cert.append(("twist_low", x, y, cost, loss, z, ""))
                elif x <= h:
                    cert.append(("low", x, y, cost, loss, "", ""))
                elif x <= h + depth:
                    cert.append(
                        (
                            "next_low" if x == h + 1 else "extra_low",
                            x,
                            y,
                            cost,
                            loss,
                            x - h - 1,
                            "",
                        )
                    )
                else:
                    if residual(k, y, loss, complement_depth) is None:
                        if quadric_neutral and residual(k, x, loss // 2, 0) is not None:
                            assert x == y
                            cert.append(("either_hyperplane", x, y, cost, loss, 0, ""))
                            continue
                        if quadric_neutral and either_slice:
                            # At d=0 the two losses sum to at most loss.
                            assert x == y and x > h
                            z = residual(k, x, loss // 2, x - h - 1)
                            if z is not None:
                                assert 0 < z and x - z >= H
                                cert.append(("either_slice", x, y, cost, loss, z, H))
                                continue
                        return [], [], f"full_pair{x}"
                    cert.append(("full_high", x, y, cost, loss, complement_depth, ""))
        else:
            for x in range(floor(left) + 1):
                for y in range((floor(right) if t else x) + 1):
                    if not t and x - y < H:
                        continue
                    delta = d - k * (r - 1) + x - y
                    low = (
                        support(k, r, d)
                        - m(k, r - 1)
                        - P(k, x)
                        - P(k, y)
                        + (r - 1) * y
                        - primitive_bound(k, delta)
                    )
                    assert low.denominator == 1
                    if low > i or removed(k, r, d, i, x, y, t, strong):
                        continue
                    loss = i - int(low)
                    if (quadric_neutral or slices) and t and x - y > H:
                        cert.append(("torsion_slope", x, y, int(low), loss, "", delta))
                        continue
                    if t:
                        if not y:
                            tag = "kernel_high"
                        elif not x and proper_lift(k, delta, loss):
                            tag = "kernel_low"
                        elif line and not x and primitive_line(k, -delta, loss):
                            tag = "kernel_line"
                        elif (
                            new
                            and not x
                            and quotient_bound(k, -delta, loss, complement_depth)
                        ):
                            tag = "kernel_lift"
                        elif restriction and restriction(k, r, d, i, x, y, t, depth):
                            tag = "kernel_restriction"
                        else:
                            return [], [], f"kernel{x}_{y}"
                    else:
                        if not x:
                            tag = "proper_low"
                        elif not y and (
                            not loss or proper_lift(k, k * (2 - r) - delta, loss)
                        ):
                            tag = "proper_high"
                        elif (
                            line
                            and not y
                            and primitive_line(k, delta - k * (2 - r), loss)
                        ):
                            tag = "proper_line"
                        elif (
                            new
                            and not y
                            and quotient_bound(
                                k, delta - k * (2 - r), loss, complement_depth
                            )
                        ):
                            tag = "proper_lift"
                        elif restriction and restriction(
                            k, r, d, i, x, y, t, complement_depth
                        ):
                            tag = "proper_restriction"
                        else:
                            return [], [], f"proper{x}_{y}"
                    cert.append((tag, x, y, int(low), loss, "", delta))
    present = {v[1] for v in cert if v[0] == "low"}
    if 0 not in present:
        return [], [], "no_map"
    entries = []
    for x in range(h + 1):
        y = d + x
        cost = r * x + P(k, d) - P(k, x) - P(k, y)
        assert cost == threshold(k, D, x)
        if cost > i:
            continue
        if m(k, 1) + P(k, D - x) - D - i + cost <= 0:
            return [], [], "flagwidth"
        if (x and cost <= 0) or support(k, r, d) <= i + r * x:
            return [], [], "lowwidth"
        if x not in present:
            return [], [], "unlisted"
        if H and any(
            2 * max(y * r - b * d, x * r + b * d) >= k * b * r * (r - b)
            for b in range(1, r)
        ):
            return [], [], "support"
        entries.append(("full", x, y, cost, 0))
    return entries, cert, "ok"


def sectors(k):
    """One consecutive tested interval per folded charge, including neutral from rank five."""
    for r in range(4, 11):
        for d in range(int(r == 4), k * r // 2 + 1):
            j0 = floor(start(k, r, d))
            for j in range(j0, ceil(-lead(k, r, d))):
                i = j - j0
                E, L, why = inspect(k, r, d, i)
                yield (r, d, j), i, E, L, why
                if why != "ok":
                    break
            else:
                j = ceil(-lead(k, r, d))
                yield (r, d, j), j - j0, [], [], "end"
