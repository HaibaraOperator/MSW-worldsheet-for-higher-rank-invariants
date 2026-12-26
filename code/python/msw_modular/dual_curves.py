"""Signed curve factors and their unresolved linear combinations. See DUAL.md."""

from collections import Counter
from functools import cache
from math import ceil, comb, floor

# isort: off
from common import F, integral, key, name, read, write
from incidence import P, sign, start
from geometry import m
from lift import energy
from hyperplane_rank2 import restriction_check, short_test
from projection_height import above_quadric
from quadric_frames import section, through
from restricted import folder
from surface_flags import cap2, primitive, reverse, test, threshold


@cache
def second(k):
    src = folder(name(k))
    return {
        key(t)[1:]: F(t["bar_Omega"]) for t in read(src / f"{name(k)}_r2_j1000.csv")
    }


def quadric(k, n):
    """Two types of fixed framings at the very first quadric grade."""
    assert n > 4 * k
    u = integral(n + cap2(k, n))
    f = P(k, n) - u
    L = m(k, 2) + u - 2 * n
    d = min(n % (2 * k), -n % (2 * k))
    j = floor(energy(k, 2, n))
    h = second(k)[d, j]
    assert L > 0
    if d != k:
        return integral(sign(f + L - 1) * L * h), "simple"
    assert L % 2 == 0
    s = m(k, 1)
    w = L // 2
    return sign(f) * (
        comb(s, 2) * w * w + s * comb(w, 2) + s * (s - 1) ** 2 * w
    ), "split"


def height(k, out, *, higher=True):
    """Only the genus ceiling is tested here. The fixed-flag identity is additional."""
    heights = []
    failures = []
    quadrics, stops = [], []
    detail = []
    data = {}
    for n in range(4 * k + 1, 10 * k):
        top = integral(n + cap2(k, n))
        cut = ceil(F(n - k, 2)) - 1
        f = P(k, n) - top
        v, cert = above_quadric(k, n)
        cert = list(cert)
        for i in range(f + 1):
            excluded = []
            if not reverse(k, n, i, cut, ideal=True, excluded=excluded):
                break
            failures.extend(excluded)
        else:
            raise AssertionError((k, n, f))
        extra, method = quadric(k, n)
        limit = min(i - 1, P(k, n) - v) if v is not None else -1
        if i == f and v == top:
            limit = f
            if higher:
                limit += through(k, n, extra, quadrics, stops, cert)
        data[n] = limit, cut, f, extra, method
        heights.append((name(k), n, cut, top, v or "", f, i, limit, method, extra))
        detail.extend((name(k), *row) for row in cert)
    if out is not None:
        if higher:
            write(
                out / "dual_quadric_frames.csv",
                "X degree ground_loss extra_loss folded_degree grade width rank_two projective primitive_degree pair_loss primitive_frames pairs total",
                quadrics,
            )
            write(
                out / "dual_quadric_limits.csv",
                "X degree first_residual_loss residual last_extension next_loss reason",
                stops,
            )
        write(
            out / "dual_kernel_bound.csv",
            "X degree loss cutoff x b y ideal_degree first_possible_loss",
            failures,
        )
        write(
            out / "dual_heights.csv",
            "X degree residual quadric_top tested_minimum quadric_loss first_reverse_failure last_extended_loss framing candidate_correction",
            heights,
        )
        write(
            out / "dual_profiles.csv",
            "X degree minimum first_equation upper unstable twist gap_exclusions survived",
            detail,
        )
    return data


def lin_sum(seq):
    """Sum sparse linear forms with exact integer weights. None denotes the constant."""
    row = Counter()
    for scalar, b in seq:
        if scalar:
            for z, v in b.items():
                row[z] += scalar * v
    return {z: v for z, v in row.items() if v}


def lin_value(row, values):
    return sum(v * (1 if z is None else values[z]) for z, v in row.items())


@cache
def flag(k, n, i, a):
    """Linear dependence of the entire hyperplane contribution on residual factors."""
    coeff = Counter()
    for x in range(a + 1):
        f = threshold(k, n, x)
        assert f > 0 or not x
        e = n - x
        d = min(e % k, -e % k)
        j = floor(start(k, 1, d))
        L = m(k, 1) + P(k, e) - e
        for l in range(i - f + 1):
            width = L - l - x
            assert width > 0, (k, n, i, a, x, l)
            coeff[x, i - f - l] += sign(f + L - x - 1) * width * primitive(k)[d, j + l]
    return {z: v for z, v in coeff.items() if v}


def atom(z, rules):
    return rules.get(z, {z: 1})


def hyp(k, n, i, a, rules):
    return lin_sum((w, atom(z, rules)) for z, w in flag(k, n, i, a).items())


def small(k, B, out=None):
    restriction_check(k, out)
    data = dict(B)
    rows = []
    for n in range(2 * k, 3 * k):
        for i in range(128):
            a = short_test(k, n, i)
            if a is None:
                break
            v = sum(w * data[z] for z, w in flag(k, n, i, a).items())
            u = n, i
            before = data.get(u, "")
            status = "check" if u in data else "new"
            if before != "" and before != v:
                assert (k, n, i) == (5, 13, 3)
                status = "fibre"
            rows.append((name(k), n, i, a, status, before, v))
            data[u] = v
    if out is not None:
        write(out / "dual_small.csv", "X degree loss residual method previous B", rows)
    return data


def extend(k, original, heights, out=None):
    """Inductive rules. No unidentified residual is assigned a value."""
    rules = {z: {None: b} if b else {} for z, b in original.items()}
    rows = []
    for n, (limit, cut, f, extra, method) in heights.items():
        for i in range(129):
            a, why = test(k, n, i)
            add = 0
            if a is None:
                if i > limit:
                    break
                a = cut
                why = "height"
                if i == f:
                    why = method
                    add = extra
                if i > f:
                    why = "quadric_frame"
                    add = section(k, n, i - f)[0]
            row = hyp(k, n, i, a, rules)
            if add:
                row = lin_sum([(1, row), (add, {None: 1})])
            z = n, i
            number = "" if any(u is not None for u in row) else row.get(None, 0)
            if z in rules:
                assert row == rules[z], (k, n, i, row, rules[z])
                continue
            rules[z] = row
            rows.append((name(k), n, i, a, why, add, number, len(row.keys() - {None})))
    if out is not None:
        write(
            out / "dual_curve_flags.csv",
            "X degree loss residual method extra B unresolved",
            rows,
        )
    return rules


def numbers(rules):
    return {z: v.get(None, 0) for z, v in rules.items() if not (v.keys() - {None})}
