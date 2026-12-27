"""Two determinant-zero rank-one sources at the same fixed polynomial. See PAIRED_AXES.md."""

import argparse
from collections import Counter
from functools import cache
from math import ceil, floor
from pathlib import Path

# isort: off
from common import F, name, read, write
from incidence import P, support
from geometry import m
from lift import raw_maps
from restricted import folder
from section_axes import discard, front, run as build
from twist_audit import ceiling
from twist_ideal import certificate, curve_cap
from twist_sections import section_tests


def frontier(k, src):
    prev = {}
    for group in ("section_axes", "outer_axes"):
        for t in read(src / f"{group}_sectors.csv"):
            prev[int(t["r"]), int(t["d"])] = (
                int(t["first_untested_loss"]),
                int(t["layers"]),
            )
    for r, d, j, i, h in front(k, src):
        if r >= 6:
            yield r, d, j, *prev.get((r, d), (i, h))


def chi(k, t):
    """Euler characteristic of the line bundle, also at t = 0."""
    return m(k, t) if t else 0


def twisted(k, r, d, i, a):
    return support(k, r, d) - i - a * d + F(k * r * a * (r + a), 2)


@cache
def basic(k, h, s, n, strict):
    """Bound chi of the determinant-zero source by its two ordinary pieces."""
    if not s:
        return P(k, n)
    p = n - k * s * (h - F(s, 2))
    assert p >= 0 and h > s
    candidates = [ceiling(k, s, s - h, x, p, strict) for x in range(floor(p) + 1)]
    z = max((x for x in candidates if x is not None), default=None)
    if z is None:
        return None
    return z - m(k, s) + s * n


@cache
def test(k, h, s, n, M):
    """Only a proved strict exclusion stops the fixed-tilt search."""
    if n <= 0:
        return None
    u, Q, one, two, result = certificate(k, n, h, M, s)
    count = 0
    if result == "rank_two":
        count = len(section_tests(k, n, M, u, Q, two))
        if count:
            result = "sections"
    if result not in ("excluded", "sections"):
        return None
    return (
        h,
        s,
        n,
        M,
        u,
        Q,
        len(one),
        max((z[-1] for z in one), default=""),
        len(two),
        max((z[-1] for z in two), default=""),
        count,
        result,
    )


def improved(k, h, s, n, strict, old):
    return old if s else min(old, curve_cap(k, n, -h, strict))


@cache
def trials(k, r, d, i, a, t, v, L, R):
    """Prove every admissible integral second-degree split impossible or stop."""
    if t + v > 3 or max(L, R) >= 18 * k + 1:
        return None
    c = r - t - v
    be = F(d, k * r) - F(r, 2) - a
    dual = -c - be
    assert c > 0 and R - L == k * c * (be + F(c, 2))
    hp, hn = t - be, v - dual
    assert hp + hn == r
    offset = k * t * (hp - F(t, 2))
    other = k * v * (hn - F(v, 2))
    ell = a + t
    e = d - k * r * ell
    assert R - L + other - offset == e
    lo, hi = ceil(max(offset, other - e)), floor(L + offset)
    reasons = Counter()
    needed = []
    gap = None
    for x in range(lo, hi + 1):
        y = x + e
        p, q = x - offset, y - other
        assert 0 <= p <= L and 0 <= q <= R and q - p == R - L
        if max(x, y) > 18 * k:
            return None
        M = twisted(k, r, d, i, ell) - chi(k, r) + r * y
        assert M.denominator == 1
        assert M == (
            twisted(k, r, d, i, a)
            - chi(k, c)
            - c * (k * dual * v - q)
            - F(k * c * c * v, 2)
            - chi(k, t)
            + t * x
            - chi(k, v)
            + v * y
        )
        A = basic(k, hp, t, x, True)
        B = basic(k, hn, v, y, False)
        if A is None or B is None:
            reasons["empty"] += 1
            continue
        if A + B < M:
            reasons["ordinary"] += 1
            gap = min(gap, M - A - B) if gap is not None else M - A - B
            continue

        def choose(A, B, x=x, y=y, M=M):
            sides = (("positive", hp, t, x, M - B), ("reflected", hn, v, y, M - A))
            for sign, h, s, n, mn in sides if x >= y else reversed(sides):
                ok = test(k, h, s, n, mn)
                if ok is not None:
                    return (sign, *ok)
            return None

        proof = choose(A, B)
        if proof is None:
            A = improved(k, hp, t, x, True, A)
            B = improved(k, hn, v, y, False, B)
            if A + B < M:
                reasons["cut"] += 1
                gap = min(gap, M - A - B) if gap is not None else M - A - B
                continue
            proof = choose(A, B)
        if proof is None:
            return None
        reasons[proof[0]] += 1
        needed.append((x, y, A, B, M, *proof))
    assert sum(reasons.values()) == max(hi - lo + 1, 0)
    rec = (
        ell,
        e,
        hp,
        hn,
        lo,
        hi,
        *(reasons[z] for z in ("empty", "ordinary", "cut", "positive", "reflected")),
        gap if gap is not None else "",
    )
    return rec, tuple(needed)


def ordinary(a, t, v):
    return (a, t, v) in ((0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1))


def filter_map(k, r, d, i, n, a, t, s, L, R):
    if n != 1:
        return discard(k, r, d, i, n, a, t, s, L, R)
    v = r - s
    if ordinary(a, t, v):
        return False
    # Never fall back to the old unshifted budget on a failed exclusion.
    if trials(k, r, d, i, a, t, v, L, R) is None:
        return f"unresolved_{a}_{t}_{v}"
    return True


def run(
    k,
    dest=None,
    gv=False,
    *,
    tag="paired_axes",
    source=frontier,
    more=(),
    endpoint=False,
    additional=None,
    terminal=False,
):
    out = folder(name(k)) if dest is None else dest / name(k)
    rows = build(
        k,
        dest,
        gv,
        tag=tag,
        source=source,
        filter_map=filter_map,
        more=("section_axes", "outer_axes", *more),
        endpoint=endpoint,
        depth=36,
        additional=additional,
        terminal=terminal,
    )
    summary = []
    tilt = []
    for u, i, *_ in rows:
        r, d, _j = u
        for n, a, t, s, L, R in raw_maps(k, r, d, i, F(0)):
            v = r - s
            if n != 1 or ordinary(a, t, v):
                continue
            rec, needed = trials(k, r, d, i, a, t, v, L, R)
            head = (name(k), *u, i, a, t, v)
            summary.append((*head, L, R, *rec))
            tilt.extend((*head, *z) for z in needed)
    common = "X r d j loss a t v "
    write(
        out / f"{tag}_maps.csv",
        common
        + "L R ell e h_positive h_reflected min_x max_x empty ordinary cut positive reflected min_direct_gap",
        summary,
    )
    write(
        out / f"{tag}_tilt.csv",
        common
        + "x y A B total side h s n M u Q rank_one max_one rank_two max_two sections result",
        tilt,
    )
    print(
        name(k),
        len(summary),
        "auxiliary maps",
        len(tilt),
        "tilt exclusions",
        flush=True,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--dest", type=Path)
    p.add_argument("--k", type=int, nargs="+", choices=(2, 3, 5), default=(2, 3, 5))
    p.add_argument("--gv", action="store_true")
    a = p.parse_args()
    for k in a.k:
        run(k, a.dest, a.gv)
