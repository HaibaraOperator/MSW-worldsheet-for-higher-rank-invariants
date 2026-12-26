"""Chern bounds on auxiliary rank-two maps and projected hyperplane tests."""

import argparse
from functools import cache
from math import floor
from pathlib import Path

# isort: off
from common import F, name, read, write
from incidence import P, support
from geometry import GAMMA, m
from filtration import ceiling
from forced_axes import certificate, start, run as build
from lift import raw_maps
from minimal_surface import avoid, avoid_any
from projection_height import test
from surface_flags import reverse, threshold
from restricted import folder


def frontier(k, src):
    prev = {
        (int(t["r"]), int(t["d"])): (int(t["first_untested_loss"]), int(t["layers"]))
        for t in read(src / "forced_axes_sectors.csv")
    }
    for r, d, j, i, depth in start(k, src):
        yield r, d, j, *prev.get((r, d), (i, depth))


@cache
def cap(k, r, d, i, sign, p, n, a):
    # The gamma used in this branch is zero, including in the factor bounds.
    # Avoid the outer cache of filtration.ceiling, whose key omits gamma.
    old = GAMMA[k]
    try:
        GAMMA[k] = F(0)
        return ceiling.__wrapped__(k, r, d, i, sign, p, n, a)
    finally:
        GAMMA[k] = old


@cache
def rank_two(k, r, d, i, a, left, right):
    """Full-image, no-torsion case. Both centered deficits must be integers."""
    assert (left - right).denominator == 1
    goal = support(k, r, d) - i
    trials = []
    for x in range(floor(left) + 1):
        p = (left - x) / k
        y = right - k * p
        if y < 0:
            continue
        assert y.denominator == 1
        A = cap(k, r, d, i, 1, p, 2, a)
        C = cap(k, r, d, i, -1, p, -2, r - a)
        gap = None if A is None or C is None else goal - A - C
        if gap is not None and gap <= 0:
            return None
        trials.append((a, left, right, x, int(y), p, A, C, goal, gap))
    return tuple(trials)


def discard(k, r, d, i, n, a, t, s, L, R):
    return (n, t, s) == (2, 0, r) and rank_two(k, r, d, i, a, L, R) is not None


@cache
def projected(k, n, b, v):
    prev = certificate(k, n, b, v)
    if prev is not None:
        return prev
    if n <= 4 * k or n > 13 * k or b < 0:
        return None
    u = min(v, (n - k - 1) // 2)
    target = P(k, n) - b
    if u < 0 or avoid(k, n, 2, u) >= target or not reverse(k, n, b, u, ideal=True):
        return None
    if not test(k, n, target, u)[0]:
        return None
    w = min(
        m(k, 1) + P(k, n - x) - n - b + threshold(k, n, x)
        for x in range(u + 1)
        if threshold(k, n, x) <= b
    )
    if w > 0:
        return u, target, target - 1, w
    return None


def allowed(k, r, d, i, label, q, x, v, reason):
    n = q + x
    b = i - r * x - P(k, q) + P(k, n) + P(k, x)
    return projected(k, n, b, v) is not None


def run(k, dest, gv):
    out = folder(name(k)) if dest is None else dest / name(k)
    rows = build(
        k,
        dest,
        gv,
        title="filtered_axes",
        extra_sources=("forced_axes",),
        front=frontier,
        allowed=allowed,
        check=projected,
        discard=discard,
    )
    trials = []
    for u, i, E, depth, initial, is_test in rows:
        r, d, _j = u
        for z in raw_maps(k, r, d, i, F(0)):
            n, a, _t, _s, L, R = z
            if n != 2:
                continue
            assert discard(k, r, d, i, *z)
            trials.extend(
                (name(k), *u, i, *item) for item in rank_two(k, r, d, i, a, L, R)
            )
    write(
        out / "filtered_axes_chern.csv",
        "X r d j loss a L R x y numerator positive negative target gap",
        trials,
    )
    other = set()
    for a in read(out / "filtered_axes_cuts.csv"):
        n, u, v = map(int, (a["degree"], a["unique_cut"], a["target"]))
        if avoid_any(k, n, u) < v:
            continue
        assert avoid(k, n, 2, u) < v
        passed, proof = test(k, n, v, u)
        assert passed
        for t in proof:
            other.add((name(k), u, avoid(k, n, 2, u), *t))
    write(
        out / "filtered_axes_projection.csv",
        "X cut quadric degree target surface previous split twist excluded survives",
        sorted(other),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--k", nargs="+", type=int, choices=(3, 5), default=(3, 5))
    p.add_argument("--dest", type=Path)
    p.add_argument("--gv", action="store_true")
    a = p.parse_args()
    for k in a.k:
        run(k, a.dest, a.gv)
