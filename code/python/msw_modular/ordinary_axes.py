"""Chern losses for ordinary rank-two factors of a full-image auxiliary map."""

import argparse
from functools import cache
from pathlib import Path

# isort: off
from common import F, name, read, write
from incidence import P, support
from geometry import m, start
from bounds import refined_ch2
from filtered_axes import allowed, cap, frontier, projected, rank_two
from forced_axes import run as build
from lift import raw_maps
from restricted import folder
from math import floor


def first(k, src):
    previous = {}
    if k in (3, 5):
        previous = {
            (int(t["r"]), int(t["d"])): (
                int(t["first_untested_loss"]),
                int(t["layers"]),
            )
            for t in read(src / "filtered_axes_sectors.csv")
        }
    for r, d, j, i, depth in frontier(k, src):
        if r in (4, 5):
            yield r, d, j, *previous.get((r, d), (i, depth))


def ch(k, j, u=1):
    return k * refined_ch2(k, j, u)


@cache
def even(k, t):
    """Upper bound on chi at c1=0, using an extension of a twist."""
    v = P(k, t)
    assert v == P(k, k + t) - k - t
    assert v == max(P(k, x) + P(k, t - x) for x in range(t + 1))
    count = v + 1 + 2 * m(k, 1) - t
    if count < 1:
        return None
    N = count + 2
    upper = max([ch(k, N, 2)] + [ch(k, a) + ch(k, N - a) for a in range(2, N // 2 + 1)])
    if upper < k - t:
        return (v, N, upper)
    return None


@cache
def odd(k):
    """Smallest c2 and chi bound at that degree, for c1=1."""
    p = F(k, 2) - ch(k, 2)
    assert p.denominator == 1
    t = int(p)
    assert ch(k, 3) < F(k, 2) - t and ch(k, 4) < F(k, 2) - t - 1
    assert 2 * P(k, t) < t and m(k, 1) - F(t, 2) > 0
    t += 1
    assert m(k, 1) - F(t, 2) > 1
    return t, m(k, 1) + P(k, t) - t


@cache
def certify(k, r, d, i, a, L, R, *, unit=False):
    original = rank_two(k, r, d, i, a, L, R)
    if original is not None:
        return [
            (x, y, A, C, A, C, goal, gap, "tilt")
            for _, _, _, x, y, p, A, C, goal, gap in original
        ]
    if a != -2 or r not in (4, 5):
        return None
    beta = -F(r, 2) + F(d, k * r)
    q = F(r * r, 4) - 6 * (start(k, r, d) + i) / (k * r)
    # Check beta+sqrt(q)>-2 and beta-sqrt(q)<2-r.
    # A nontrivial ordinary splitting has an integral extreme slope.
    if q <= max(F(0), -2 - beta) ** 2 or q <= max(F(0), beta + r - 2) ** 2:
        return None
    assert L == k * ((-1 - beta) ** 2 - q)
    whole = (r + 2) // 2
    right = ch(k, 2, -r - 2)
    assert R == right + k * (beta * (r + 2) + beta**2 - q)
    goal = support(k, r, d) - i
    checks = []
    for x in range(floor(L) + 1):
        y = R - L + x
        assert y.denominator == 1
        if y < 0:
            continue
        y = int(y)
        p = (L - x) / k
        A = cap(k, r, d, i, 1, p, 2, a)
        C = cap(k, r, d, i, -1, p, -2, r - a)
        if A is None or C is None or A + C < goal:
            checks.append(
                (
                    x,
                    y,
                    A,
                    C,
                    A,
                    C,
                    goal,
                    None if A is None or C is None else goal - A - C,
                    "tilt",
                )
            )
            continue
        v = even(k, x)
        pos = min(A, v[0] + x - 2 * m(k, 1)) if v else A
        if r == 4:
            w = even(k, y)
            neg = min(C, w[0] + 2 * m(k, whole) - whole * y) if w else C
            reason = "even"
        else:
            t, bound = odd(k)
            assert t - 1 == F(k, 2) - ch(k, 2)
            if not y:
                checks.append((x, y, A, C, pos, None, goal, None, "odd_genus"))
                continue
            neg = C
            if y == 1:
                neg = min(
                    C, bound + m(k, whole) + m(k, whole + 1) - m(k, 1) - whole * t
                )
            reason = "odd"
            if unit and k == 5 and y >= 2:
                degree = t - 1 + y
                h = F(k, 2) - degree
                limit = m(k, 1) - F(k, 6) + 2 * h * h / (3 * k)
                neg = min(
                    C,
                    floor(limit)
                    + m(k, whole)
                    + m(k, whole + 1)
                    - m(k, 1)
                    - whole * degree,
                )
                reason = "unit"
        gap = goal - pos - neg
        if gap <= 0:
            return None
        checks.append((x, y, A, C, pos, neg, goal, gap, reason))
    return checks


def discard(k, r, d, i, n, a, t, s, L, R):
    return (n, t, s) == (2, 0, r) and certify(k, r, d, i, a, L, R) is not None


def run(k, dest, gv):
    out = folder(name(k)) if dest is None else dest / name(k)
    tag = "ordinary_axes"
    extra = ("forced_axes",) + (("filtered_axes",) if k != 2 else ())
    rows = build(
        k,
        dest,
        gv,
        title=tag,
        extra_sources=extra,
        front=first,
        allowed=allowed,
        check=projected,
        discard=discard,
    )
    values = []
    for u, i, *_ in rows:
        r, d, _j = u
        for z in raw_maps(k, r, d, i, F(0)):
            n, a, _t, _s, L, R = z
            if n != 2:
                continue
            assert discard(k, r, d, i, *z)
            values.extend(
                (name(k), *u, i, a, L, R, *line)
                for line in certify(k, r, d, i, a, L, R)
            )
    write(
        out / f"{tag}_chern.csv",
        "X r d j loss a L R x y tilt_positive tilt_negative positive negative target gap reason",
        values,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--k", nargs="+", type=int, choices=(2, 3, 5), default=(2, 3, 5))
    p.add_argument("--dest", type=Path)
    p.add_argument("--gv", action="store_true")
    a = p.parse_args()
    for k in a.k:
        run(k, a.dest, a.gv)
