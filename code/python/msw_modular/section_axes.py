"""Transfer through a section or dual section of the rank-two restriction."""

import argparse
from functools import cache
from math import ceil, floor
from pathlib import Path

# isort: off
from common import F, name, read, write
from incidence import P, support
from bounds import b as pencil
from geometry import m
from lift import raw_maps
from dual_tests import limit
from filtered_axes import projected, allowed, frontier
from forced_axes import run as build
from ordinary_axes import certify
from restricted import folder


def earlier(k):
    return (
        ("forced_axes",) + (("filtered_axes",) if k != 2 else ()) + ("ordinary_axes",)
    )


def front(k, src):
    prev = {}
    for family in earlier(k)[1:]:
        for t in read(src / f"{family}_sectors.csv"):
            prev[int(t["r"]), int(t["d"])] = (
                int(t["first_untested_loss"]),
                int(t["layers"]),
            )
    for r, d, j, i, h in frontier(k, src):
        yield r, d, j, *prev.get((r, d), (i, h))


@cache
def sections(k, u):
    # A rank-one torsion-free sheaf on the integral hyperplane.
    return 0 if u < 0 else pencil(k, u) + sections(k, u - k)


@cache
def trials(k, r, d, i, left, right, kernel, endpoint=False):
    x, y, c = (left, right, d) if kernel else (right, left, k * r - d)
    D = k * r - c + y
    p = F((r - 1) * (k * r - 2 * c), 2 * r) + y
    gap = F(c * (2 - r), r) + y
    M = support(k, r, c) - i - m(k, r - 1) - P(k, y) + (r - 1) * y
    values = []
    for b in range(x + 1):
        if b < gap or (kernel and b == gap):
            continue
        v = D - b - k
        if v < (0 if endpoint else k) or D > 13 * k:
            return None
        chi = M + m(k, 1) - b - P(k, b)
        candidates = []
        twists = range(2 + v // k) if endpoint else range(1, 1 + v // k)
        for l in twists:
            top = max(l * k, v + k * (1 - l))
            euler = chi - l * v + k * l * (l - 1)
            direct = sections(k, l * k - v + x)
            dual = sections(k, (1 - l) * k + x)
            if euler > direct + dual:
                candidates.append((top, l, euler, direct, dual))
        if not candidates:
            return None
        up, l, euler, direct, dual = min(candidates)
        assert up <= v + (k if endpoint else 0)
        start = max(x - b, (floor(p - b) + 1 if kernel else ceil(p - b)))
        feasible = []
        for z in range(start, up + 1):
            a = b + z
            t = D - a
            assert (
                a >= x and t >= (0 if endpoint else k) and (a > p if kernel else a >= p)
            )
            slack = m(k, 1) + min(P(k, b) + b + P(k, z), P(k, a)) + P(k, t) - t - M
            if slack >= 0:
                feasible.append((a, slack))
        mx = max(feasible) if feasible else ("", "")
        values.append(
            (b, v, M, chi, l, euler, direct, dual, start, up, len(feasible), *mx)
        )
    return tuple(values) if values else None


def discard(k, r, d, i, n, a, t, s, L, R):
    return (n, t, s) == (2, 0, r) and certify(
        k, r, d, i, a, L, R, unit=True
    ) is not None


def run(
    k,
    dest,
    gv,
    *,
    tag="section_axes",
    source=front,
    filter_map=discard,
    more=(),
    depth=24,
    endpoint=False,
    additional=None,
    terminal=False,
):
    out = folder(name(k)) if dest is None else dest / name(k)
    proofs = []

    def check(k, r, d, i, x, y, kernel, depth, header):
        c = trials(k, r, d, i, x, y, kernel, endpoint)
        stop = depth + (limit(k, r, d) if kernel else 0)
        if c is None or any(t[-3] and t[-2] > stop for t in c):
            return additional is not None and additional(
                k, r, d, i, x, y, kernel, depth, header
            )
        if header:
            for t in c:
                if t[-3]:
                    old = 2 * (x + y) + int(kernel)
                    new = 2 * (t[-2] + y) if kernel else 2 * (x + t[-2]) + 1
                    assert old < new <= 2 * (limit(k, r, d) + 2 * depth) + 1
                proofs.append((*header, stop, *t))
        return True

    rows = build(
        k,
        dest,
        gv,
        title=tag,
        extra_sources=earlier(k) + more,
        front=source,
        allowed=allowed,
        check=projected,
        discard=filter_map,
        extended=check,
        max_layers=depth,
        terminal=terminal,
    )
    write(
        out / f"{tag}_sections.csv",
        "X r d j loss test x y cutoff b v M chi twist euler direct dual min_z max_z feasible max_degree slack",
        proofs,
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
                for line in certify(k, r, d, i, a, L, R, unit=True)
            )
    write(
        out / f"{tag}_chern.csv",
        "X r d j loss a L R x y tilt_positive tilt_negative positive negative target gap reason",
        values,
    )
    print(
        name(k),
        len(proofs),
        "section tests",
        len(values),
        "rank-two trials",
        flush=True,
    )
    return rows


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--k", nargs="+", type=int, choices=(2, 3, 5), default=(2, 3, 5))
    p.add_argument("--dest", type=Path)
    p.add_argument("--gv", action="store_true")
    a = p.parse_args()
    for k in a.k:
        run(k, a.dest, a.gv)
