"""High-degree auxiliary ideals in the full twist-minus-one presentation. See OUTER_AXES.md."""

import argparse
from functools import cache
from math import floor
from pathlib import Path

# isort: off
from common import F, name, read, write
from incidence import P
from section_axes import discard, front, run as build
from lift import energy, first, m, pencil_tail, raw_maps, tail
from dual_tests import limit
from minimal_surface import avoid, avoid_any, genus_checks
from projection_height import test
from restricted import folder
from math import ceil


def frontier(k, src):
    prev = {}
    for t in read(src / "section_axes_sectors.csv"):
        prev[int(t["r"]), int(t["d"])] = (
            int(t["first_untested_loss"]),
            int(t["layers"]),
        )
    for r, d, j, i, h in front(k, src):
        if r >= 9:
            yield r, d, j, *prev.get((r, d), (i, h))


@cache
def envelope(k, n, a):
    # No use of the desired inequality at the current degree.
    hil = (a - 1) * n - m(k, a - 1) + tail(k, n, a, n)
    ss = floor(F(a * n, 2) + F(n * n, 2 * k * a) - energy(k, a, n))
    unstable = max(
        (
            first(k, x, b) + (a - b) * x + first(k, n - x, a - b)
            for b in range(1, a)
            for x in range(1, ceil(F(b * n, a) - F(k * b * (a - b), 2)))
        ),
        default=-(10**6),
    )
    upper = min(hil, max(ss, unstable))
    return hil, ss, unstable, upper


def certify(k, out):
    genus_checks(k)
    rows = []
    for n in range(13 * k + 1, 18 * k + 1):
        p = P(k, n)
        assert pencil_tail(k, n, 0) == p + n
        final = 9 * n - m(k, 9) + tail(k, n, 10, n)
        assert final < p
        for a in range(2, 10):
            hil, ss, un, bound = envelope(k, n, a)
            assert bound == first(k, n, a) < p
            rows.append((name(k), n, p, final, a, hil, ss, un, bound, p - bound))
    if out is not None:
        write(
            out / "outer_axes_genus.csv",
            "X degree P tail first_equation Hilbert semistable unstable bound gap",
            rows,
        )
    return rows


@cache
def check(k, r, d, i, L, R):
    e = k * r + d
    assert R - L == e
    if not 13 * k + 1 <= R < 18 * k + 1:
        return None
    cap = limit(k, r, d) + d
    assert 2 * r * (cap - d) < (r - 1) * (k * r - 2 * d)
    steps = []
    for x in range(floor(L) + 1):
        y = e + x
        loss = i - r * x + P(k, x) + P(k, y) - P(k, e)
        if loss < 0:
            continue
        target = P(k, y) - loss
        upper = avoid_any(k, y, cap)
        why = "minimal"
        if upper >= target:
            if (
                y <= 4 * k
                or avoid(k, y, 2, cap) >= target
                or not test(k, y, target, cap)[0]
            ):
                return None
            why = "projection"
        steps.append((L, R, x, y, loss, target, cap, upper, why))
    return tuple(steps)


def filter_map(k, r, d, i, n, a, t, s, L, R):
    if (n, a, t, s) == (1, -1, 0, r) and R >= 13 * k + 1:
        return check(k, r, d, i, L, R) is not None
    return discard(k, r, d, i, n, a, t, s, L, R)


def run(k, dest, gv):
    out = folder(name(k)) if dest is None else dest / name(k)
    out.mkdir(parents=True, exist_ok=True)
    certify(k, out)
    rows = build(
        k,
        dest,
        gv,
        tag="outer_axes",
        source=frontier,
        filter_map=filter_map,
        more=("section_axes",),
        depth=36,
    )
    cuts = []
    for u, i, *_ in rows:
        r, d, j = u
        for n, a, t, s, L, R in raw_maps(k, r, d, i, F(0)):
            if max(L, R) < 13 * k + 1:
                continue
            assert (n, a, t, s) == (1, -1, 0, r)
            cuts.extend((name(k), r, d, j, i, *z) for z in check(k, r, d, i, L, R))
    write(
        out / "outer_axes_degrees.csv",
        "X r d j loss L R x y budget target cutoff upper method",
        cuts,
    )
    print(name(k), len(cuts), "auxiliary pairs", flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--k", type=int, choices=(2, 3, 5), nargs="+", default=(2, 3, 5))
    ap.add_argument("--dest", type=Path)
    ap.add_argument("--gv", action="store_true")
    args = ap.parse_args()
    for k in args.k:
        run(k, args.dest, args.gv)
