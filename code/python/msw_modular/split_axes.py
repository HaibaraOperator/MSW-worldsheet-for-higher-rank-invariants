"""Bound the two rank-one pieces of the restricted sheaf. See SPLIT_AXES.md."""

import argparse
from functools import cache
from math import floor
from pathlib import Path

# isort: off
from common import F, name, read, write
from incidence import P, support
from geometry import m
from lift import primitive_bound
from dual_tests import limit
from hyperplane_rank2 import upper
from section_axes import sections
from endpoint_axes import frontier as earlier
from paired_axes import run as build
from restricted import folder
from bounds import b as pencil
from filtered_axes import projected
from surface_flags import reverse
from line_axes import extra as pairs


def frontier(k, src):
    last = {
        (int(t["r"]), int(t["d"])): (int(t["first_untested_loss"]), int(t["layers"]))
        for t in read(src / "endpoint_axes_sectors.csv")
    }
    for r, d, j, i, h in earlier(k, src):
        yield r, d, j, *last.get((r, d), (i, h))


def selected(k, src):
    for t in frontier(k, src):
        if t[:2] == (8, 2 * k) or (k == 2 and t[:2] == (9, 8)):
            yield t
        elif k == 2 and t[:2] in ((8, 3), (9, 5)):
            yield *t[:4], t[4] - 1


@cache
def bounds(k, r, d, i, x, y, kernel, depth):
    if not kernel:
        return None
    D = k * r - d + y
    M = support(k, r, d) - i - m(k, r - 1) - P(k, y) + (r - 1) * y
    beta = F(d, k * r) - F(r, 2)
    if beta >= -1:
        return None
    p = F((r - 1) * (k * r - 2 * d), 2 * r) + y
    stop = depth + limit(k, r, d)
    values = []
    for b in range(x + 1):
        if b <= D + 2 * k * beta:
            continue
        v = D - b - k
        if v < x or D > 13 * k:
            return None
        low = M + m(k, 1) - b - P(k, b)
        ss = 2 * m(k, 1) + upper(k, v + k) - low
        ws = [
            w
            for w in range(x - b, x + 1)
            if -F(k, 2) - w > k * beta
            and primitive_bound(k, -w) + primitive_bound(k, w - v) >= low
        ]
        prefix = (stop, b, v, M, low, ss, len(ws))
        if not ws:
            values.append((*prefix, "", "empty", "", "", "", "", "", "", 0, "", ""))
            continue
        w = max(ws)
        caps = []
        if ss < 0 and 2 * w <= v:
            caps.append(((v - 1) // 2, "unstable", "", "", "", ""))
        for l in range(2 + v // k):
            direct = sections(k, l * k - v + w)
            dual = sections(k, (1 - l) * k + w)
            euler = low - l * v + k * l * (l - 1)
            if euler > direct + dual:
                caps.append(
                    (max(l * k, v + k * (1 - l)), "section", l, euler, direct, dual)
                )
        if k == 2 and v == 8 and low >= 20:
            # With no transverse degree <= 4, bound K(2) and its dual
            # at -2. Pass once to -1 on the dual via the pencil.
            direct = sections(k, w - 4)
            dual = max(
                sections(k, c - 4) + pencil(k, c - 2) + pencil(k, 6 - c) for c in ws
            )
            if low - 12 > direct + dual:
                caps.append((4, "pencil", 2, low - 12, direct, dual))
        if not caps:
            return None
        top, method, l, euler, direct, dual = min(caps)
        start = max(x - b, floor(p - b) + 1)
        feasible = []
        for z in range(start, top + 1):
            a = z + b
            t = D - a
            assert t >= 0 and a > p and a > x
            gap = m(k, 1) + min(P(k, b) + b + P(k, z), P(k, a)) + P(k, t) - t - M
            if gap >= 0:
                if a > stop:
                    return None
                feasible.append((a, gap))
        values.append(
            (
                *prefix,
                w,
                method,
                l,
                euler,
                direct,
                dual,
                start,
                top,
                len(feasible),
                *max(feasible, default=("", "")),
            )
        )
    return tuple(values) if values else None


def run(k, dest=None, gv=False):
    out = folder(name(k)) if dest is None else dest / name(k)
    proofs = []

    def extra(k, r, d, i, x, y, kernel, depth, header):
        block = bounds(k, r, d, i, x, y, kernel, depth)
        if block is None:
            return False
        if header:
            proofs.extend((*header, *z) for z in block)
        return True

    build(
        k,
        dest,
        gv,
        tag="split_axes",
        source=selected,
        more=("paired_axes", "endpoint_axes"),
        endpoint=True,
        additional=extra,
    )
    write(
        out / "split_axes_bounds.csv",
        "X r d j loss test x y cutoff b v M chi semistable_slack candidates max_w method twist euler direct dual min_z max_z feasible max_degree slack",
        proofs,
    )
    if k == 2:
        old = []
        for r, d, j, i, h in frontier(k, folder(name(k))):
            if (r, d) not in ((8, 3), (9, 5)):
                continue
            for side, q, x, v in pairs(k, r, d, h)[-2:]:
                n = q + x
                cost = r * x + P(k, q) - P(k, n) - P(k, x)
                budget = i - 1 - cost
                u, target, cap, width = projected(k, n, budget, v)
                assert 0 <= u <= v and 2 * u < n - k and cap < target and width > 0
                assert all(reverse(k, n, jj, u, ideal=True) for jj in range(budget + 1))
                old.append(
                    (
                        name(k),
                        r,
                        d,
                        j + i - 1,
                        i - 1,
                        h,
                        side,
                        x,
                        v,
                        n,
                        cost,
                        budget,
                        u,
                        target,
                        cap,
                        width,
                    )
                )
        assert len(old) == 4
        write(
            out / "split_axes_previous.csv",
            "X r d j loss layer side x cut degree cost budget unique_cut target upper min_flag_width",
            old,
        )
    print(name(k), len(proofs), "two-piece bounds", flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--dest", type=Path)
    p.add_argument("--k", type=int, nargs="+", choices=(2, 3, 5), default=(2, 3, 5))
    p.add_argument("--gv", action="store_true")
    args = p.parse_args()
    for k in args.k:
        run(k, args.dest, args.gv)
