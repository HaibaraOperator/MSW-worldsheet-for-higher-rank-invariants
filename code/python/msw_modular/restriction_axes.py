"""Restrict a remaining primitive extension to its hyperplane and test its maximum piece.

Run after further_axes.py. See RESTRICTION_AXES.md for the necessary geometric hypotheses.
"""

import argparse
from functools import cache
from math import ceil, floor
from pathlib import Path

# isort: off
from common import F, read, write, name, lead
from incidence import P, support
from geometry import m
from further_axes import source, compute
from dual_tests import limit
from hyperplane_rank2 import upper, bound
from line_axes import inspect_line
from restricted import folder


@cache
def possible(k, r, d, i, left, right, kernel):
    """Bound the rank-two restriction. Keep every feasible (b,z) and its slack."""
    x, y, c = (left, right, d) if kernel else (right, left, k * r - d)
    p = F((r - 1) * (k * r - 2 * c), 2 * r) + y
    beta = F(c, k * r) - F(r, 2)
    D = k * r - c + y
    assert k * (F(1, 2) - beta) + p == D
    need = support(k, r, c) - i - m(k, r - 1) - P(k, y) + (r - 1) * y
    assert need <= bound(k, beta, x, p, bool(kernel))
    choices = []
    ss = []
    for b in range(x + 1):
        u = D - b
        if u <= k:
            return None
        gap = D + 2 * k * beta
        if b < gap or kernel and b == gap:
            continue
        offset = m(k, 1) + P(k, b) + b - need
        ss.append(offset + upper(k, u))
        lo = floor(p - b) + 1 if kernel else ceil(p - b)
        for z in range(max(x - b, lo), ceil(F(u - k, 2))):
            bound1 = P(k, z)
            bound2 = P(k, z + b) - P(k, b) - b
            slack = offset + min(bound1, bound2) + P(k, u - z) - (u - z)
            if slack >= 0:
                assert b + z >= x and (b + z > p if kernel else b + z >= p)
                choices.append((b, z, b + z, slack))
    if not ss or max(ss) >= 0 or not choices:
        return None
    return max(ss), tuple(choices)


def transfer(k, r, d, i, x, y, kernel, depth):
    p = possible(k, r, d, i, x, y, kernel)
    stop = depth + (limit(k, r, d) if kernel else 0)
    return p is not None and all(a <= stop for b, z, a, slack in p[1])


def frontier(k, src):
    used = {
        (int(t["r"]), int(t["d"])): (int(t["first_untested_loss"]), int(t["layers"]))
        for t in read(src / "further_axes_sectors.csv")
    }
    for r, d, j, i, depth in source(k, src):
        yield r, d, j, *used.get((r, d), (i, depth))


def discovery(
    k,
    src,
    out,
    *,
    tagname="restriction_axes",
    start=frontier,
    empty=None,
    discard=None,
    extended=None,
    max_layers=12,
    terminal=False,
):
    def qualifies(k, r, d, i, x, y, kernel, depth):
        if transfer(k, r, d, i, x, y, kernel, depth):
            return True
        if extended is None:
            return False
        return extended(k, r, d, i, x, y, kernel, depth, None)

    model = name(k)
    records = []
    tests = []
    shifts = []
    sectors = []
    for r, d, j, first, old in start(k, src):
        scans = []
        current = max(old, 1)
        stop = "end"
        for i in range(first, ceil(-lead(k, r, d)) - j):
            attempts = []
            for depth in range(current, max_layers + 1):
                E, L, why = inspect_line(
                    k,
                    r,
                    d,
                    i,
                    depth,
                    restriction=qualifies,
                    empty=empty,
                    discard=discard,
                    terminal=terminal,
                )
                if why == "ok":
                    break
                attempts.append(f"{depth}={why}")
                if not why.startswith(("proper", "kernel", "full_pair", "twist_pair")):
                    break
            if why != "ok":
                stop = " ".join(attempts)
                break
            scans.append((i, depth))
            current = depth
        if not scans:
            continue
        print(model, "sector", r, d, first, scans[-1][0], current, flush=True)
        sectors.append(
            (
                model,
                r,
                d,
                j + first,
                j + scans[-1][0],
                first,
                scans[-1][0] + 1,
                current,
                stop,
            )
        )
        for i, min_depth in [(first - 1, old), *scans]:
            E, L, why = inspect_line(
                k,
                r,
                d,
                i,
                current,
                restriction=qualifies,
                empty=empty,
                discard=discard,
                terminal=terminal,
            )
            assert why == "ok" and i >= 0, (model, r, d, i, current, why)
            u = (r, d, i + j)
            check = i < first
            records.append((u, i, E, current, min_depth, check))
            if check:
                continue
            tests.extend((model, *u, i, *v) for v in L)
            for tag, x, y, cost, budget, _, delta in L:
                if tag not in ("proper_restriction", "kernel_restriction"):
                    continue
                kernel = tag.startswith("kernel")
                level = current - int(terminal and not kernel)
                if not transfer(k, r, d, i, x, y, kernel, level):
                    assert extended is not None
                    assert extended(
                        k, r, d, i, x, y, kernel, level, (model, *u, i, tag, x, y)
                    )
                    continue
                ss, steps = possible(k, r, d, i, x, y, kernel)
                cap = level + (limit(k, r, d) if kernel else 0)
                assert ss < 0 and steps
                for b, z, a, slack in steps:
                    assert a <= cap
                    H = F((r - 1) * (k * r - 2 * d), 2 * r)
                    old_height = 2 * (x + y) + int(kernel)
                    if kernel:
                        assert x <= y + H < a
                        next_height = 2 * (a + y)
                    else:
                        assert y <= x - H <= a
                        next_height = 2 * (x + a) + 1
                    # In a chain of these changes a strict and a weak
                    # inequality alternate. Even a tie raises the height.
                    assert (
                        old_height
                        < next_height
                        <= 2 * (limit(k, r, d) + 2 * current - int(terminal)) + 1
                    )
                    shifts.append((model, *u, i, tag, x, y, cap, ss, b, z, a, slack))
    write(
        out / f"{tagname}_sectors.csv",
        "X r d first_j last_j first_loss first_untested_loss layers stops",
        sectors,
    )
    write(
        out / f"{tagname}_tests.csv",
        "X r d j loss test x y cost budget residual bound",
        tests,
    )
    write(
        out / f"{tagname}_choices.csv",
        "X r d j loss test x y cutoff semistable_slack b z degree slack",
        shifts,
    )
    print(
        model,
        len(sectors),
        "sectors",
        len(records) - len(sectors),
        "new",
        len(shifts),
        "choices",
        flush=True,
    )
    return records


def run(k, dest, gv):
    src = folder(name(k))
    out = src if dest is None else dest / name(k)
    out.mkdir(exist_ok=True, parents=True)
    records = discovery(k, src, out)
    prev = compute(k, src, out, records, False, restriction=True)
    if gv:
        compute(k, src, out, records, True, prev, restriction=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--k", nargs="+", type=int, choices=(2, 3, 5), default=(2, 3, 5))
    p.add_argument("--dest", type=Path)
    p.add_argument("--gv", action="store_true")
    args = p.parse_args()
    for k in args.k:
        run(k, args.dest, args.gv)
