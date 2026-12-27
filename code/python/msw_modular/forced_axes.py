"""Extra orientations whose retained locus is empty by a forced hyperplane cut."""

import argparse
from functools import cache
from pathlib import Path

# isort: off
from common import F, read, write, name
from incidence import P, support
from geometry import m, sign
from surface_flags import reverse, threshold
from minimal_surface import avoid_any
from line_axes import check_pair, axis
from dual_curves import hyp
from further_axes import compute
from restriction_axes import discovery, frontier
from restricted import folder


def start(k, src):
    old = {
        (int(t["r"]), int(t["d"])): (int(t["first_untested_loss"]), int(t["layers"]))
        for t in read(src / "restriction_axes_sectors.csv")
    }
    for r, d, j, i, depth in frontier(k, src):
        yield r, d, j, *old.get((r, d), (i, depth))


@cache
def certificate(k, n, b, v):
    if n > 13 * k or b < 0:
        return None
    target = P(k, n) - b
    for u in range(min(v, (n - k - 1) // 2), -1, -1):
        cap = avoid_any(k, n, u)
        if cap >= target:
            continue
        if not reverse(k, n, b, u, ideal=True):
            continue
        widths = [
            m(k, 1) + P(k, n - x) - n - b + threshold(k, n, x)
            for x in range(u + 1)
            if threshold(k, n, x) <= b
        ]
        if min(widths) > 0:
            return u, target, cap, min(widths)
    return None


def empty(k, r, d, i, label, q, x, v, reason):
    n = q + x
    b = i - r * x - P(k, q) + P(k, n) + P(k, x)
    return certificate(k, n, b, v) is not None


def run(
    k,
    dest,
    gv,
    *,
    title="forced_axes",
    extra_sources=(),
    front=start,
    allowed=empty,
    check=certificate,
    discard=None,
    extended=None,
    max_layers=12,
    terminal=False,
):
    src = folder(name(k))
    out = src if dest is None else dest / name(k)
    out.mkdir(exist_ok=True, parents=True)
    records = discovery(
        k,
        src,
        out,
        tagname=title,
        start=front,
        empty=allowed,
        discard=discard,
        extended=extended,
        max_layers=max_layers,
        terminal=terminal,
    )
    checks = []
    tested = set()

    def summand(k, r, d, i, label, q, x, v, rules, branch, log):
        H = F((r - 1) * (k * r - 2 * d), 2 * r)
        reason = check_pair(k, r, q, i, x, v, label, H)
        if reason == "ok":
            return axis(k, r, q, i, x, v, rules)
        n = q + x
        f = r * x + P(k, q) - P(k, n) - P(k, x)
        b = i - f
        u, target, cap, w = check(k, n, b, v)
        assert 0 <= u <= v and 2 * u < n - k and cap < target
        assert all(reverse(k, n, j, u, ideal=True) for j in range(b + 1))
        equal = 0
        for j in range(b + 1):
            if (n, j) in rules:
                key = (n, j, u, branch)
                if key not in tested:
                    expected = hyp(k, n, j, u, rules)
                    assert rules[n, j] == expected, (
                        k,
                        n,
                        j,
                        u,
                        branch,
                        expected,
                        rules[n, j],
                    )
                    tested.add(key)
                equal += 1
        width = support(k, r, q) - r * x - i
        assert width > 0
        if log:
            checks.append(
                (
                    name(k),
                    r,
                    d,
                    i,
                    label,
                    q,
                    x,
                    v,
                    reason,
                    n,
                    b,
                    u,
                    target,
                    cap,
                    w,
                    width,
                    equal,
                )
            )
        return {}, (q, x, n, v, f, b, sign(width + b - 1) * width, "", 0)

    prev = compute(
        k,
        src,
        out,
        records,
        False,
        restriction=True,
        forced=summand,
        title=title,
        extra_sources=extra_sources,
        terminal=terminal,
    )
    write(
        out / f"{title}_cuts.csv",
        "X r d loss side orientation x cut failure degree budget unique_cut target upper min_flag_width width known",
        checks,
    )
    if gv:
        checks.clear()
        compute(
            k,
            src,
            out,
            records,
            True,
            prev,
            restriction=True,
            forced=summand,
            title=title,
            extra_sources=extra_sources,
            terminal=terminal,
        )
        write(
            out / f"{title}_gv_cuts.csv",
            "X r d loss side orientation x cut failure degree budget unique_cut target upper min_flag_width width known",
            checks,
        )
    return records


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--k", nargs="+", type=int, choices=(2, 3, 5), default=(2, 3, 5))
    p.add_argument("--dest", type=Path)
    p.add_argument("--gv", action="store_true")
    a = p.parse_args()
    for k in a.k:
        run(k, a.dest, a.gv)
