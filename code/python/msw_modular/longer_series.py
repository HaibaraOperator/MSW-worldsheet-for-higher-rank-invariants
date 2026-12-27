"""Extend the affine and quadratic coefficient families using saved circle residuals."""

import argparse
from collections import Counter
from math import ceil
from pathlib import Path
from time import perf_counter

from flint import arb, ctx

from check_period import real
from circle_bounds import start
from circle_more_bounds import bound, unscale
from common import F, covers, integral, key, lead, name, read, sectors, write
from read_six import locate


def old_end(k, r):
    return {4: 45, 5: 25, 6: 15 if k == 5 else 11}[r]


def recover(k, r, src, out, error):
    """Require all coefficients to be within one open half-unit of an integer."""
    model = name(k)
    stem = f"{model}_r{r}_longer"
    low = {}
    for a in range(1, r // 2 + 1):
        length = 100 if a == 3 else 1000
        low.update(
            {
                key(t): int(t["Omega_constant" if a == 3 else "Omega"])
                for t in read(src / f"{model}_r{a}_j{length}.csv")
            }
        )
    prior = {key(t): t for t in read(src / f"{model}_r{r}_extended.csv")}
    result = {}
    ranges = []
    audit = []
    end = old_end(k, r)
    for d in sectors(k, r):
        offset = ceil(-lead(k, r, d))
        maxerr = arb(0)
        for l in range(start(r), 150):
            j = offset + l
            z = r, d, j
            value, B = unscale(k, r, z, error)
            c = sum((F(low[a], n * n) for a, n in covers(k, *z)), F(0))
            x = value - real(c)
            n = int((x + arb(1) / 2).floor().unique_fmpz())
            gap = abs(x - n)
            radius = B + gap
            if not radius < arb(1) / 2:
                assert l > end
                ranges.append(
                    (
                        model,
                        r,
                        d,
                        end,
                        l,
                        l - end,
                        lead(k, r, d) + offset + end,
                        lead(k, r, d) + j - 1,
                        ceil_up(maxerr),
                        lead(k, r, d) + j,
                        ceil_up(B),
                    )
                )
                break
            if l < end:
                t = prior.pop(z)
                assert (
                    n == int(t["Omega_constant"])
                    and F(t["bar_Omega_constant"]) == c + n
                )
            else:
                maxerr = maxerr.max(radius)
                result[d, j] = (n, c)
                audit.append(
                    (
                        model,
                        r,
                        d,
                        j,
                        lead(k, r, d) + j,
                        n,
                        c,
                        ceil_up(gap),
                        ceil_up(B),
                        ceil_up(radius),
                    )
                )
        else:
            raise ArithmeticError("Increase the scan limit")
    assert not prior and len(audit) == len(result)
    write(
        out / (stem + "_bounds.csv"),
        "X r d j q_power Omega_constant cover_constant distance_upper radius_upper total_upper",
        audit,
    )
    write(
        out / (stem + "_ranges.csv"),
        "X r d start stop added first_q last_q max_total_upper first_excluded_q next_radius_upper",
        ranges,
    )
    stop = max(t[4] for t in ranges)
    print(
        model,
        r,
        "orders",
        Counter(t[4] for t in ranges),
        "new rows",
        len(result),
        flush=True,
    )
    return result, stop


def ceil_up(x):
    """Decimal upper bound using six significant digits, without binary conversion."""
    if x.is_zero():
        return "0"
    y = x.upper()
    e = int(y.log_base(10).floor().unique_fmpz()) - 5
    m = int((y / arb(10) ** e).upper().ceil().unique_fmpz())
    assert 0 <= m <= 1000001
    return f"{m}e{e}"


def linear_maps(k, r, depth, bands, known):
    if r == 4:
        from response import maps

        first = maps(k, r, known, depth)[:3]
        assert first == maps(k, r, known, depth, variant=1)[:3]
        return first
    assert r == 5
    from next_two import compute
    from unequal import lattice11

    lattice11.select_alternate(True)
    first = compute(k, depth, library=bands)[:4]
    lattice11.select_alternate(False)
    assert first == compute(k, depth, library=bands)[:4]
    return first


def linear(k, r, src, out, result, depth, bands):
    from export import found, label

    tic = perf_counter()
    model = name(k)
    given = found(k)
    stem = f"{model}_r{r}_"
    old = read(src / (stem + f"first{start(r)}.csv")) + read(
        src / (stem + "extended.csv")
    )
    R = {key(t)[1:]: t for t in old}
    header = list(old[0])
    fields = header[9:]
    target, *response = linear_maps(k, r, depth, bands, given)
    print(
        model,
        r,
        "both gauges",
        len(target),
        "targets",
        round(perf_counter() - tic, 2),
        flush=True,
    )
    added = []
    tested = set()
    for u, *maps in zip(target, *response, strict=True):
        d, j = u
        if u not in result and u not in R:
            continue
        if u in result:
            n, c = result[u]
        else:
            n, c = int(R[u]["Omega_constant"]), F(R[u]["multicover"])
        coeff = {}
        for a, weights in enumerate(maps):
            for (x, y), v in weights.items():
                if v and (r - a, x, y) not in given:
                    coeff[label(r - a, x, y)] = integral(v)
        assert not coeff.keys() - set(fields)
        row = [model, r, d, (-d) % (k * r), j, lead(k, r, d) + j, n + c, c, n] + [
            coeff.get(z, 0) for z in fields
        ]
        if u in result:
            added.append(row)
        else:
            assert list(map(str, row)) == list(R[u].values()), u
            tested.add(u)
    assert len(added) == len(result)
    assert {u for u, t in R.items() if F(t["q_power"]) >= 0} <= tested
    write(
        out / (stem + "longer.csv"), header, sorted(added, key=lambda q: (q[2], q[4]))
    )
    print(model, r, "old checks", len(tested), "new terms", len(added), flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("k", type=int, choices=(2, 3, 5))
    p.add_argument("--r", type=int, nargs="+", default=[4, 5, 6], choices=(4, 5, 6))
    p.add_argument("--bounds-only", action="store_true")
    p.add_argument("--dest", type=Path)
    p.add_argument("--bands", default="bands.dll")
    a = p.parse_args()
    ctx.prec = 1320
    errors = {}
    src = locate(name(a.k))
    out = src if not a.dest else a.dest / name(a.k)
    for r in range(4, max(a.r) + 1):
        B = bound(a.k, r, errors)
        if r in a.r:
            result, depth = recover(a.k, r, src, out, B)
            if not a.bounds_only:
                if r < 6:
                    linear(a.k, r, src, out, result, depth, a.bands)
                else:
                    from longer_six import quadratic

                    quadratic(a.k, src, out, result, depth)


if __name__ == "__main__":
    main()
