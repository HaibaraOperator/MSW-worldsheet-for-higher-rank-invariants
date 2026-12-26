"""A larger hyperplane slice in the equal-degree neutral tests. See NEUTRAL_CUTS.md."""

import argparse
from pathlib import Path

# isort: off
from common import read, write, name, key, lead, covers
from incidence import P, sign, points, support, MODELS
from geometry import m
from dual_tests import inspect, limit
from lift import tail
from near_quadric import exclude
from projection_height import first_layers
from neutral_frames import solve, factors
from shared import terms
from quadric_frames import top, residual_cost, section
from surface_flags import reverse
from restricted import folder


def rigid(k, a, n, h, slack, log):
    """The invariant kernel has slope zero. See NEUTRAL_CUTS.md."""
    if (k, a, n) != (5, 4, 30) or h[:2] != ((6, 0), (3, -3)):
        return False
    layers = list(first_layers(a, n, h))
    if not layers or any(t[1:3] != (2, 3) for t in layers):
        return False
    for t in layers:
        log.append(
            (
                name(k),
                a,
                n,
                slack,
                " ".join(f"{q}/{p}" for q, p in h),
                " ".join(map(str, t)),
                5,
                0,
                -2,
            )
        )
    return True


def height(k, n, i, log):
    v = P(k, n) - i
    if 10 * n - m(k, 10) + tail(k, n, 11, n) >= v:
        return "tail", (), ()
    split, plane = [], []

    def kernel(k, a, n, h, slack):
        return rigid(k, a, n, h, slack, log)

    for a in range(3, 11):
        if not exclude(n, v, a, split, plane, k=k, through=0, kernel=kernel):
            return f"minimal_{a}", split, plane
    return "ok", split, plane


def explore(k, src, out):
    model = name(k)
    log = []
    stops, maps, terms2, splits, profiles, results, previous = (
        [],
        [],
        [],
        [],
        [],
        [],
        [],
    )
    for t in read(src / "neutral_limits.csv"):
        r = int(t["r"])
        if r < 6:
            continue
        n = k * r
        f = P(k, n) - top(k, n)
        assert f == int(t["first_quadric"])
        stop = f + residual_cost(k, n)[0]
        first = int(t["stop_j"])
        if first >= stop:
            continue
        h = limit(k, r, 0)
        assert all(reverse(k, n, i, h, ideal=True) for i in range(f))
        reason = "positive_residual"
        left = first
        for i in range(first - 1, stop):
            E, cert, why = inspect(k, r, 0, i, quadric_neutral=True, either_slice=True)
            if why != "ok":
                assert i >= first, (model, r, i, why)
                reason = why
                break
            why, split, plane = height(k, n, i, log)
            if why != "ok":
                assert i >= first, (model, r, i, why)
                reason = why
                break
            splits.extend(split)
            profiles.extend(plane)
            assert i + lead(k, r, 0) < 0 and not list(covers(k, r, 0, i))
            for item in cert:
                maps.append((model, r, i, *item))
            for _, x, y, c, _ in E:
                assert x == y and x <= h
            vals = []
            for c in range(i - f + 1):
                value, rec = section(k, n, c)
                vals.append(value)
                if c == i - f:
                    terms2.append(rec)
            w = support(k, r, n) - i
            assert w > 0
            add = (
                sign(w + i - 1)
                * w
                * sum(z * points(MODELS[k][2], i - f - c) for c, z in enumerate(vals))
            )
            row = (r, i, f, E, w, add, tuple(vals))
            if i < first:
                previous.append(row)
            else:
                left = i + 1
                results.append(row)
        stops.append((model, r, f, first, left, stop, reason))
    write(
        out / "neutral_cuts_limits.csv",
        "X r first_quadric first_j stop_j first_residual reason",
        stops,
    )
    write(
        out / "neutral_cuts_tests.csv",
        "X r j type x y first_loss slack residual bound",
        maps,
    )
    write(
        out / "neutral_cuts_sections.csv",
        "X degree ground_loss extra_loss folded_degree grade width rank_two projective primitive_degree pair_loss primitive_frames pairs total",
        terms2,
    )
    write(
        out / "neutral_cuts_splits.csv",
        "X degree loss a b c x original first_possible method upper",
        splits,
    )
    write(
        out / "neutral_cuts_profiles.csv",
        "X degree loss a twist upper method rejected",
        profiles,
    )
    if k == 5:
        assert len(log) == 7 and len({t[4] for t in log}) == 6
        write(
            out / "neutral_cuts_kernels.csv",
            "X surface degree slack rank_degree growth kernel_rank kernel_slope surface_slope",
            log,
        )
    return previous, results


def check(k, src, previous, gv):
    B = factors(k, src, gv)
    suffix = "_gv" if gv else ""
    before = {key(t): t for t in read(src / f"neutral{suffix}_polar.csv")}
    expected = {}
    if not gv:
        for t in read(src / "neutral_terms.csv"):
            mon = tuple(
                tuple(map(int, v.split("_")[1:])) for v in (t["left"], t["right"]) if v
            )
            expected.setdefault(key(t), {})[mon] = int(t["coefficient"])
    for r, i, f, E, w, add, vals in previous:
        u = r, 0, i
        t = before[u]
        assert int(t["extra_bar_Omega"]) == add
        p = terms(k, r, 0, i, E, B)
        p[()] = p.get((), 0) + add
        if gv:
            assert p.get((), 0) == int(t["Omega"]) and not any(p)
        else:
            assert {z: v for z, v in p.items() if v} == expected.get(u, {})
    print(name(k), "old endpoints", len(previous), suffix, flush=True)


def degree_30(src, out, rows, gv):
    """Use the same verified quadric sections in the charged equations."""
    from charged import load
    from dual_curves import hyp, lin_sum
    from shared import curve

    _, rules = load(5, src, gv)
    label = "neutral_cuts_height" + ("_gv" if gv else "")
    data = []
    for r, i, f, E, w, add, vals in rows:
        if r != 6:
            continue
        n = 30
        h = limit(5, r, 0)
        row = lin_sum([(1, hyp(5, n, i, h, rules)), (vals[-1], {None: 1})])
        if gv:
            assert rules[n, i] == row and not row.keys() - {None}
        else:
            assert (n, i) not in rules
        for a, t in sorted(row.items(), key=lambda v: v[0] or (-1, -1)):
            data.append(("X5", n, i, curve(*a) if a else "", t))
    assert {x[2] for x in data} == {32, 33, 34}
    write(out / f"{label}_terms.csv", "X degree loss factor coefficient", data)


def run(k, dest, gv):
    src = folder(name(k))
    out = src if dest is None else dest / name(k)
    previous, rows = explore(k, src, out)
    if k == 5:
        degree_30(src, out, rows, False)
    check(k, src, previous, False)
    eq = solve(k, src, out, rows, False, prefix="neutral_cuts")
    if gv:
        if k == 5:
            degree_30(src, out, rows, True)
        check(k, src, previous, True)
        solve(k, src, out, rows, True, eq, prefix="neutral_cuts")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--k", type=int, nargs="+", choices=(3, 5), default=[3, 5])
    p.add_argument("--dest", type=Path)
    p.add_argument("--gv", action="store_true")
    args = p.parse_args()
    for k in args.k:
        run(k, args.dest, args.gv)
