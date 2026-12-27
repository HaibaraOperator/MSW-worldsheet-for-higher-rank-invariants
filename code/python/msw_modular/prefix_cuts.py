"""Support tests beyond the first-term growth bound. See PREFIX_CUTS.md."""

import argparse
from collections import Counter, defaultdict
from pathlib import Path

# isort: off
from common import name, read, write
from cubic_cap import emit
from cubic_cap_height import equality
from dual_curves import flag, lin_value
from incidence import P
from lift import m, tail
from minimal_surface import avoid, semistable
from near_quadric import exclude, quadratic_limit
from neutral_frames import factors
from prefix_height import kernel
from projection import projection_test
from projection_height import possible
from quadric_cuts import HEADERS, nested
from quadric_cuts_height import cubic, entered, onset, relations, sharpen, small
from quadric_line import coefficient
from quadric_line_height import quartic
from restricted import folder
from surface_flags import reverse

COLUMNS = HEADERS | {
    "prefix": "X degree loss a trial slack rank_degree direction blocks prefix_rank admissible",
    "growth": "X degree loss a trial weighted unweighted step width invariant_rank",
    "kernel": "X degree loss split_degree min_residual required gain semistable_bound rejected",
}


def refine(k, n, v, b, x, q, right, log):
    """A plane quotient over a residual cubic with very small gain."""
    if k != 5 or b != 3 or not 15 < x <= 17:
        return None
    e = q - 1
    required = v - x - right
    if required != semistable(k, x, b) or required != avoid(k, x, b, e):
        return None
    # The only possible unstable split below charge 18 has quotient
    # degree 1 or 2. Test both orientations before using semistability.
    for c in (1, 2):
        for z in range(1, x):
            if 3 * (z + k) >= c * x:
                continue
            left = avoid(k, z, c, max(-1, e - x + z))
            upper = avoid(k, x - z, b - c, max(-1, e - z))
            if left + (b - c) * z + upper >= required:
                return None
    g = x - b * k
    assert 2 * g < k * b and g < q and small(k, b, 1, g)
    ok, count = possible(
        k, b, x, 1, required, rank_three=True, commuting=True, unit=True
    )
    if ok:
        return None
    log.append((name(k), n, P(k, n) - v, x, q, required, g, semistable(k, x, b), count))
    return required - 1


def support(k, n, i, logs, *, linked=False, extra_test=None, kernel_bound=None):
    v = P(k, n) - i
    e = (n - k - 1) // 2
    xs = entered(k, n, i)
    x = max(xs)
    assert 0 in xs and n >= 6 * k and 2 * e < n - k
    if n - 2 * x <= 4 * k or k + 2 * x > e or x > 5:
        return "overlap", 0
    if 10 * n - m(k, 10) + tail(k, n, 11, n) >= v:
        return "Hilbert", 0
    assert all(reverse(k, n, j, e, ideal=True) for j in range(onset(k, n, 0)))
    q = quadratic_limit(n, v, k, e, x)
    first = 3
    if i == cubic(k, n):
        assert linked or (k == 5 and n in (32, 33))
        if not linked:
            equality(k, n, v, e, q, logs["splits"])
            assert x == n - 6 * k and x < q and small(k, 3, 2, x) and 2 * x < 3 * k
            assert v == 15 * k + 2 * x + P(k, x) and not projection_test(k, 3, x, 0)
        first = 4
    else:
        assert not linked and i < cubic(k, n)

    def old(k, n, v, b):
        return quartic(k, n, v, b, logs["quartics"])

    def check(k, n, a, v, b, one_only):
        def smaller(g, cut, original):
            if kernel_bound and a == 4:
                cap = kernel_bound(k, n, v, 3, g, cut + 1, k * a * (a + 1) // 2, logs)
                if cap is not None:
                    return max(
                        cap, avoid(k, g, a, cut), a * g - m(k, a) + tail(k, g, a + 1, g)
                    )
            if (k, n, a, i) != (5, 37, 4, 57):
                return original
            assert g == 17 and cut == 4 and original == 29
            bound = refine(k, n, v, 3, g, cut + 1, 50, logs["kernel"])
            assert bound == 28
            return max(
                bound, avoid(k, g, a, cut), a * g - m(k, a) + tail(k, g, a + 1, g)
            )

        return sharpen(
            k,
            n,
            a,
            v,
            b,
            one_only,
            q,
            logs["sections"],
            weighted=True,
            full_upper=smaller,
        )

    def prune(k, a, n, h, w):
        if relations(k, a, n, h, w, logs["layers"], i):
            return True
        if kernel(k, a, n, h, w, logs, i):
            return True
        return extra_test is not None and extra_test(k, a, n, h, w, logs, i)

    def improve(k, n, v, b, x, q, right):
        if kernel_bound:
            cap = kernel_bound(k, n, v, b, x, q, right, logs)
            if cap is not None:
                return cap
        return refine(k, n, v, b, x, q, right, logs["kernel"])

    for a in range(first, 11):
        if not exclude(
            n,
            v,
            a,
            logs["splits"],
            logs["profiles"],
            k=k,
            e=e,
            through=x,
            quartic=old,
            kernel=prune,
            section_test=check,
            refine=improve,
        ):
            return "first_" + str(a), q
    return "passed", q


def weights(k, n, i, terms, flags, *, limit=None):
    X = name(k)
    xs = entered(k, n, i)
    if limit is not None:
        xs = tuple(x for x in xs if x <= limit)
    e = (n - k - 1) // 2
    flag(k, n, i, e)
    row = Counter()
    for x in xs:
        f = onset(k, n, x)
        for c in range(i - f + 1):
            l = i - f - c
            if l and not x:
                continue
            value, rec = coefficient(k, n, x, c, limit=max(xs))
            row[x, l] += value
            terms.append((X, n, i, l, *rec))
    for item in nested(k, n, i):
        assert item[0] in xs
        flags.append((X, n, i, *item))
    return row


def tables(out, stem, logs, terms, flags):
    for tag, rows in logs.items():
        if rows:
            write(out / f"{stem}_{tag}.csv", COLUMNS[tag], rows)
    write(
        out / f"{stem}_weights.csv",
        "X degree loss residual_loss x onset c d grade width index projective primitive pairs coefficient",
        terms,
    )
    write(
        out / f"{stem}_nested.csv",
        "X degree loss x w z onset outer_loss inner_loss residual_loss outer inner coefficient",
        flags,
    )


def compare(k, src, out, stem, candidates, gv):
    geom = emit(k, src, out, candidates, False, stem=stem)
    if not gv:
        return
    known = factors(k, src, True)
    numeric = emit(k, src, out, candidates, True, stem=stem)
    series = {
        (int(t["degree"]), int(t["loss"])): int(t["B"])
        for t in read(src / "dual_gv_curves.csv")
        if t["status"] == "series"
    }
    checks = []
    for z, row in geom.items():
        value = lin_value(row, known)
        assert numeric[z].get(None, 0) == value
        if z in series:
            assert known[z] == value == series[z]
            checks.append((name(k), *z, value, series[z], 0))
    write(out / f"{stem}_checks.csv", "X degree loss formula series difference", checks)
    print(
        name(k),
        stem,
        "evaluated",
        len(geom),
        "including",
        len(checks),
        "checks",
        flush=True,
    )


def run(k, dest, gv):
    X = name(k)
    src = folder(X)
    out = src if dest is None else dest / X
    out.mkdir(exist_ok=True, parents=True)
    logs = defaultdict(list)
    terms, flags, summary = [], [], []
    candidates = {}
    for row in read(src / "quadric_cuts_limits.csv"):
        n = int(row["degree"])
        if (k, n) not in ((5, 32), (5, 33)) and (
            not row["reason"].startswith("first_") or n > 9 * k + 2
        ):
            continue
        if k == 5 and n > 44:
            continue
        end = cubic(k, n) + int(k == 5 and n in (32, 33))
        for i in range(int(row["stop_loss"]), end):
            local = defaultdict(list)
            why, q = support(k, n, i, local)
            e = (n - k - 1) // 2
            xs = " ".join(map(str, entered(k, n, i)))
            summary.append((X, n, i, P(k, n) - i, e, q, xs, why, len(local["prefix"])))
            print(*summary[-1], flush=True)
            if why != "passed":
                break
            for tag, rows in local.items():
                logs[tag].extend(rows)
            w = weights(k, n, i, terms, flags)
            candidates[n, i] = e, w, 0, why
    write(
        out / "prefix_cuts_height.csv",
        "X degree loss genus_minus_one plane_cut min_residual residuals status profiles",
        summary,
    )
    tables(out, "prefix_cuts", logs, terms, flags)
    compare(k, src, out, "prefix_cuts", candidates, gv)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--k", type=int, nargs="+", choices=[3, 5], default=[3, 5])
    p.add_argument("--dest", type=Path)
    p.add_argument("--gv", action="store_true")
    args = p.parse_args()
    for k in args.k:
        run(k, args.dest, args.gv)
