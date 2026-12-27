"""Extra X5 curve coefficients below the first positive residual. See NEAR_QUADRIC.md."""

import argparse
from functools import cache
from math import ceil
from pathlib import Path

from charged import load
from common import F, name, read, write
from dual_curves import hyp, lin_sum
from incidence import P
from lift import m, tail
from minimal_surface import avoid, sections, semistable
from projection_height import no_section, possible
from quadric_frames import residual_cost, section, top
from restricted import folder
from shared import curve
from surface_flags import reverse

K = 5


@cache
def quadratic_limit(n, v, k=K, e=None, through=0):
    """First positive residual which our bound on a quadric cut cannot exclude."""
    if e is None:
        e = (n - k - 1) // 2
    for t in range(through + 1, e + 1):
        cap = P(k, t) + 2 * t + avoid(k, n - t, 2, e - t)
        if cap >= v:
            return t
    return e + 1


def splits(n, a, v, detail, k, e, through, refine=None, *, first_piece=None):
    q = quadratic_limit(n, v, k, e, through)
    for b in range(1, a):
        c = a - b
        for x in range(1, ceil(F(b * n, a) - F(k * b * c, 2))):
            left = avoid(k, x, b, max(-1, e - n + x))
            right = avoid(k, n - x, c, max(-1, e - x))
            if first_piece is not None:
                upper = min(left, semistable(k, x, b))
                if upper < left and left + c * x + right >= v:
                    first_piece.append(
                        (name(k), n, P(k, n) - v, a, b, x, left, upper, right, v)
                    )
                left = upper
            start = left + c * x + right
            if start < v:
                continue
            upper = ""
            if c == 1:
                # Compose the quotient plane with each plane on the kernel.
                method = "two_planes"
                if x >= q:
                    upper = min(left, avoid(k, x, b, q - 1)) + c * x + right
            elif c == 2 and x < q:
                method = "quadric"
            elif (
                c >= 3
                and e - x >= 0
                and exclude(
                    n - x,
                    v - left - c * x,
                    c,
                    [],
                    [],
                    k=k,
                    e=e - x,
                    through=max(0, through - x),
                    split_test=(
                        None
                        if first_piece is None
                        else lambda *args: splits(*args, first_piece=first_piece)
                    ),
                )
            ):
                # Subtract the kernel degree from both inherited cutoffs.
                # Both its degree and its first equation degree are smaller.
                method = "repeat"
            else:
                return False
            if c == 1 and upper != "" and upper >= v and refine is not None:
                cap = refine(k, n, v, b, x, q, right)
                if cap is not None:
                    upper = min(upper, cap + x + right)
                    method = "cubic_kernel"
            detail.append(
                (name(k), n, P(k, n) - v, a, b, c, x, start, q, method, upper)
            )
            if upper != "" and upper >= v:
                return False
    return True


def exclude(
    n,
    v,
    a,
    detail,
    planes,
    *,
    k=K,
    e=None,
    through=0,
    quartic=None,
    kernel=None,
    section_test=None,
    refine=None,
    split_test=None,
):
    if e is None:
        e = (n - k - 1) // 2
    if avoid(k, n, a, e) < v:
        return True
    if not (split_test or splits)(n, a, v, detail, k, e, through, refine):
        return False
    if semistable(k, n, a) < v:
        return True
    b = next(s for s in range(1, a + 5) if no_section(k, a, n, v, s))
    one_only = False
    if a == 4 and quartic is not None and b > 1:
        b, one_only = quartic(k, n, v, b)
    if section_test is not None and b > 1:
        b, one_only = section_test(k, n, a, v, b, one_only)
    upper = semistable(k, n, a)
    if b == 1:
        upper = min(
            upper,
            (a - 1) * n - m(k, a - 1) - m(k, 1) + sections(k, a, n, no_section_twist=1),
        )
        if upper < v:
            planes.append((name(k), n, P(k, n) - v, a, b, upper, "sections", ""))
            return True
    if a > 6:
        return False
    ok, rejected = possible(
        k,
        a,
        n,
        b,
        v,
        rank_three=True,
        commuting=True,
        unit=True,
        one_only=one_only,
        kernel=kernel,
    )
    planes.append(
        (
            name(k),
            n,
            P(k, n) - v,
            a,
            b,
            upper,
            "one_section" if one_only else "profiles",
            rejected,
        )
    )
    return not ok


def limits(src, out):
    detail, planes, rows = [], [], []
    old = {
        int(t["degree"]): int(t["loss"])
        for tag in ["dual_curve_flags", "charged_height"]
        for t in read(src / (tag + ".csv"))
    }
    for n in range(34, 50):
        f = P(K, n) - top(K, n)
        end, res = residual_cost(K, n)
        e = (n - K - 1) // 2
        assert all(reverse(K, n, i, e, ideal=True) for i in range(f))
        for i in range(old[n] + 1, f + end):
            v = P(K, n) - i
            if 10 * n - m(K, 10) + tail(K, n, 11, n) >= v or not all(
                exclude(n, v, a, detail, planes) for a in range(3, 11)
            ):
                break
            assert 0 <= i - f < end
            z, record = section(K, n, i - f)
            rows.append((n, i, e, f, end, res, z, record))
            print("X5", n, i, "limit", quadratic_limit(n, v), flush=True)
    write(
        out / "near_quadric_splits.csv",
        "X degree loss a b c x original first_possible method upper",
        detail,
    )
    write(
        out / "near_quadric_profiles.csv",
        "X degree loss a twist upper method rejected",
        planes,
    )
    write(
        out / "near_quadric_sections.csv",
        "X degree quadric_loss extra_loss d grade width index projective x pair_grade primitive pairs correction",
        (t[-1] for t in rows),
    )
    return rows


def emit(src, out, rows, gv):
    label = "near_quadric_gv" if gv else "near_quadric"
    _, rules = load(K, src, gv)
    records, terms = [], []
    values = {}
    for n, i, e, f, end, res, z, _ in rows:
        assert (n, i) not in rules
        row = lin_sum([(1, hyp(K, n, i, e, rules)), (z, {None: 1})])
        rules[n, i] = row
        values[n, i] = row
        unknown = len(row.keys() - {None})
        if gv:
            assert unknown == 0
        records.append(
            (
                "X5",
                n,
                i,
                e,
                f,
                i - f,
                end,
                res,
                z,
                unknown,
                row.get(None, 0) if not unknown else "",
            )
        )
        for w, c in sorted(row.items(), key=lambda t: t[0] or (-1, -1)):
            if w is not None:
                assert w[0] <= e and w not in rules
            terms.append(("X5", n, i, curve(*w) if w else "", c))
    write(
        out / (label + ".csv"),
        "X degree loss residual quadric_loss extra_loss first_residual_loss residual_degree correction unresolved B",
        records,
    )
    write(out / (label + "_terms.csv"), "X degree loss factor coefficient", terms)
    return values


def run(dest, gv):
    src = folder("X5")
    out = src if dest is None else dest / "X5"
    rows = limits(src, out)
    result = emit(src, out, rows, False)
    if gv:
        from neutral_frames import factors

        numbers = factors(K, src, True)
        other = emit(src, out, rows, True)
        for u, row in result.items():
            val = sum(c * (numbers[w] if w else 1) for w, c in row.items())
            assert val == other[u].get(None, 0)
        print("X5 geometry and specialization agree", len(result), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--dest", type=Path)
    p.add_argument("--gv", action="store_true")
    args = p.parse_args()
    run(args.dest, args.gv)
