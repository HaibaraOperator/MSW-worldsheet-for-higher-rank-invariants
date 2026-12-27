"""Screen both polar branches before assigning a numerical or polynomial index. See TWIST.md."""

import argparse
from collections import Counter
from functools import cache
from math import floor
from pathlib import Path

# isort: off
from common import F, key, name, read, write
from incidence import P, support
from geometry import m
from lift import raw_maps
from dual_tests import strong
from hyperplane_rank2 import bound
from projection_height import better
from surface_test import negative, torsion
from twist_ideal import certificate, curve_cap
from twist_sections import section_tests
from twist_cubic import cubic, test_fields, prefix_fields
from restricted import folder


@cache
def ceiling(k, s, be, x, p, strict):
    w = torsion(k, s, be, p - x)
    if w is None:
        return None
    if not s:
        return curve_cap(k, x, be, strict)
    z = w + P(k, x)
    if s == 1 and be < -1:
        z = min(z, bound(k, be, x, p, strict))
    return z


def positive(k, r, d, i, t, v, L, R):
    c = r - t - v
    be = 1 - F(r, 2) + F(d, k * r)
    dual = -c - be
    assert R - L == k * c * (be + F(c, 2))
    target = support(k, r, d) - i + d - k * r * (r - 1) // 2
    assert target == support(k, r, k * r + d) - i - (r - 1) * d
    delta = (k * t * (be + F(t, 2))) % 1
    for j in range(floor(L - delta) + 1):
        p = j + delta
        q = p + R - L
        if q < 0:
            continue
        for x in range(floor(p) + 1):
            A = ceiling(k, t, be, x, p, True)
            if A is None:
                continue
            for y in range(floor(q) + 1):
                C = ceiling(k, v, dual, y, q, False)
                if C is None:
                    continue
                total = A + C + m(k, c) + c * (k * dual * v - q) + F(k * c * c * v, 2)
                assert total.denominator == 1
                yield p, q, x, y, A, C, int(total), target, target - int(total)


def inspect(k, proposal, out, include_gv=True, weighted=False):
    model = name(k)
    out.mkdir(exist_ok=True, parents=True)
    A = {key(t): t for t in read(proposal / "combined_polar.csv")}
    status = []
    cases = []
    one = []
    two = []
    sections = []
    cubics = []
    prefixes = []
    direct = []
    basic = []
    unresolved = set()
    independent = 0
    for u, row in A.items():
        r, d, j = u
        if not d or r < 4 or row["status"] not in ("polynomial", "numeric"):
            continue
        i = int(row["loss"])
        if i < 0:
            continue
        maps = [
            (t, r - s, L, R)
            for n, a, t, s, L, R in raw_maps(k, r, d, i, F(0))
            if n == 1 and a == -1
        ]
        if not maps:
            continue
        pre = model, r, d, j, i
        target = support(k, r, d) - i + d - k * r * (r - 1) // 2
        assert target == support(k, r, d + k * r) - i - (r - 1) * d
        if row["source"] == "main":
            independent += 1
            status.append(
                (*pre, row["source"], (r - 1) * d, target, len(maps), "independent")
            )
            continue
        for t, v, L, R in maps:
            head = (*pre, t, v)
            assert max(L, R) < 18 * k + 1 and t + v <= 2
            if t:
                found = list(positive(k, r, d, i, t, v, L, R))
                best = min(found, key=lambda z: z[-1]) if found else ("",) * 9
                direct.append((*head, L, R, len(found), *best))
                if found and best[-1] <= 0:
                    unresolved.add(u)
                continue
            if r == 4:
                terms = list(
                    negative(k, r, d, i, t, r - v, L, R, strong, bound, better)
                )
                stops = sum(z[0] == "block" for z in terms)
                if stops:
                    unresolved.add(u)
                basic.append((*head, L, R, len(terms), stops))
                continue
            h = 1 + F(r, 2) + F(d, k * r)
            e = k * r + d
            assert e == R - L + k * v * (h - F(v, 2))
            for x in range(floor(L) + 1):
                n = e + x
                if n < k * v * (h - F(v, 2)):
                    continue
                M = P(k, e) - (r - 1) * d - i + r * x - P(k, x)
                assert M == target - P(k, x) - m(k, r) + r * n
                gamma = {5: F(0), 3: F(2, 9), 2: F(1, 3)}[k] if weighted else F(0)
                b, q, f, S, why = certificate(k, n, h, M, v, gamma)
                one.extend((*head, x, *z) for z in f)
                two.extend((*head, x, *z) for z in S)
                s1 = max([z[-1] for z in f], default="")
                s2 = max([z[-1] for z in S], default="")
                if why == "rank_two" and not weighted:
                    proof = section_tests(k, n, M, b, q, S)
                    if proof:
                        sections.extend((*head, x, *item) for item in proof)
                        why = "sections"
                if why == "parameter" and not weighted and r == 5 and x == 0:
                    fixed = cubic(k, n, M, h)
                    if fixed:
                        record, parts = fixed
                        cubics.append((*head, x, *record))
                        prefixes.extend((*head, x, *item) for item in parts)
                        why = "cubic"
                cases.append(
                    (*head, x, L, R, n, h, M, gamma, b, q, len(f), s1, len(S), s2, why)
                )
                if why not in ("excluded", "sections", "cubic"):
                    unresolved.add(u)
        status.append(
            (
                *pre,
                row["source"],
                (r - 1) * d,
                target,
                len(maps),
                "review" if u in unresolved else "pass",
            )
        )
    h0 = "X r d j loss"
    head = h0 + " t v"
    write(
        out / "twist_audit.csv",
        h0 + " source loss_shift twisted_chi signatures outcome",
        status,
    )
    write(
        out / "twist_positive.csv",
        head + " L R trials p q x y A C maximum target gap",
        direct,
    )
    write(out / "twist_direct.csv", head + " L R trials unresolved", basic)
    write(
        out / "twist_ideal.csv",
        head + " x L R n h M gamma u Q rank_one max_one rank_two max_two result",
        cases,
    )
    write(
        out / "twist_one.csv", head + " x a b z torsion normalized quotient total", one
    )
    write(
        out / "twist_two.csv",
        head
        + " x ell m torsion quotient D H_T y method degree positive torsion_chi negative total",
        two,
    )
    if not weighted:
        write(out / "twist_cubic.csv", head + " x " + test_fields, cubics)
        write(out / "twist_filtration.csv", head + " x " + prefix_fields, prefixes)
        write(
            out / "twist_sections.csv",
            head
            + " x ell z kind needed split chi rank ch2 max_ch2 degree target upper",
            sections,
        )
    for suffix in ["", "_gv"] if include_gv else [""]:
        src = {key(t): t for t in read(proposal / f"combined{suffix}_polar.csv")}
        fields = list(next(iter(src.values())))
        assert all(
            src[u]["parameter"] and src[u]["status"] in ("numeric", "polynomial")
            for u in unresolved
        )
        write(
            out / f"twist{suffix}_review.csv",
            fields,
            [list(src[u].values()) for u in sorted(unresolved)],
        )
    print(
        model,
        Counter(t[-1] for t in status),
        len(one),
        len(two),
        independent,
        "independent",
        flush=True,
    )
    return unresolved


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--proposals", type=Path, required=True)
    p.add_argument("--dest", type=Path)
    p.add_argument("--k", type=int, nargs="+", choices=(2, 3, 5), default=(2, 3, 5))
    p.add_argument("--gv", action="store_true")
    p.add_argument(
        "--weighted",
        action="store_true",
        help="Test the published gamma in the rank-one comparison only",
    )
    args = p.parse_args()
    if args.weighted and not args.dest:
        p.error("Select a separate output directory for this diagnostic")
    for k in args.k:
        inspect(
            k,
            args.proposals / name(k),
            args.dest / name(k) if args.dest else folder(name(k)),
            args.gv,
            args.weighted,
        )
