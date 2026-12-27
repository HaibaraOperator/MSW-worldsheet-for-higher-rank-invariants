"""Cross-check the current polar axes against the negative-twist ledgers."""

import argparse
from collections import defaultdict
from functools import cache
from math import ceil, floor
from pathlib import Path

# isort: off
from common import F, read, name, key
from incidence import P, support, start
from geometry import m, MODELS
from lift import raw_maps, energy
from restricted import folder
from bounds import refined_ch2


def integers(t, names):
    return tuple(int(t[a]) for a in names.split())


@cache
def sorted_cap(k, g, a, h, u, last):
    # Enumerate nonincreasing slopes directly.
    if not a:
        return 0 if not g else -(10**8)
    best = -(10**8)
    for j in range(1, a + 1):
        lo = ceil(j * (-h * k - F(k, 2)))
        hi = floor(j * (min(last, -u * k) - F(k, 2)))
        if a == j:
            lo = max(lo, ceil(g - F(j * k, 2)))
            hi = min(hi, floor(g - F(j * k, 2)))
        for z in range(lo, hi + 1):
            x = z + F(j * k, 2)
            e = (
                F(k * j**3, 24)
                + F(MODELS[k][1] * j, 12)
                + x * x / (2 * k * j)
                - energy(k, j, int(x + F(k * j * j, 2)))
            )
            best = max(best, e + sorted_cap(k, g - x, a - j, h, u, x / j))
    return best


def trial(t, U):
    return (*key(t), *integers(t, U))


def inspect(k, src):
    T = {key(t): t for t in read(src / "twist_audit.csv")}
    A = {key(t): t for t in read(src / "combined_polar.csv")}
    B = {key(t): t for t in read(src / "combined_gv_polar.csv")}
    W = {key(t) for t in T.values() if t["outcome"] == "review"}
    for rows in (A, B):
        assert W == {u for u, z in rows.items() if z["source"] == "twist_review"}
        assert all(rows[u]["status"] == "input" and not rows[u]["Omega"] for u in W)
        assert all(
            rows[u]["status"] in ("numeric", "polynomial") for u in T if u not in W
        )
    required = {}
    slots = set()
    for u, row in A.items():
        r, d, _j = u
        if (
            r < 4
            or not d
            or (u not in W and row["status"] not in ("numeric", "polynomial"))
        ):
            continue
        i = int(row["loss"])
        if i < 0:
            continue
        hits = [
            (t, r - s, L, R)
            for n, a, t, s, L, R in raw_maps(k, r, d, i, F(0))
            if (n, a) == (1, -1)
        ]
        if not hits:
            continue
        slots.add(u)
        mark = T[u]
        change, target, number = integers(mark, "loss_shift twisted_chi signatures")
        assert change == int(start(k, r, d) - start(k, r, d + k * r)) == (r - 1) * d
        assert (
            target
            == support(k, r, d) - i + d - k * r * (r - 1) // 2
            == support(k, r, d + k * r) - i - change
        )
        assert number == len(hits)
        if mark["outcome"] == "independent":
            assert row["source"] == "main"
            continue
        for t, v, L, R in hits:
            for x in range(floor(L) + 1 if not t and r > 4 else 1):
                required[(*u, t, v, x)] = (L, R, target)
    assert slots == T.keys()
    for file in ("twist_positive", "twist_direct"):
        for row in read(src / (file + ".csv")):
            L, R, target = required.pop((*trial(row, "t v"), 0))
            assert (L, R) == (F(row["L"]), F(row["R"]))
            if file == "twist_direct":
                assert not int(row["unresolved"])
            elif int(row["trials"]):
                assert (
                    target
                    == int(row["target"])
                    == int(row["maximum"]) + int(row["gap"])
                )
                assert int(row["gap"]) > 0
    direct = defaultdict(list)
    other = defaultdict(list)
    for row in read(src / "twist_one.csv"):
        direct[trial(row, "t v x")].append(row)
    for row in read(src / "twist_two.csv"):
        other[trial(row, "t v x")].append(row)
    bad = set()
    one = two = cases = 0
    for row in read(src / "twist_ideal.csv"):
        uid = trial(row, "t v x")
        L, R, target = required.pop(uid)
        r, d, _j, t, v, x = uid
        n, M = integers(row, "n M")
        h, u, q = map(F, (row["h"], row["u"], row["Q"]))
        assert (L, R) == (F(row["L"]), F(row["R"]))
        assert n == k * r + d + x and M == target - P(k, x) - m(k, r) + r * n
        assert h == 1 + F(r, 2) + F(d, k * r) and q == u * u - F(2 * n, k)
        assert n - k * v * (h - F(v, 2)) == R - L + x >= 0
        f, s = direct.pop(uid, []), other.pop(uid, [])
        assert (len(f), len(s)) == integers(row, "rank_one rank_two")
        maxima = []
        for group, head in ((f, "max_one"), (s, "max_two")):
            maximum = max((int(t["total"]) for t in group), default="")
            assert str(maximum) == row[head]
            if maximum != "":
                maxima.append(maximum)
        if row["result"] != "excluded":
            bad.add(key(row))
        if row["result"] == "parameter":
            assert not f and not s and q <= (u % 1) * (-u % 1)
            continue
        cases += 1
        assert v < u < h and 2 * n * u < 3 * M and q > (u % 1) * (-u % 1)
        assert (max(maxima, default=-(10**8)) >= M) == (row["result"] != "excluded")
        for z in f:
            one += 1
            a, b, w, e, C, D, value = integers(
                z, "a b z torsion normalized quotient total"
            )
            assert z["x"] == row["x"] and b + w == n and u > a + e >= v
            assert (u - a - e) ** 2 > q and k * a * (u - F(a, 2)) < b <= k * a * (
                h - F(a, 2)
            )
            assert value == C + D + a * w - m(k, a)
            assert D >= sorted_cap(k, -b - F(k * a * a, 2), a, h, u, -k * u)
        for z in s:
            two += 1
            l, b, jt, deg, y, a, c, Y, Z, V = integers(
                z, "ell m torsion quotient y degree positive torsion_chi negative total"
            )
            assert jt == 0 and Y == 0 and l - b == deg and deg in (0, 1)
            assert (
                2 * u > l and (2 * u - l) ** 2 > 4 * q and b > u and (b - u) ** 2 >= q
            )
            H = F(z["D"])
            assert H > k * u * l - 2 * n
            if z["method"] == "odd":
                assert (
                    l == 5 and H == F(13 * k, 2) - a and H <= k * refined_ch2(k, 2, -5)
                )
                assert c <= floor(
                    F(MODELS[k][1], 12) + F(2, 3 * k) * (F(k, 2) - a) ** 2
                ) + 3 * a - m(k, 1) - m(k, 2) - m(k, 3)
            else:
                assert z["method"] == "even" and l in (4, 6)
                assert H == k * (l // 2) ** 2 - a and c == P(k, a) + (
                    l // 2
                ) * a - 2 * m(k, l // 2)
            d2 = F(k * b * b, 2) - n - H - y
            if deg:
                assert d2 >= -k * h
                primitive = (
                    m(k, 1)
                    + d2 * d2 / (2 * k)
                    - F(k, 8)
                    - energy(k, 1, int(d2 + F(k, 2)))
                )
            else:
                assert not d2
                primitive = 0
            assert Z == m(k, b) + P(k, y) - b * y + primitive and c + Z == V
    assert not required and not direct and not other and bad == W
    print(
        name(k),
        len(slots),
        "slots",
        cases,
        "fixed parameters",
        one,
        "line trials",
        two,
        "rank-two trials",
        len(W),
        "review",
        flush=True,
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--dest", type=Path)
    ap.add_argument("--k", type=int, nargs="+", choices=(2, 3, 5), default=(2, 3, 5))
    args = ap.parse_args()
    for k in args.k:
        inspect(k, folder(name(k)) if args.dest is None else args.dest / name(k))
