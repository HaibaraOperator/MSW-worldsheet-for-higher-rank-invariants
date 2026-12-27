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
from lift import raw_maps, energy, first, tail
from restricted import folder
from bounds import refined_ch2
from projection import projection_test
from twist_ideal import euler
from section_axes import sections
from minimal_surface import semistable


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


def check_sections(k, u, q, n, z, proof):
    ell, degree, needed = integers(proof, "ell z needed")
    chi, N, a, g, upper = integers(proof, "chi rank degree target upper")
    c = ell % 2
    assert z["method"] == proof["kind"] == ("odd" if c else "even")
    assert integers(z, "ell degree positive") == (ell, degree, needed)
    assert integers(z, "m y torsion quotient") == (ell, 0, 0, 0)
    assert (
        chi
        == needed
        + m(k, ell // 2)
        + m(k, (ell + 1) // 2)
        + c * m(k, 1)
        - (ell + 1) // 2 * degree
    )
    if c:
        assert ell == 5 and chi > m(k, 1) + P(k, degree) - degree
    else:
        assert ell == 4 and chi == P(k, degree)
        assert all(chi > P(k, i) + P(k, degree - i) for i in range(1, degree))
        assert n + 2 * k - degree <= 2 * k * u
    alts = []
    for i in range((ell - 1) // 2 + 1):
        j = ell - i
        if j >= u or (u - j) ** 2 <= q:
            continue
        p = F(k, 2) * (i * i + j * j) - F(z["D"])
        for x in range(int(p) + 1):
            y = p - x
            if F(k * j * j, 2) - y > k * u * j - n:
                alts.append(P(k, x) + P(k, int(y)) + i * x + j * y - m(k, i) - m(k, j))
    assert str(max(alts, default="")) == proof["split"]
    assert all(v < needed for v in alts)
    assert N == 2 + chi + 2 * m(k, 1) + k * c - degree

    def h(r, d):
        return k * refined_ch2(k, r, d)

    bounds = [h(N, 2 + c)]
    if c:
        bounds.extend(h(i, 1) + h(N - i, 2) for i in range(1, N - 1))
        bounds.extend(
            h(i, 1) + h(j, 1) + h(N - i - j, 1)
            for i in range(1, N - 1)
            for j in range(1, N - i)
        )
    else:
        bounds.extend(h(i, 1) + h(N - i, 1) for i in range(2, N - 1))
    assert (
        max(bounds)
        == F(proof["max_ch2"])
        < F(proof["ch2"])
        == k + F(3 * k * c, 2) - degree
    )
    assert a == degree + k * (1 + c)
    assert g == chi + degree + k + (degree + 2 * k - m(k, 1)) * c
    if c:
        assert chi == floor(F(MODELS[k][1], 12) + F(2, 3 * k) * (F(k, 2) - degree) ** 2)

    def refined(d, t):
        # A degree-one residual cannot have first equation of degree two.
        best = semistable(k, d, t)
        for b in range(1, t):
            for x in range(1, ceil(F(b * d, t) - F(k * b * (t - b), 2))):
                if (x == 1 and b > 1) or (d - x == 1 and t - b > 1):
                    continue
                best = max(best, first(k, x, b) + (t - b) * x + first(k, d - x, t - b))
        return min(first(k, d, t), best)

    assert (
        upper
        == max(
            [refined(a, t) for t in range(2 + c, 11)]
            + [10 * a - m(k, 10) + tail(k, a, 11, a)]
        )
        < g
    )


def cubic_checks(k, n, M, record, parts):
    d = n - 5 * k
    b = F(1, 2) + F(d, 5 * k)
    g = -F(k, 2) - d
    U = M + m(k, 3) - 3 * n
    R = U + 1
    assert integers(record, "n M target rank") == (n, M, U, R)
    assert F(record["g"]) == g and F(record["b"]) == b
    assert integers(record, "torsion_max") == (m(k, 2) - 3,) and m(k, 2) - 3 < U
    for y in range(1 + floor(F(3 * d, 5))):
        assert 0 < k - d + y < k
        assert all(P(k, t) < t for t in range(1, k - d + y + 1))
        assert all(2 * P(k, t) < t for t in range(1, y + 1))

    def hn(r, H, lo, strict=False):
        for a in range(1, r + 1):
            v = F(a * a * k, 2)
            for z in range(ceil(v + a * lo), floor(v + a * H / r) + 1):
                h = z - v
                if strict and h == lo * a:
                    continue
                if a == r:
                    if h == H:
                        yield (a,), euler(k, a, z)
                    continue
                if h * r >= H * a:
                    continue
                for fs, C in hn(r - a, H - h, h / a, True):
                    yield (a, *fs), C + euler(k, a, z)

    bad = [chi for p, chi in hn(3, g, -b * k) if len(p) > 1]
    assert max(bad) == int(record["unstable"]) < U
    s = int(record["allowance"])
    assert s == euler(k, 3, 4 * k - d) - U >= 0
    assert all(not projection_test(k, 3, k - d, i) for i in range(s + 1))

    def top(n, deg):
        return k * refined_ch2(k, n, deg)

    assert top(R, 3) == F(record["semistable"]) < g
    for j in (1, 2):
        assert top(R, 3 - j) < F(record["torsion_" + str(j)]) == g + j * k * b
    z, G, C = integers(record, "last_min generated surface")
    assert z == R // 3 + 1 and z > G == m(k, 1) - 1 and z > C == sections(k, k)
    assert 0 < F(k, 2) - floor(F(3 * d, 5)) and -k * b > -F(k, 2) - 1
    assert all(top(t, 1) <= -F(k, 2) for t in range(z, R + 1))
    allowed = []
    for t in range(2 * R // 3 + 1, R):
        a = R - t
        cap = top(t, 2)
        for i in range(ceil(g - top(a, 1)), floor(cap) + 1):
            # Degree two has integral second Chern character.
            D = g - i
            assert D > max(-k * b, F(k, 2) - 2 * k * b)
            assert a <= 3
            for ell in range(3):
                if ell and a == 1:
                    continue
                w = 2 - ell
                for r, DK in (
                    [(1, 0)]
                    if ell == 0
                    else [(2, F(k * ell * ell, 2))]
                    + ([(3, top(2, -ell))] if a == 3 else [])
                ):
                    H = i + DK
                    if H < -b * w * k:
                        continue
                    if r == 3:
                        assert ell == 2 and DK == k and H == 0
                    if w:
                        assert not ell or H + b * k * w < 1
                        V = max(y for _, y in hn(w, H, -b * k))
                    else:
                        V = P(k, int(H)) - ell * int(H)
                    B = 0 if r == 1 else m(k, ell) if r == 2 else 2 * m(k, 1)
                    p = 0
                    while top(r + p + 1, 1) >= D:
                        p += 1
                        assert p < 10
                    total = p + B + V
                    assert total < U
                    allowed.append(
                        (a, D, i, ell, r, DK, w, H, p, B, V, total, U - total)
                    )
    assert len(parts) == len(allowed) == int(record["prefixes"])
    assert record["maximum"] == str(max((z[-2] for z in allowed), default=""))
    assert sorted(allowed) == sorted(
        tuple(
            F(t[col])
            for col in [
                "a",
                "D",
                "DT",
                "ell",
                "effective",
                "DK",
                "w",
                "C",
                "h2",
                "negative",
                "surface",
                "upper",
                "gap",
            ]
        )
        for t in parts
    )


def inspect(k, src):
    T = {key(t): t for t in read(src / "twist_audit.csv")}
    A = {key(t): t for t in read(src / "combined_polar.csv")}
    B = {key(t): t for t in read(src / "combined_gv_polar.csv")}
    W = {key(t) for t in T.values() if t["outcome"] == "review"}
    for rows in (A, B):
        frame = {u for u, z in rows.items() if z["source"] == "septic_frame"}
        assert W == frame | {
            u for u, z in rows.items() if z["source"] == "twist_review"
        }
        assert all(
            rows[u]["status"] == "input" and not rows[u]["Omega"] for u in W - frame
        )
        assert all(
            rows[u]["status"] == ("polynomial" if rows is A else "numeric")
            for u in frame
        )
        assert all(
            rows[u]["status"] in ("numeric", "polynomial") for u in T if u not in W
        )
    # Later sources record every twist in their own map tables. Match their
    # negative signatures here and recheck the inequalities in verify_paired.
    paired = {}
    for tag in ("paired_axes", "endpoint_axes"):
        series = src / f"{tag}_polar.csv"
        if not series.is_file():
            continue
        current = {key(t) for t in read(series) if t["status"] != "check"}
        assert not current.intersection(T) and not current.intersection(paired)
        paired.update({u: set() for u in current})
        for t in read(src / f"{tag}_maps.csv"):
            u = key(t)
            if u in current and t["a"] == "-1":
                paired[u].add((int(t["t"]), int(t["v"]), F(t["L"]), F(t["R"])))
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
        if u in paired:
            assert paired[u] == set(hits)
            continue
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
    section_proofs = {
        trial(row, "t v x"): row for row in read(src / "twist_sections.csv")
    }
    cubes = {trial(t, "t v x"): t for t in read(src / "twist_cubic.csv")}
    parts = defaultdict(list)
    for row in read(src / "twist_filtration.csv"):
        parts[trial(row, "t v x")].append(row)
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
        if row["result"] == "cubic":
            assert r == 5 and not x and not f and not s and q <= (u % 1) * (-u % 1)
            cubic_checks(k, n, M, cubes.pop(uid), parts.pop(uid, []))
            continue
        if row["result"] not in ("excluded", "sections"):
            bad.add(key(row))
        if row["result"] == "parameter":
            assert not f and not s and q <= (u % 1) * (-u % 1)
            continue
        cases += 1
        assert v < u < h and 2 * n * u < 3 * M and q > (u % 1) * (-u % 1)
        assert (max(maxima, default=-(10**8)) >= M) == (row["result"] != "excluded")
        if row["result"] == "sections":
            assert all(int(z["total"]) < M for z in f)
            (hit,) = (z for z in s if int(z["total"]) >= M)
            assert int(hit["total"]) == M
            check_sections(k, u, q, n, hit, section_proofs.pop(uid))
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
    assert not parts and not cubes
    assert not required and not direct and not other and not section_proofs and bad == W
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
        "before cubic frames",
        flush=True,
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--dest", type=Path)
    ap.add_argument("--k", type=int, nargs="+", choices=(2, 3, 5), default=(2, 3, 5))
    args = ap.parse_args()
    for k in args.k:
        inspect(k, folder(name(k)) if args.dest is None else args.dest / name(k))
