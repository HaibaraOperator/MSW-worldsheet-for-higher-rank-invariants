"""Conditional rank-seven cubic/quartic degree test and matrix boundary. See SEPTIC.md."""

import argparse
from math import ceil, comb, floor
from pathlib import Path

# isort: off
from common import F, key, name, read, write
from incidence import P
from geometry import MODELS, m, sign, start
from lift import raw_maps, first, tail
from projection import projection_test
from restricted import folder
from twist_ideal import certificate
from twist_second import two, split
from twist_sections import extensions


def maps(k, src, uid):
    r, d, j = uid
    mark = j - floor(start(k, 7, d)) - 6 * k
    assert (r, d) == (7, 2 * k) and mark in range(1 + (k == 5))
    loss = 6 * k + mark
    sig = raw_maps(k, 7, d, loss, F(0))
    assert sig and all(N == 1 and a in (-1, 0, 1) for N, a, *_ in sig)
    charges = {a: [] for a in (0, 1)}
    for _, a, t, s, L, R in sig:
        if a == 0 and not t:
            charges[0].append(floor(L))
        elif a >= 0:
            assert s == 7 and (a, t) in ((0, 1), (1, 0))
            charges[1].append(floor(R))
    limits = [max(charges[a]) for a in (0, 1)]
    for a, e in enumerate(limits):
        assert e < (4 - a) * k
        assert all(2 * P(k, w) < (5 - a) * w for w in range(1, e + 1))
    # At the third twist the projected neutral cubic can have at most one mark.
    assert all(not projection_test(k, 3, 0, l) for l in range(mark + 1))
    assert extensions(k, 2 + 2 * m(k, 1), 2, F(1)) < k
    assert (
        max(
            [first(k, k, jj) for jj in range(2, 11)]
            + [10 * k - m(k, 10) + tail(k, k, 11, k)]
        )
        < k
    )
    h = F(67, 14)
    M = 27 * k - mark
    n = 9 * k
    # The rank-one bound can stop early. Explicitly continue through rank two.
    for v in range(3):
        u, q, one, _, why = certificate(k, n, h, M, v)
        assert why == "rank_one" and 25 * q >= u * u
        (top,) = (t for t in one if t[-1] >= M)
        assert top == (3, n, 0, 0, 0, m(k, 6) - m(k, 3), 27 * k)
        assert u > 3 and (u - 3) ** 2 > q and 2 * k * (F(9, 2) - u) < 1
        lm = [
            (l, b)
            for l in range(floor(u) + 1, ceil(2 * u))
            if (2 * u - l) ** 2 > 4 * q
            for b in range(floor(u) + 1, l + 1)
            if (b - u) ** 2 >= q
        ]
        assert lm == [(6, 6)] and not list(split(k, 6, u, q))
        (A,) = (t for t in two(k, n, h, u, q, 6, 6, v) if t[-1] >= M)
        assert A == (
            6,
            6,
            0,
            0,
            9 * k,
            0,
            0,
            "even",
            0,
            -2 * m(k, 3),
            0,
            m(k, 6),
            27 * k,
        )
    held = [
        t
        for t in read(src / "twist_ideal.csv")
        if key(t) == uid and t["result"] != "excluded"
    ]
    assert len(held) == 3 and {int(t["v"]) for t in held} == {0, 1, 2}
    assert all(
        t["result"] == "rank_one"
        and t["t"] == t["x"] == "0"
        and int(t["n"]) == n
        and int(t["M"]) == M
        and F(t["h"]) == h
        for t in held
    )
    # Slope tests on the square presentation and its CM dual.
    beta = F(-45, 14)
    dual = F(-67, 14)
    for p in (1, 2, 3):
        assert -3 - F(p, 2) > dual
        for a in range(p + 1):
            if a == 0 and p == 3:
                continue  # would force a dependent cubic pair
            b = p - a
            assert -a - F(a * a, 2) - 2 * b - F(b * b, 2) > beta * p
    return mark, (loss, *limits, n, M, u, q, top[-1], A[-1])


def boundary(k, src, uid, method, mark, gv):
    # Counts for a point on the column or the primitive row. For the
    # complementary column we allow a common factor, with its flag weight.
    h, s, g, _z = (m(k, a) for a in range(1, 5))
    ordinary = (
        h * (s - h),
        (h - 1) * (s - h - 1),
        comb(s, 2) - h * comb(h, 2),
        comb(s - 1, 2) - (h - 1) * comb(h, 2) - comb(h - 1, 2),
    )
    opposite = (s * (g - h), (s - 1) * (g - h - 1), comb(h, 2), comb(h - 1, 2))
    # Verify the unmarked overlap by also factoring the column first.
    common = h * h * (s - h)
    D = ordinary[0] * ordinary[2] + opposite[0] * opposite[2]
    assert D == h * (s - h) * comb(s, 2) + (s * (g - h) - common) * comb(h, 2)
    pairs = {
        t["side"]: t
        for t in read(src / (method + ("_gv" if gv else "") + "_pairs.csv"))
        if key(t) == uid and int(t["x"]) == (2 * k if t["side"] == "ordinary" else k)
    }
    assert set(pairs) == {"ordinary", "complement"}
    result = []
    for side, (a, a0, p, p0) in zip(
        ("ordinary", "complement"), (ordinary, opposite), strict=True
    ):
        rec = pairs[side]
        W = abs(int(rec["signed_width"])) + mark
        assert int(rec["budget"]) == int(rec["first_difference"]) + mark
        assert W == m(k, 7) - (31 if side == "ordinary" else 33) * k
        multiplier = 1 if not mark else MODELS[k][2]
        if not mark:
            predicted = (
                a * (comb(s, 2) + h * comb(h, 2) * (h + 2 * k))
                if side == "ordinary"
                else a * p
            )
        elif side == "complement":
            predicted = a * p + a0 * p + a * p0
        else:
            predicted = None
        if predicted is not None:
            assert int(rec["monomials"]) == 0
            assert (
                int(rec["constant"])
                == sign(h + 1) * multiplier * (W - mark) * predicted
            )
        for u, U in enumerate((a - a0, a0) if mark else (a,)):
            for t, T in enumerate((p - p0, p0) if mark else (p,)):
                if mark:
                    previous = (W - 1) * (1 + u + t)
                    lifted = t * (W + 1) + (1 + u) * (W - t)
                else:
                    previous = W
                    lifted = W + 1
                restored = 1 + u + t - u * t
                assert lifted - previous == restored
                result.append(
                    (side, u, t, U, T, W, previous, lifted, restored, U * T * restored)
                )
    assert sum(t[-1] for t in result) == D + mark * sum(
        a * p0 + a0 * p - a0 * p0 for a, a0, p, p0 in (ordinary, opposite)
    )
    return result


def run(k, dest=None, gv=False):
    model = name(k)
    src = folder(model)
    out = src if not dest else dest / model
    out.mkdir(parents=True, exist_ok=True)
    status = {
        key(t): t for t in read(src / "twist_audit.csv") if t["outcome"] == "review"
    }
    recs = []
    tests = []
    pencils = []
    h, _s, g, z = (m(k, a) for a in range(1, 5))
    L = 2 * z - h
    assert L == m(k, 7) - 36 * k
    for uid, meta in sorted(status.items()):
        mark, audit = maps(k, src, uid)
        tests.append((model, *uid, *audit))
        B = boundary(k, src, uid, meta["source"], mark, False)
        pencils.extend((model, *uid, *entry) for entry in B)
        deleted = sum(entry[-1] for entry in B)
        if mark:
            total = comb(g - 1, 2) * (L + L - 2) + (g - 1) * (L - 1)
            assert total == (g - 1) ** 2 * (L - 1)
        else:
            total = comb(g, 2) * L
        e = MODELS[k][2] if mark else 1
        dim = 2 * (g - 2) + L - 1 + 2 * mark
        sign0 = sign(dim)
        opened = total - deleted
        assert opened > 0 and sign0 == sign(h + 1)
        recs.append(
            (
                model,
                *uid,
                meta["source"],
                mark,
                g,
                L,
                dim,
                e,
                opened,
                deleted,
                total,
                sign0 * e * opened,
                sign0 * e * deleted,
                sign0 * e * total,
            )
        )
    assert len(recs) == 1 + (k == 5)
    head = "X r d j "
    write(
        out / "septic_frame.csv",
        head
        + "source mark cubics width dimension point_Euler open deleted restored open_index flag_delta delta_Omega",
        recs,
    )
    write(
        out / "septic_maps.csv",
        head + "loss pole dual_pole n M u Q first_upper second_upper",
        tests,
    )
    write(
        out / "septic_pencils.csv",
        head
        + "side point_column point_row columns rows width old_tensor lifted_tensor excess contribution",
        pencils,
    )
    print(model, "geometry", [(row[3], row[-3:]) for row in recs], flush=True)
    if gv:
        old = {key(t): t for t in read(src / "twist_gv_review.csv")}
        rows = []
        for line in recs:
            _, r, d, j, method, mark = line[:6]
            t = old[r, d, j]
            assert t["source"] == method and t["multicover"] == "0"
            A = boundary(k, src, (r, d, j), method, mark, True)
            assert sum(row[-1] for row in A) == line[11]
            value = int(t["Omega"])
            rows.append(
                (
                    model,
                    r,
                    d,
                    j,
                    t["q_power"],
                    value,
                    value + line[-3],
                    line[-2],
                    value + line[-1],
                    0,
                    value + line[-1],
                )
            )
        write(
            out / "septic_gv.csv",
            head + "q_power earlier open_only flag_delta Omega multicover bar_Omega",
            rows,
        )
        print(model, "with GV", [(t[3], t[-1]) for t in rows], flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--dest", type=Path)
    ap.add_argument("--gv", action="store_true")
    ap.add_argument("--k", type=int, nargs="+", default=(2, 3, 5), choices=(2, 3, 5))
    args = ap.parse_args()
    for k in args.k:
        run(k, args.dest, args.gv)
