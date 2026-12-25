"""Direct two-ideal incidence at a fixed Hilbert polynomial.

Flags I4 and I3 use the single-ideal evaluation. Flag IP also assumes the explicit
deletion hypothesis for auxiliary presentations. See INCIDENCE.md.
"""

import sys
from concurrent.futures import ProcessPoolExecutor
from math import floor
from pathlib import Path

from common import ROOT, F, covers, inputs, integral, lead, name, write
from factors import make_small

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "fixed_msw"))
from bounds import costs
from geometry import MODELS, P, points, sign, start, support


def signatures(k, r, d, i):
    if i < 0 or d * 2 >= k * r:
        return ()
    try:
        entries = costs(k, r, d, i)
    except (ValueError, ArithmeticError):
        return ()
    if not entries or any(a != "full" for a, *_ in entries):
        return ()
    if len(set(entries)) != len(entries) or ("full", 0, d, 0, 0) not in entries:
        return ()
    for _, x, y, f, h in entries:
        assert h == 0 and y == d + x and f == r * x + P(k, d) - P(k, x) - P(k, y)
        if any(
            2 * max(y * r - a * d, x * r + a * d) >= k * a * r * (r - a)
            for a in range(1, r)
        ):
            return ()
        if any(2 * P(k, t) >= r * t for t in range(1, y + 1)):
            return ()
        if support(k, r, d) - i - r * x <= 0 or f < 0:
            return ()
    return entries


def seed(k, L, known, admitted=signatures):
    B, details = make_small(k, L)
    e = MODELS[k][2]
    direct = []
    for d in range(1, 5 * k):
        for i in range(7):
            j = i + floor(start(k, 10, d))
            if (10, d, j) not in known or admitted(k, 10, d, i) != (
                ("full", 0, d, 0, 0),
            ):
                break
            V = support(k, 10, d)
            a = integral(F(known[10, d, j]["bar_Omega"]) * sign(V - 1) / (V - i))
            b = a - sum(B[d, v] * points(e, i - v) for v in range(i))
            if (d, i) in B:
                assert B[d, i] == b, (k, d, i, B[d, i], b)
            else:
                B[d, i] = b
                direct.append((d, i, j, b))
    return B, details, direct


def evaluate(k, r, d, i, entries, B):
    e = MODELS[k][2]
    ans = 0
    parts = []
    for _, x, y, c, _ in entries:
        w = support(k, r, d) - i - r * x
        b = i - c
        assert w > 0 and b >= 0
        assert w == support(k, r, y) + P(k, x) - r * x - b
        if any((v, t) not in B for v in (x, y) for t in range(b + 1)):
            return None
        v = sum(
            B[x, t] * B[y, u] * points(e, b - t - u)
            for t in range(b + 1)
            for u in range(b - t + 1)
        )
        z = sign(w - 1 + b) * w * v
        ans += z
        parts.append((x, y, c, b, w, z))
    return ans, parts


def rows(k):
    given = inputs(k)
    top = 64
    B, counts, direct = seed(k, top, given)
    new = []
    bad = []
    good = []
    need = []
    parts = []
    for r in range(4, 11):
        for d in range((k * r + 1) // 2):
            j0 = floor(start(k, r, d))
            for i in range(top + 1):
                j = i + j0
                if j + lead(k, r, d) >= 0:
                    break
                entries = signatures(k, r, d, i)
                if not entries:
                    break
                val = evaluate(k, r, d, i, entries, B)
                if val is None:
                    need.append(
                        (
                            r,
                            d,
                            i,
                            [
                                (x, y, i - c)
                                for _, x, y, c, _ in entries
                                if (x, i - c) not in B or (y, i - c) not in B
                            ],
                        )
                    )
                    break
                bar, terms = val
                if (r, d, j) in given:
                    expect = F(given[r, d, j]["bar_Omega"])
                    if bar != expect:
                        bad.append((r, d, j, i, bar, expect))
                        break
                    if not (r == 10 and any((d, i) == t[:2] for t in direct)):
                        good.append((r, d, j, i, len(entries)))
                else:
                    cov = 0
                    missing = []
                    for u, n in covers(k, r, d, j):
                        if u not in given:
                            missing.append(u)
                        else:
                            cov += F(int(given[u]["Omega"]), n * n)
                    if missing:
                        print(k, "unknown cover", r, d, i, missing)
                        continue
                    if (bar - cov) % 1:
                        print(k, "nonintegral", r, d, i, cov)
                        continue
                    flag = "IP"
                    if k == 5 and d == 4 and len(entries) == 1 and i <= r - 3:
                        flag = "I4"
                    if k == 3 and d == 3 and len(entries) == 1 and 4 <= i <= r:
                        flag = "I3"
                    assert (len(entries) == 1) == (flag != "IP")
                    new.append(
                        (
                            name(k),
                            r,
                            d,
                            j,
                            i,
                            lead(k, r, d) + j,
                            bar,
                            cov,
                            int(bar - cov),
                            flag,
                        )
                    )
                    parts.extend((r, d, j, *t) for t in terms)
    return new, parts, counts, direct, bad, good, need, B


def save(k):
    out = ROOT / "basis" / name(k)
    new, parts, counts, direct, bad, good, need, B = rows(k)
    print(
        name(k), "new", len(new), "checks", len(good), "mismatched", bad[:8], flush=True
    )
    assert not bad
    write(
        out / "incidence.csv",
        "X r d j loss q_power bar_Omega multicover Omega flag",
        new,
    )
    write(
        out / "pieces.csv", "r d j x y first_loss remaining width contribution", parts
    )
    # The small factors here are exactly the ones needed by the new rows.
    need = {
        (d, q)
        for _, _, _, x, y, c, b, w, z in parts
        for d in (x, y)
        for q in range(b + 1)
    }
    derived = {(d, i): j for d, i, j, v in direct}
    write(
        out / "factors.csv",
        "d loss B rank10_source_grade",
        [(d, i, B[d, i], derived.get((d, i), "")) for d, i in sorted(need)],
    )
    write(out / "integrals.csv", "family count", list(counts.items()))
    return len(new)


if __name__ == "__main__":
    with ProcessPoolExecutor(3) as pool:
        print(sum(pool.map(save, [2, 3, 5])))
