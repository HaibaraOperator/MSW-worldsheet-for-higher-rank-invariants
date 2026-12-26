"""Optional rank-zero Bogomolov bound. The reported values are conditional."""

from collections import Counter
from math import ceil, floor

# isort: off
from common import ROOT, F, covers, inputs, key, lead, name, read, write
from incidence import P, evaluate, seed, start, support
from bounds import maps
from geometry import GAMMA
from read_shared import apply
from shared import admissible, compute, terms


def single(k, r, d, i, g):
    """Check ALL possible map signatures before any filtration refinement.

    Only the rank-zero test uses the modified constant. No cached exclusion
    routine is called while evaluating maps. This code runs in a single process.
    """
    original = GAMMA[k]
    try:
        GAMMA[k] = g
        allowed = list(maps(k, r, d, i))
    except ValueError:
        return ()
    finally:
        GAMMA[k] = original
    if len(allowed) != 1 or allowed[0][:4] != (1, 0, 0, r):
        return ()
    left, right = allowed[0][4:]
    assert right == left + d
    out = []
    for x in range(floor(left) + 1):
        y = d + x
        cost = r * x + P(k, d) - P(k, x) - P(k, y)
        if cost > i:
            continue
        if (x and cost <= 0) or support(k, r, d) - i <= r * x:
            return ()
        if any(
            2 * max(y * r - a * d, x * r + a * d) >= k * a * r * (r - a)
            for a in range(1, r)
        ):
            return ()
        if any(2 * P(k, t) >= r * t for t in range(1, y + 1)):
            return ()
        out.append(("full", x, y, cost, 0))
    return tuple(out)


def enumerate_cases(k):
    records = []
    for r in range(3, 11):
        for d in range((k * r + 1) // 2):
            j0 = floor(start(k, r, d))
            for i in range(ceil(-lead(k, r, d)) - j0):
                t = single(k, r, d, i, F(0))
                if not t:
                    break
                records.append(((r, d, j0 + i), i, t))
    return records


def robust(k, r, d, i, t):
    # Find the largest successful sixteenth on the original scale.
    for j in range(16, -1, -1):
        g = GAMMA[k] * j / 16
        if single(k, r, d, i, g) == t:
            b = -F(r, 2) + F(d, k * r)
            q0 = F(r * r, 4) - 6 * (start(k, r, d) + i) / (k * r)
            assert q0 - 6 * g > (b % 1) * (-b % 1)
            return b, q0, g, q0 - 6 * g
    raise ArithmeticError((k, r, d, i))


def run(k):
    folder = ROOT / "basis" / name(k)
    old = {u: (i, t) for u, i, t in admissible(k)}
    cases = enumerate_cases(k)
    fresh = {u: (i, t) for u, i, t in cases}
    assert all(fresh[u] == p for u, p in old.items())

    def admitted(k, r, d, i):
        return single(k, r, d, i, F(0))

    compute(k, cases, "bmt", admitted)
    B, _, direct = seed(k, max(i for u, i, t in cases), inputs(k), admitted)
    write(folder / "bmt_seeds.csv", "d loss rank10_j B", direct)
    tab = {key(z): z for z in read(folder / "polar.csv")}
    anchors = read(folder / "bmt_coordinates.csv")
    cert = []
    pred = []
    pieces = []
    for u, i, t in cases:
        z = tab[u]
        if z["bar_Omega"] != "":
            continue
        r, d, j = u
        b, q, g, qstar = robust(k, r, d, i, t)
        cert.append((*u, i, b, q, g, qstar, len(t), int(u in old)))
        qval = evaluate(k, r, d, i, t, B)
        if qval is None:
            continue
        value, parts = qval
        assert not list(covers(k, *u))
        assert u not in old and terms(k, r, d, i, t, B) == {(): value}
        pred.append(
            (
                name(k),
                *u,
                i,
                lead(k, r, d) + j,
                z["parameter"],
                value,
                0,
                value,
                g,
                "BMT-IP",
            )
        )
        pieces += [(*u, *q) for q in parts]
    write(
        folder / "bmt_candidates.csv",
        "X r d j loss q_power parameter bar_Omega multicover Omega tested_gamma flag",
        pred,
    )
    write(
        folder / "bmt_pieces.csv",
        "r d j x y first_loss remaining width contribution",
        pieces,
    )
    write(
        folder / "bmt_test.csv",
        "r d j loss beta q_zero tested_gamma q_star signatures already_shared",
        cert,
    )
    print(name(k), "numerical", len(pred), Counter(x[-2] for x in pred), flush=True)
    for test in [1, 2]:
        values = {
            v["curve"]: (3 * j * j + 5 * test * j + test) % 41 - 19
            for j, v in enumerate(anchors)
        }
        _, all_u = apply(folder, values, prefix="bmt")
        F0 = B | {
            (int(v["degree"]), int(v["loss"])): values[v["curve"]] for v in anchors
        }
        for p, x in all_u.items():
            u = tuple(map(int, p.split("_")[1:]))
            i, t = fresh[u]
            assert evaluate(k, u[0], u[1], i, t, F0)[0] == x
        for r in range(5, 11):
            selected = [v for v in anchors if int(v["r"]) <= r]
            direct = {v["parameter"]: all_u[v["parameter"]] for v in selected}
            b, u = apply(folder, direct, r, "u", prefix="bmt")
            assert b == {v["curve"]: values[v["curve"]] for v in selected}
            assert u == {z: w for z, w in all_u.items() if int(z.split("_")[1]) <= r}
    assert len(pred) == sum(
        int(t["variables"]) == 0 for t in read(folder / "bmt_substitutions.csv")
    )
    print(name(k), "verified at two test assignments and every prefix", flush=True)


if __name__ == "__main__":
    for k in (3, 2):
        run(k)
