"""Degree-one, section-free cubics on X6 and X8. See FRAMED_THREE.md."""

from collections import Counter
from itertools import combinations, permutations, product
from math import comb, floor

# isort: off
from common import F, covers, key, lead, name, read, write
from incidence import sign, start, support
from geometry import lines, m
from projection import layers, profiles, reverse, sections
from cubic_lifts import charge
from restricted import folder


def lists(k):
    e = start(k, 3, 1) + k + 1
    retained = []
    for u, A in profiles(k, 3, 1, e):
        B = reverse(A, 6)
        cost = sections(B, 1)
        if B[0] == (1, -1) or cost > u:
            continue
        assert u == cost and A[0] == (3, -3) and A[1][1] < -2 * A[1][0]
        retained.append((u, cost, " ".join(f"{b}/{a}" for a, b in A)))
    assert len(retained) == 2
    for s in (1, 2):
        assert all(3 * moment < s * (6 * k - 1) for moment, _ in layers(k, s, 3))
    assert support(k, 3, 1) - k - 1 - 3 * (m(k, 2) - m(k, 1)) == -5
    return retained


def pi(n, q):
    return sum(q**j for j in range(n + 1))


def gr(n, r, q):
    v = 1
    for j in range(r):
        v *= pi(n - j - 1, q)
    for j in range(r):
        z = pi(j, q)
        assert v % z == 0
        v //= z
    return v


def strata(q):
    no_base = q * q * gr(4, 3, q)
    base = pi(1, q) * gr(5, 3, q)
    other = pi(2, q) * pi(5, q) - pi(1, q) * (q * q * pi(1, q) + pi(1, q) * pi(2, q))
    return gr(8, 3, q) - no_base - base - other, no_base, base, other


def columns(a):
    # Entries are linear forms in x,y,s,t in this order.
    return [(a[0], a[1], 0, -a[6]), (a[2], a[3], a[6], -a[7]), (a[4], a[5], a[7], 0)]


def nonzero(V, p):
    a, b, c = map(columns, V)
    terms = Counter()
    for i, j, k in permutations(range(3)):
        w = 1 if (j - i) % 3 == 1 else -1
        for u, v, t in product(range(4), repeat=3):
            z = a[i][u] * b[j][v] * c[k][t]
            if z:
                terms[tuple(sorted((u, v, t)))] += w * z
    return any(h % p if p else h for h in terms.values())


def census():
    """Independent checks by torus-fixed subspaces and by row reduction over F2."""
    for q in (1, 2):
        ok = total = 0
        for piv in combinations(range(8), 3):
            free = [
                (i, j)
                for i, z in enumerate(piv)
                for j in range(z + 1, 8)
                if j not in piv
            ]
            for a in product(range(q), repeat=len(free)):
                rows = [[int(j == z) for j in range(8)] for z in piv]
                for (i, j), val in zip(free, a):
                    rows[i][j] = val
                ok += int(nonzero(rows, 0 if q == 1 else q))
                total += 1
        assert ok == strata(q)[0] and total == sum(strata(q))
        yield q, ok, total - ok, total


def row(k, B):
    i = k + 1
    u = 3, 1, floor(start(k, 3, 1)) + i
    assert not list(covers(k, *u))
    model = name(k)
    src = folder(model)
    D = 3 * k - 1
    previous = {key(t): t for t in read(src / "dual_polar.csv")}
    for l in range(i):
        j = u[2] + l - i
        (a, _, _, b, unknown, _, _), _, _ = charge(k, 1, l, B)
        assert not unknown and a + b == F(previous[3, 1, j]["bar_Omega"])
    assert previous[u]["status"] == "input"
    (a, high, z, b, curve, _, _), _, _ = charge(k, 1, i, B)
    good, p0, p1, other = strata(1)
    N = lines(k)
    s = sign(3 * (8 - 3)) * N
    correction = comb(8, 3) * s
    assert (good, p0, p1, other) == (30, 4, 20, 2)
    assert correction == s * (good + p0 + p1 + other)
    C = a + b + correction
    assert high == sign(support(k, 3, D) - 1) * (support(k, 3, D) - i)
    return [
        model,
        *u,
        lead(k, 3, 1) + u[2],
        i,
        previous[u]["parameter"],
        a,
        high,
        z,
        b,
        good * s,
        p0 * s,
        p1 * s,
        other * s,
        C,
        curve,
        high if curve else 0,
        "" if curve else C,
    ]


def build(k, B, out, gv=False):
    if not gv:
        write(
            out / "frame_profiles.csv",
            "X allowance spent slopes",
            [(name(k), *t) for t in lists(k)],
        )
    r = row(k, B)
    assert bool(r[-3]) != gv
    prefix = "frame_gv" if gv else "frame"
    write(
        out / f"{prefix}.csv",
        "X r d j q_power loss parameter low signed_width difference_constant high_constant open no_base base other constant curve multiplier Omega",
        [r],
    )
    return r


def main():
    import argparse
    from pathlib import Path
    from surface_flags import compute
    from graph_nets import coefficient

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--dest", type=Path, required=True)
    p.add_argument("--gv", action="store_true")
    a = p.parse_args()
    checks = list(census())
    for k in (2, 3):
        out = a.dest / name(k)
        src = folder(name(k))
        B, _ = compute(k)
        B[3 * k - 1, k] = coefficient(k, B)
        v = build(k, B, out)
        print(name(k), v[-4:], flush=True)
        write(out / "frame_census.csv", "q_or_fixed proper deleted total", checks)
        if a.gv:
            G = {
                (int(t["degree"]), int(t["loss"])): int(t["B"])
                for t in read(src / "dual_gv_curves.csv")
            }
            G.update({(0, j): int(j == 0) for j in range(129)})
            z = build(k, G, out, True)
            assert z[-1] == v[-4] + v[-2] * G[3 * k - 1, k + 1]
            print(name(k), z[-1], flush=True)


if __name__ == "__main__":
    main()
