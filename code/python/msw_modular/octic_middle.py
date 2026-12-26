"""X8, r=d=3 and one more mark. See OCTIC_MIDDLE.md for the hypotheses."""

import argparse
from collections import Counter
from itertools import combinations, product
from math import comb, floor
from pathlib import Path

# isort: off
from common import covers, key, lead, read, write
from incidence import MODELS, P, points, start, support
from geometry import lines
from projection import profiles, reverse, sections
from restricted import folder
from neutral_frames import factors
from cubic_lifts import parts
from middle_octic import cubic_matrix
from octic_global import determinant

V = tuple(range(4))
E = tuple(combinations(V, 2))


def show(T):
    return " ".join(str(a) + str(b) for a, b in T)


def test(out):
    a = ((2, -1), (1, -1), (3, -13))
    h = ((2, -1), (1, -1), (1, -4), (2, -9))
    seen = set()
    rows = []
    for u, A in profiles(2, 3, 3, start(2, 3, 3) + 3):
        dual = reverse(A, 6)
        cost = sections(dual, 1)
        if dual[0] == (1, -1) or cost > u:
            condition = "opposite"
        else:
            seen.add((u, A))
            condition = "mark" if u else "CM"
        rows.append((u, " ".join(f"{v}/{w}" for w, v in A), cost, condition))
    assert seen == {(0, a), (0, reverse(a, 5)), (1, h)} and h == reverse(h, 5)
    assert len(rows) == 6
    write(out / "octic_middle_profiles.csv", "allowance slopes dual_cost test", rows)
    # Rank of a putative smaller sheet image. The upper degree is -2.
    assert all(2 * (-2 - 5 * b) > -5 * (3 + b) for b in (0, 1, 2))
    assert all(2 * P(2, b) < 3 * b for b in (1, 2, 3))


def tree(T):
    """All maximal minors of three alternating rows, checked against the tree test."""
    c = Counter(i for edge in T for i in edge)
    good = len(c) == 4 and len(set(T)) == 3
    answer = tuple(sorted(i for i in V for _ in range(c[i] - 1))) if good else ()
    for missing in V:
        cols = [
            [(b, 1, (a,)) for a, b in [edge] if b != missing]
            + [(a, -1, (b,)) for a, b in [edge] if a != missing]
            for edge in T
        ]
        minor = determinant(cols)
        assert bool(minor) == good
        if good:
            ((m, coef),) = minor.items()
            assert m == tuple(sorted((*answer, missing))) and abs(coef) == 1
    return answer


MINORS = {T: tree(T) for T in combinations(E, 3)}


def minor(T):
    return MINORS.get(tuple(sorted(T)), ())


def mark_rows():
    for name, p, J in [
        ("away", 2, (2,)),
        ("conjugate", 0, ()),
        ("on", 0, (2, 3)),
        ("ramified", 0, (2,)),
    ]:
        for v in V:
            if p == v:
                continue
            h = tuple(sorted((p, v)))
            for T in combinations([e for e in E if e != h], 2):
                mons = set()
                for f, e in product((2, 3), E):
                    if e == h and f in J:
                        continue
                    m = minor((*T, e))
                    if m:
                        mons.add(tuple(sorted((f, *m))))
                yield (
                    name,
                    p,
                    v,
                    show(T),
                    len(mons),
                    8 - len(J),
                    " ".join("".join(map(str, m)) for m in sorted(mons)),
                )


def marks(out):
    data = list(mark_rows())
    assert len(data) == 4 * 3 * comb(5, 2)
    write(
        out / "octic_middle_marks.csv",
        "locus p direction pencil proper completed monomials",
        data,
    )
    e = MODELS[2][2]
    weights = {"away": e, "conjugate": -2, "on": -2, "ramified": 4}
    sums = {
        s: tuple(sum(a[i] for a in data if a[0] == s) for i in (4, 5)) for s in weights
    }
    assert list(sums.values()) == [(154, 210), (174, 240), (134, 180), (154, 210)]
    assert sums["on"][0] + sums["conjugate"][0] == 2 * sums["ramified"][0]
    assert cubic_matrix() == 88
    # Point maps through the quotient contribute e(P^1) times the previous system.
    sums["quotient"] = 88, 120
    weights["quotient"] = 2
    return [(s, weights[s], *v, 17) for s, v in sums.items()]


def cm_rows():
    for p in (0, 1):
        s = 1 - p
        for R in E:
            if p in R:
                continue
            # Q restricted to L represents -x_p^2 R/x_s.
            last = tuple(sorted((p, R[1]))) if s in R else None
            for a in E:
                if a == R:
                    continue
                T = (R, a)
                m = minor((*T, last)) if last else ()
                f = "".join(map(str, sorted((p, *m)))) if m else ""
                yield "moving", p, "", show([R]), show(T), int(bool(m)), f
            for l in (2, 3):
                for a, b in combinations([e for e in E if e != R], 2):
                    T = (R, a, b)
                    m = minor(T)
                    f = "".join(map(str, sorted((l, *m)))) if m else ""
                    yield "invariant", p, l, show([R]), show(T), int(bool(m)), f


def cm(out):
    data = list(cm_rows())
    write(out / "octic_middle_frames.csv", "unit p plane R rows proper support", data)
    counts = Counter(a[0] for a in data)
    proper = Counter(a[0] for a in data if a[5])
    assert counts == {"moving": 2 * 3 * 5, "invariant": 2 * 2 * 3 * 10}
    assert proper == {"moving": 2 * 2 * 3, "invariant": 2 * 2 * 3 * 8}
    # Two orientations for a moving unit, only the kernel orientation for a fixed one.
    return [
        (s, w, proper[s], counts[s], d)
        for s, w, d in [("moving", 2, 15), ("invariant", 1, 13)]
    ]


def solve(src, out):
    test(out)
    strata = marks(out) + cm(out)
    write(
        out / "octic_middle_strata.csv",
        "locus multiplicity proper completed dimension signed_open signed_restoration",
        (
            (*row, (-1) ** d * w * o, (-1) ** d * w * (c - o))
            for row in strata
            for s, w, o, c, d in [row]
        ),
    )
    r = d = 3
    k = 2
    n = lines(k)
    op = n * sum((-1) ** t * w * o for _, w, o, c, t in strata)
    add = n * sum((-1) ** t * w * (c - o) for _, w, o, c, t in strata)
    B = factors(k, src, False)
    u = support(k, r, d)
    assert u == 13
    poles = {key(t): t for t in read(src / "polar.csv")}
    data = []
    for i in range(4):
        j = floor(start(k, r, d)) + i
        z = r, d, j
        a = b = 0
        for h in range(i + 1):
            common = list(parts(k, d, h, 0, B))
            assert all(t[4] >= 0 for t in common)
            assert sum(t[4] == 0 for t in common) == int(h == 3)
            f = points(MODELS[k][2], i - h)
            a += B[d, h] * f
            b += sum(t[-1] for t in common) * f
        left = (u - i) * a
        right = (u - i) * (a - b)
        signed = [0, 0, -n * cubic_matrix(), op][i]
        restore = [0, 0, -n * (18 + 6 + 4 + 2 + 2), add][i]
        value = left + right + signed + restore
        data.append((i, j, u - i, a, b, left, right, signed, restore, value))
        if i < 3:
            assert value == int(poles[z]["Omega"])
    assert z == (3, 3, 6) and poles[z]["status"] == "free" and not list(covers(k, *z))
    write(
        out / "octic_middle_incidence.csv",
        "loss j width ordinary_factor common_factor ordinary complementary signed_open signed_restoration Omega",
        data,
    )
    write(
        out / "octic_middle.csv",
        "X r d j q_power loss parameter ordinary complementary signed_open signed_restoration before_restoration constant curve multiplier curve_2 multiplier_2 Omega",
        [
            (
                "X8",
                *z,
                lead(k, r, d) + j,
                3,
                poles[z]["parameter"],
                left,
                right,
                op,
                add,
                value - add,
                value,
                "",
                0,
                "",
                0,
                value,
            )
        ],
    )
    print("octic_middle", z, value, op, add, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--dest", type=Path)
    args = p.parse_args()
    src = folder("X8")
    solve(src, args.dest / "X8" if args.dest else src)
