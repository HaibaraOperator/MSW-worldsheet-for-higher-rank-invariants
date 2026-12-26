"""Two marks on a size-three linear square at a fixed Hilbert polynomial."""

import argparse
import sys
from fractions import Fraction as F
from functools import cache
from itertools import product
from pathlib import Path

from flint import fmpz_poly as Poly

from common import ROOT, charge, covers, lead, name, read, write

sys.path.insert(0, str(ROOT.parent / "fixed_msw"))
from geometry import MODELS, lines, m, points
from projection import profiles

q = Poly([0, 1])
N = q * q + q + 1
G3 = (q**3 - 1) * (q**3 - q) * (q**3 - q * q)
G2 = (q * q - 1) * (q * q - q)
flags = N * (q + 1)


def flag_types():
    # Count full target flags by restriction of two independent rows.
    # State (c0 nonzero,c1 nonzero,rank).
    zero = (0, 0, 0)
    one = (0, 1, 1)
    two = (1, 0, 1)
    both = (1, 1, 1)
    full = (1, 1, 2)
    for plane in [one, two]:
        yield 1, (zero, zero, plane, full)
        yield q, (zero, plane, plane, full)
    yield q - 1, (zero, zero, both, full)
    yield (q - 1) * q, (zero, both, both, full)
    for line in [one, two]:
        yield q * q, (zero, line, full, full)
    yield q * q * (q - 1), (zero, both, full, full)


def conditions(kind, independent, vertical, s):
    a, b, v = s
    if kind == "single":
        return a, a
    if kind == "split":
        assert independent and not vertical
        return v, v
    if not independent:
        return a * 2, a if vertical else 2 * a
    t = a + b if kind == "pair" else (2 if a else b)
    return t, v if vertical else t


@cache
def numerator(c, arrows=4):
    m = c[-1][0]
    bad = [
        (i, j)
        for i in range(1, 4)
        for j in range(4)
        if 7 * (i - j) + i * m - 3 * c[j][0] > 0
    ]

    # Pairs of flags arbitrarily refining image containment.
    @cache
    def chain(a, b, it, jt):
        ca = [1, N, N, flags][it]
        cb = [1, N, N, flags][jt]
        val = q ** ((3 - a) * (3 * arrows - c[3][1])) * ca * cb
        for i, j in bad:
            if i < a or j < b or (i, j) == (a, b):
                continue
            more = chain(
                i,
                j,
                it | (1 << (i - 1) if i < 3 else 0),
                jt | (1 << (j - 1) if 0 < j < 3 else 0),
            )
            val -= q ** ((i - a) * (arrows * j - c[j][1])) * more
        return val

    return chain(0, 0, 0, 0)


def ratio(num, den):
    def shift(p):
        a = p(q + 1)
        return next((i, int(a[i])) for i in range(len(a)) if a[i])

    if not num:
        return F(0)
    i, a = shift(num)
    j, b = shift(den)
    assert i >= j, (i, j)
    return F(a, b) if i == j else F(0)


def weight(kind, vertical=False, test=True, *, arrows=4):
    assert arrows in (4, 5) and not (arrows == 5 and vertical)
    if kind == "split":
        assert not vertical
    aut = {"pair": (q - 1) ** 2, "jet": q * (q - 1), "split": G2, "single": q - 1}[kind]
    num = 0
    for independent in [False, True]:
        if not independent and kind == "split":
            continue
        if independent and kind == "single":
            continue
        rows = q**3 - 1
        if kind != "single":
            rows *= q**3 - q if independent else q - 1 if kind == "pair" else q
        cases = 0
        for count, f in flag_types():
            c = tuple(conditions(kind, independent, vertical, s) for s in f)
            cases += count * numerator(c, arrows)
        if test:
            for p in (2, 3, 5):
                assert cases(p) == flags(p) * enumerate_flags(
                    p, kind, independent, vertical, arrows
                )
        num += rows * cases
    return ratio(num * (q - 1), flags * aut * G3**2)


@cache
def field(p):
    # Index the two Grassmannians by normalized points and normals.
    P = [v for v in product(range(p), repeat=3) if next((z for z in v if z), 0) == 1]
    assert len(P) == p * p + p + 1
    spaces = [frozenset()] + [frozenset([v]) for v in P]
    spaces += [
        frozenset(v for v in P if sum(a * b for a, b in zip(n, v)) % p == 0) for n in P
    ]
    spaces += [frozenset(P)]
    dim = [0] + [1] * len(P) + [2] * len(P) + [3]
    supers = [[j for j, u in enumerate(spaces) if v <= u] for v in spaces]
    return dim, supers, spaces


def enumerate_flags(p, kind, independent, vertical, arrows=4):
    # Independent finite field evaluation over actual pairs of subspaces.
    dim, supers, spaces = field(p)
    t, d = [], []
    for v in spaces:
        values = {(a, b if independent else a) for a, b, _ in v}
        rank = len(
            {(1, (b * pow(a, -1, p)) % p) if a else (0, 1) for a, b in values if a or b}
        )
        rank = min(rank, 2)
        x = int(any(a for a, b in values))
        y = int(any(b for a, b in values))
        n = {"single": x, "pair": x + y, "jet": 2 if x else y, "split": rank}[kind]
        t.append(n)
        d.append(rank if vertical else n)

    def forbidden(i, j):
        return dim[i] > dim[j] or (dim[i] == dim[j] and 3 * t[j] < dim[i] * t[-1])

    @cache
    def visit(a, b):
        left = p ** ((3 - dim[a]) * (3 * arrows - d[-1]))
        for i in supers[a]:
            for j in supers[b]:
                if (i, j) != (a, b) and forbidden(i, j):
                    left -= p ** ((dim[i] - dim[a]) * (arrows * dim[j] - d[j])) * visit(
                        i, j
                    )
        return left

    value = visit(0, 0)
    visit.cache_clear()
    return value


def torus():
    # Two coordinate planes in the three forms through a coordinate point.
    from itertools import combinations

    from flint import fmpq_mat

    count = 0
    for origin in range(4):
        v = [i for i in range(4) if i != origin]
        planes = list(combinations(v, 2))
        for (a, b), (c, d) in product(planes, repeat=2):
            # All entries evaluated on the dense torus at (1,1,1,1).
            # They are weight homogeneous, hence rank is constant there.
            M = fmpq_mat(
                [[1, *[-int(i == j) for j in v]] for i in (a, b)]
                + [[0, *[int(j == c) - int(j == d) for j in v]]]
            )
            assert (M.rank() == 3) == ((a, b) != (c, d))
            count += int(M.rank() == 3)
    return count


def profile_check(k):
    split = tuple((3, -3 * (1 + i * {2: 4, 3: 2}[k])) for i in range(k))
    expected = [(2, split)]
    if k == 3:
        expected += [(0, ((2, -2), (2, -4), (1, -3), (2, -8), (2, -10)))]
    assert sorted(profiles(k, 3, 0, k + 2)) == sorted(expected)
    assert all(profiles(k, 3, 0, k + a) == [(a, split)] for a in range(2))


def generate(k, base):
    model = name(k)
    profile_check(k)
    folder = base / model
    n = k + 2
    e = MODELS[k][2]
    V = m(k, 3)
    assert (
        charge(k, 3, 0, n)[-1] == V - n and (V - n) % 3 and not list(covers(k, 3, 0, n))
    )
    assert weight("single") == 253
    weights = {s: weight(s) for s in ["pair", "jet", "split"]}
    diff = weight("pair", True) - weights["pair"]
    assert diff == weight("jet", True) - weights["jet"] and diff == 156
    assert weights == {"pair": 420, "jet": 160, "split": 130}
    vertical = 4 if k == 2 else e
    terms = [
        ("ordinary", V - n, points(e, n)),
        ("marked_distinct", weights["pair"], e * (e - 1) // 2),
        ("marked_jet", weights["jet"], 3 * e),
        ("marked_split", weights["split"], e),
        ("marked_vertical_excess", int(diff), vertical),
    ]
    if k == 2:
        terms += [("double_fiber_remainder", 3, 4), ("bundle_hull", torus(), 1)]
    else:
        N = lines(k)
        terms += [
            ("graph_excess", 3 * e + 4 * N, 1),
            ("distinct_graphs", V - 8, N * (N - 1)),
            ("repeated_graph", 12, N),
            ("intersecting_pencils", 6, e),
        ]
    ans = -sum(t * w for _, t, w in terms)
    q0 = lead(k, 3, 0) + n
    u = f"u_0_{n}"
    loc = folder
    if not (folder / "polar.csv").exists():
        loc = ROOT.parents[2] / "data" / model / "modular"
    src = read(loc / "polar.csv")
    [test] = [r for r in src if r["r"] == "3" and r["d"] == "0" and int(r["j"]) == n]
    assert test["parameter"] == u and F(test["q_power"]) == q0
    assert test["status"] == "free" and test["multicover"] == "0"
    write(
        folder / "cubic_two_pieces.csv",
        "X r d j term factor euler signed_contribution",
        ([model, 3, 0, n, a, t, w, -t * w] for a, t, w in terms),
    )
    write(
        folder / "cubic_two.csv",
        "X r d j q_power status parameter bar_Omega multicover Omega",
        [[model, 3, 0, n, q0, "conditional", u, ans, 0, ans]],
    )
    # Propagate through the rank-three jet without imposing other unknowns.
    inp = read(loc / f"{model}_r3_j100.csv")

    def transform(t):
        w = ans * int(t[u])
        return {
            z: (F(v) + w if z in ["bar_Omega_constant", "Omega_constant"] else v)
            for z, v in t.items()
            if z != u
        }

    out = [transform(t) for t in inp]
    assert len(out) == 101 * (3 * k // 2 + 1)
    [y] = [t for t in out if t["d"] == "0" and int(t["j"]) == n]
    assert y["Omega_constant"] == ans and not any(
        int(v) for z, v in y.items() if z.startswith("u_")
    )
    write(folder / f"{model}_r3_cubic_two.csv", list(out[0]), [t.values() for t in out])
    print(
        model,
        u,
        ans,
        "terms",
        len(terms),
        "rows",
        len(out),
        "shifted",
        sum(int(t[u]) != 0 for t in inp),
        flush=True,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--dest", type=Path, default=ROOT / "basis")
    args = p.parse_args()
    assert sum(t for t, s in flag_types()) == flags
    for k in (2, 3):
        generate(k, args.dest)
