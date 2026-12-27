"""One mark on the quintic degree-thirteen net. See THIRTEEN_MARK.md."""

import argparse
from math import comb
from pathlib import Path

# isort: off
from common import read, write
from incidence import P
from geometry import MODELS, conics, lines, m
from lift import energy
from minimal_surface import surplus
from neutral_frames import factors
from projection import profiles, reverse
from projection_height import test, possible, first_layers
from restricted import folder
from surface_flags import parts
from marked_nets import weights, bad

STEM = "thirteen_mark"


def cubic():
    # Before the relation test only the first cubic can remain.
    ok, audit = test(5, 13, 16, commuting=True)
    assert not ok and len(audit) == 1 and audit[0][2:4] == (3, 16)
    assert audit[0][4] < 16 and audit[0][5] == 1
    assert test(5, 13, 17, commuting=True)[0]
    from lift import tail
    from minimal_surface import avoid

    assert (
        max(
            [avoid(5, 13, a, 3) for a in range(4, 10)]
            + [9 * 13 - m(5, 9) + tail(5, 13, 10, 13)]
        )
        < 16
    )
    T = []

    def relation(k, a, n, h, v):
        assert (k, a, n) == (5, 3, 13) and not v and h[:2] == ((2, 0), (4, -4))
        layers = list(first_layers(a, n, h))
        assert layers
        for L in layers:
            # The (2,3) pair of increments forces the invariant line.
            # An increment of three leaves a linear relation with the unit.
            if L[1:3] == (2, 3):
                reason = "commuting"
            else:
                assert L[1] == 3 and 3 * 5 - 13 == 2 and 5 - 2 == 3
                reason = "unit_relation"
            T.append(
                (" ".join(f"{r}/{d}" for r, d in h), " ".join(map(str, L)), reason)
            )
        return True

    survived, removed = possible(5, 3, 13, 1, 16, commuting=True, kernel=relation)
    assert not survived and removed == 9 and len(T) == 8
    return T


def quadric():
    H = []
    i = 5
    for w, L in profiles(5, 2, 3, energy(5, 2, 13) + i - 3, True):
        dual = reverse(L, 5)
        if dual[0] == (1, 0) or surplus(dual, 0) > w:
            continue
        H.append((w, " ".join(f"{a}/{b}" for a, b in L)))
    assert sorted(w for w, _ in H) == [0, 1]
    assert P(5, 13) == 21 and 2 * m(5, 3) - 3 * m(5, 2) - 3 * 2 - 16 == 3
    return H


def pieces():
    e = MODELS[5][2]
    N = lines(5)
    U = comb(N, 2)
    C = conics()
    # Kernels of the scalar quotient on the conic have dimension five.
    scalar = comb(5, 3)
    # Two distinct generators in a 3+3 space with one extra equation.
    fixed = 2 * (2 - 1) * 3 * (3 - 1)
    mixed = comb(5, 3) - 2 * bad(5, 2)[0]
    rank_two = comb(5, 3) - bad(5, 3)[0]
    # Same projection and repeated line.
    free, b, *_ = weights(3)
    assert free == 13 and b == 9
    skew_off = 2 * fixed + mixed
    skew_on = 3 * fixed + 2 * mixed
    same_on = 2 * b + mixed
    return [
        ("conic_off", C, e - 2, -2 * scalar),
        ("conic_on", C, 2, -3 * scalar),
        ("conic_quadratic", C, comb(3, 2) - 2, -scalar),
        ("distinct_off", U, e - 4, skew_off),
        ("distinct_on", U, 4, skew_on),
        ("distinct_positive", U, 2 * 2, rank_two),
        ("repeated_off", N, e - 2, b),
        ("repeated_on", N, 2, same_on),
        ("ribbon", N, 2 * 2, rank_two),
    ]


def run(dest, gv):
    X = "X5"
    src = folder(X)
    out = src if dest is None else dest / X
    out.mkdir(parents=True, exist_ok=True)
    write(out / (STEM + "_cubic.csv"), "plane_list layers exclusion", cubic())
    write(out / (STEM + "_quadric.csv"), "slack plane_list", quadric())
    A = factors(5, src, False)
    terms = pieces()
    delta = sum(n * s * v for t, n, s, v in terms)
    write(
        out / (STEM + "_pieces.csv"),
        "X degree loss locus curves base weight contribution",
        [(X, 13, 5, t, n, s, v, n * s * v) for t, n, s, v in terms],
    )
    rows = []
    H = 0
    for t in parts(5, 13, 5, 3, A):
        assert t[4] > 0
        H += t[-1]
        rows.append((X, 13, 5, *t))
    B = H + delta
    write(
        out / (STEM + "_plane.csv"),
        "X degree loss x onset primitive_loss residual_loss width primitive B contribution",
        rows,
    )
    write(
        out / (STEM + ".csv"),
        "X degree loss plane additional B",
        [(X, 13, 5, H, delta, B)],
    )
    header = "X degree loss factor coefficient"
    write(out / (STEM + "_terms.csv"), header, [(X, 13, 5, "", B)])
    print("X5 degree thirteen", H, delta, B, flush=True)
    if gv:
        (r,) = (
            r
            for r in read(src / "dual_gv_curves.csv")
            if (r["degree"], r["loss"]) == ("13", "5")
        )
        assert r["status"] == "series" and int(r["B"]) == B
        write(
            out / (STEM + "_checks.csv"),
            "X degree loss geometry series difference",
            [(X, 13, 5, B, r["B"], 0)],
        )
        write(out / (STEM + "_gv_terms.csv"), header, [])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--dest", type=Path)
    p.add_argument("--gv", action="store_true")
    a = p.parse_args()
    run(a.dest, a.gv)
