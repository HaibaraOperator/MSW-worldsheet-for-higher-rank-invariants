"""Two orientations at rank three. Optional geometric hypotheses in CUBIC_LIFTS.md."""

import argparse
from collections import Counter
from math import ceil, comb, floor
from pathlib import Path

# isort: off
from common import F, covers, key, lead, name, read, write
from incidence import P, evaluate, points, start, support
from restricted import folder
from surface_flags import parts, threshold
from minimal_surface import avoid_any
from geometry import MODELS, lines, m, sign
from projection import profiles, reverse, sections
from two_end import evaluation, pieces, line_map


def projection(k, d, i):
    """Classify all potentially section-free plane filtrations for this coefficient."""
    for u, A in profiles(k, 3, d, start(k, 3, d) + i):
        B = reverse(A, 6)
        reverse_cost = sections(B, 1)
        needed = sections(A, 1) + reverse_cost - u
        if B[0] == (1, -1) or reverse_cost > u:
            reason = "dual"
        elif k == 5 and B[0] == (2, -2) and B[1][1] == -2 * B[1][0] and u <= 3:
            # First dual block after twist has rank two, c1=0 and no sections.
            # Every stable factor in the next block after aligning has rank one.
            reason = "gap"
        elif k == 5 and needed >= (5 if d == 5 else 4):
            assert evaluation(k, 3, d, i, 5 if d == 5 else 4)
            reason = "kernel"
        else:
            assert k == 5 and d in (2, 3, 4)
            assert A[:2] == ((4, -4), (3, -6)) and u - reverse_cost == 1 and needed == 3
            assert evaluation(k, 3, d, i, 4) and line_map(d, i)
            # Kernel of the evaluation on three independent sections must
            # have first Chern class -3H. For two sections it costs at least 2H.
            for n in (2, 3):
                for s in range(1, n):
                    assert all(
                        upper < s * (F(k, 2) - F(d, 3)) for _, upper in pieces(k, n, s)
                    )
            reason = "linear"
        yield u, " ".join(f"{t}/{g}" for g, t in A), reverse_cost, needed, reason


def nonsplit(k, d, i, ordinary, marked, high_width):
    """The exceptional rank-two bundle pencil. It replaces a count of single sections."""
    assert (k, d, i) == (5, 1, 4)
    N = lines(k)
    dim = 3 * m(k, 2) - (m(k, 3) - 4)
    assert dim == high_width == 14 and marked == -dim * N
    # Exclude destabilizing images on either proper part of a cubic.
    for s in (1, 2):
        upper = max(
            [
                F(5 * (4 - s) ** 2, 4),
                *(F(5 * (j * j + (4 - s - j) ** 2), 2) for j in range(1, 4 - s)),
            ]
        )
        assert upper < 20 + s * (-F(15, 2) + F(1, 3))
    deleted = 3 * comb(m(k, 1), 2)
    admissible = comb(dim, 2) - deleted
    assert (admissible, deleted) == (61, 30)
    assert ordinary == dim * dim * N
    return admissible * N, deleted * N


def charge(k, d, i, B, *, before_marked_correction=False):
    """Return the independent terms and the coefficient of a missing top factor."""
    D = 3 * k - d
    H = F(3 * k - 2 * d, 3)
    h = ceil(H) - 1
    assert D > k + 2 * h
    if H.denominator == 1:
        assert threshold(k, D, int(H)) > i
    entries = []
    for x in range(h + 1):
        y = d + x
        cost = threshold(k, D, x)
        assert cost == 3 * x + P(k, d) - P(k, x) - P(k, y)
        if cost > i:
            continue
        assert all(
            2 * max(3 * y - s * d, 3 * x + s * d) < 3 * k * s * (3 - s) for s in (1, 2)
        )
        assert all(2 * P(k, b) < 3 * b for b in range(1, y + 1))
        entries.append(("full", x, y, cost, 0))
    low, terms = evaluate(k, 3, d, i, entries, B)
    e = MODELS[k][2]
    U = support(k, 3, D)
    high = sign(U - 1) * (U - i)
    assert U > i
    z = 0
    record = []
    unknown = ""
    for a in range(i + 1):
        if (D, a) in B:
            g = B[D, a]
        else:
            assert a == i
            unknown = f"b_{D}_{i}"
            g = 0
        area = list(parts(k, D, a, h, B))
        assert all(t[4] > 0 for t in area)
        overlap = sum(t[-1] for t in area)
        t = points(e, i - a)
        z += t * (g - overlap)
        record.append([a, unknown or g, overlap, t, t * (g - overlap)])
    # For the complement, exclude a section of omega_C(-3) on
    # every subcurve other than the separately analysed W_M case.
    for b in range(1, D + 1):
        if b == D and (k, d) == (5, 1):
            assert 2 * (P(k, D) - avoid_any(k, D, h)) >= 8
            continue
        if 2 * P(k, b) < 3 * b:
            continue
        residual_limit = h - (D - b)
        assert residual_limit >= 0
        assert 2 * avoid_any(k, b, residual_limit) < 3 * b, (k, d, i, b)
    ordinary = high * z
    exceptional = restored = 0
    if before_marked_correction:
        assert (k, d, i) == (5, 1, 5)
        # The caller must replace the overcounted marked pencil locus.
        extra = ordinary
    elif (k, d) == (5, 1):
        if i == 4:
            exceptional, restored = nonsplit(k, d, i, ordinary, z, U - i)
        else:
            assert not z
        extra = exceptional + restored
    else:
        extra = ordinary
    return (low, high, z, extra, unknown, exceptional, restored), terms, record


def main(k, mode, dest):
    label = name(k)
    src = folder(label)
    gv = mode == "gv"
    base = "gv" if gv else "boundary"
    D = {key(t): t for t in read(src / (base + "_polar.csv"))}
    B = {
        (int(t["degree"]), int(t["loss"])): int(t["B"])
        for t in read(src / (base + "_factors.csv"))
    }
    B.update({(0, b): int(b == 0) for b in range(6)})
    if mode == "fibre":
        assert k == 5
        adjust = {
            -2 * int(t["intrinsic"])
            for t in read(src / "support_sign_audit.csv")
            if t["d"] == "13" and t["loss"] == "3"
        }
        assert len(adjust) == 1
        B[13, 3] += adjust.pop()
    rows = []
    proof = []
    small = []
    diag = []
    tests = {5: [(1, 4), (2, 3), (3, 3), (4, 3), (5, 4)], 3: [(1, 3)]}
    for d, i in tests[k]:
        j0 = floor(start(k, 3, d))
        for t in range(i + 1):
            j = j0 + t
            u = (3, d, j)
            earlier = D[u]
            assert not list(covers(k, *u)) or earlier["multicover"] == "0"
            (low, w, z, extra, b, p, q), A, T = charge(k, d, t, B)
            diag.extend([label, *u, *row] for row in T)
            small.extend([label, *u, *row] for row in A)
            ans = low + extra
            if t < i:
                assert not b and F(earlier["bar_Omega"]) == ans, (u, ans, earlier)
                continue
            assert earlier["status"] == "input" and not list(covers(k, *u))
            trial = list(projection(k, d, i))
            proof.extend([label, *u, *row] for row in trial)
            rows.append(
                [
                    label,
                    *u,
                    lead(k, 3, d) + j,
                    t,
                    earlier["parameter"],
                    low,
                    w,
                    z,
                    extra,
                    p,
                    q,
                    ans,
                    b,
                    w if b else 0,
                    "" if b else ans,
                ]
            )
    assert not gv or all(not t[-3] for t in rows)
    stem = "cubic_" + mode
    write(
        dest / (stem + ".csv"),
        "X r d j q_power loss parameter low signed_width difference_constant complement_constant open_pencils restored_pencils constant curve multiplier Omega",
        rows,
    )
    write(
        dest / (stem + "_overlap.csv"),
        "X r d j factor_loss B overlap points difference_constant",
        diag,
    )
    if mode == "fixed":
        write(
            dest / "cubic_lift_profiles.csv",
            "X r d j slack slopes dual_cost min_sections test",
            proof,
        )
        write(
            dest / "cubic_pairs.csv",
            "X r d j x y first remaining width contribution",
            small,
        )
    else:
        assert [list(map(str, t)) for t in small] == [
            list(t.values()) for t in read(dest / "cubic_pairs.csv")
        ]
    print(
        label,
        mode,
        "rows",
        len(rows),
        "profiles",
        Counter(t[-1] for t in proof),
        "inputs",
        [(t[2], t[-1] or t[-3]) for t in rows],
        flush=True,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--dest", type=Path, required=True)
    p.add_argument("--gv", action="store_true")
    a = p.parse_args()
    for k in (5, 3):
        for mode in ["gv"] if a.gv else ["fixed", "fibre"] if k == 5 else ["fixed"]:
            main(k, mode, a.dest / name(k))
