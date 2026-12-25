"""Optional X5 calculation at degree ten and loss four. See QUINTIC_TEN.md."""

import argparse
import sys
from itertools import combinations, product
from math import comb, floor
from pathlib import Path

from common import F, covers, key, lead, read, write
from incidence import evaluate, signatures
from read_shared import at, folder, load

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "fixed_msw"))
from bounds import tail
from coefficients import planar
from geometry import MODELS, P, lines, m, points, sign, start, support
from projection import profiles


def pencil_check(q):
    """Enumerate alternating pencils via row echelon form and the Pfaffian."""

    def pf(a):
        return a[0] * a[5] - a[1] * a[4] + a[2] * a[3]

    count = boundary = 0
    for i, j in combinations(range(6), 2):
        fields = [
            (a, t) for a, u in enumerate((i, j)) for t in range(u + 1, 6) if t != j
        ]
        rows = [[0] * 6 for _ in range(2)]
        rows[0][i] = rows[1][j] = 1
        for xs in product(range(q), repeat=len(fields)):
            count += 1
            for (a, t), x in zip(fields, xs, strict=True):
                rows[a][t] = x
            a, b = rows
            if pf(a) % q or pf(b) % q:
                continue
            boundary += int(pf([x + y for x, y in zip(a, b, strict=True)]) % q == 0)
    assert count * (q * q - 1) * (q - 1) == (q**6 - 1) * (q**5 - 1)
    assert boundary == (q**3 + q**2 + q + 1) * (q**2 + q + 1)
    return count, boundary


def bounds():
    k, d, i = 5, 10, 4
    t = P(k, d) - i
    assert max(P(k, x) + P(k, d - x) for x in range(1, d)) == 10 < t == 11
    assert [(a - 1) * d - m(k, a - 1) + tail(k, d, a, d - 1) for a in range(3, 7)] == [
        8,
        -4,
        -30,
        -75,
    ]
    assert [P(k, x) + x + P(k, d - x) for x in range(1, (d - k) // 2 + 1)] == [11, 9]
    assert d + F(d * d, 4 * k) - t == 4
    assert [
        start(k, 1, x) + start(k, 1, k - x) + F(x * (k - x), k) for x in [1, 2]
    ] == [4, 6]
    assert not any(list(profiles(k, 2, 0, F(n))) for n in range(i))
    assert len(list(profiles(k, 2, 0, F(i)))) == 1


def calculations():
    bounds()
    for q in (2, 3):
        print("field size, all, bad", q, *pencil_check(q))
    N, e = lines(5), MODELS[5][2]
    full = comb(6, 2)
    flags = 4 * 3
    assert full - flags == sum(
        len(set(a + b)) == 4 for a, b in combinations(combinations(range(4), 2), 2)
    )
    assert sign(3 + 2 * (6 - 2)) == -1
    width = (m(5, 1) + 5 + (1 - 4)) - 1
    assert width == 6 and sign(2 + width - 1) == -1
    # Open terms before matching missed evaluations.
    generic = (3 * width - 2) * N * (N - 1)
    equal = 3 * (width + 2 - 5) * N
    excess = (4 * e - 2 * N) * 3 + 3 * 5 * N
    skew = 2 * N * (N - 1)
    pencils = (full - flags) * e
    # Recompute by restoring all deleted pencils and zero pushouts.
    total = -(generic + equal + excess + skew + pencils)
    assert total == -full * e - 3 * width * N * N
    return {
        "point_pencils": -pencils,
        "distinct_lines": -generic,
        "equal_lines": -equal,
        "collinear": -excess,
        "skew_mark": -skew,
        "correction": total,
    }


def run(src, dest):
    g = calculations()
    k, d, i = 5, 10, 4
    old = {
        int(t["loss"]): int(t["B"])
        for t in read(src / "curve_constants.csv")
        if int(t["d"]) == d
    }
    h = {
        int(t["j"]): int(t["Omega"])
        for t in read(src / "X5_r1_j1000.csv")
        if t["d"] == "0"
    }
    ordinary = planar(k, d, i)
    assert ordinary == [-(10 - z) * h[z] for z in range(i + 1)]
    assert old == dict(enumerate(ordinary[:i]))
    B = ordinary[i] + g["correction"]
    curve = "b_10_4"
    seq = ordinary[:i] + [B]
    write(
        dest / "ten_factors.csv",
        ["curve", "d", "loss", "regular", *g, "B"],
        [(curve, d, i, ordinary[i], *g.values(), B)],
    )
    _, rows = load(src)
    slots = {
        t["parameter"]: t for t in read(src / "polar.csv") if t["status"] == "free"
    }
    out = []
    for p, w in rows.items():
        used = {a for z, c in w for a in z}
        if used != {curve}:
            continue
        r, x, j = key(slots[p])
        assert (
            x == d and j == floor(start(k, r, d)) + i and not list(covers(k, r, d, j))
        )
        flags = signatures(k, r, d, i)
        assert flags == (("full", 0, d, 0, 0),)
        local = {(0, z): int(z == 0) for z in range(5)} | {
            (d, z): v for z, v in enumerate(seq)
        }
        value, _ = evaluate(k, r, d, i, flags, local)
        assert value == at(w, {curve: B})
        V = support(k, r, d)
        signed = sign(V - 1) * (V - i)
        independent = signed * sum(
            points(MODELS[k][2], i - z) * v for z, v in enumerate(seq)
        )
        assert independent == value
        out.append([r, x, j, lead(k, r, x) + j, p, signed, value])
    assert sorted(t[0] for t in out) == [7, 8, 9, 10]
    print(g, B, sorted(out))
    write(
        dest / "ten_candidates.csv",
        "r d j q_power parameter signed_width Omega",
        sorted(out),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--dest", type=Path, required=True)
    run(folder("X5"), p.parse_args().dest)
