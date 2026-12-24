"""Additional small-curve factors for fixed-polynomial incidence calculations.

These are Euler integrals on the local models detailed in FACTORS.md.
Do not fill gaps with a reference curve spectrum.
"""

import sys
from functools import cache
from math import comb
from pathlib import Path

from ambient import WEIGHTS, relative_points, tree_sum, whole
from common import name

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "fixed_msw"))
from branch_lines import graph_conics, incidence_series, partitions
from coefficients import prim, short_curves, small_conics, twisted_cubics
from geometry import MODELS, P, lines, points, sign
from line_ideals import curve_factor
from pencil_marks import octic_low, pencil_euler, primitive_unit, three_marks


@cache
def graph_counts(k, w):
    N = tree_sum(1, w if k == 5 else w[:4], None if k == 5 else k)
    assert N == lines(k)
    if k == 2:
        return whole(N), graph_conics(w[:4])[2]
    C = tree_sum(2, w if k == 5 else w[:4], None if k == 5 else k) - N * tree_sum(
        2, w[:2]
    )
    assert C == small_conics(k)
    T = tree_sum(3, w if k == 5 else w[:4], None if k == 5 else k) - N * tree_sum(
        3, w[:2]
    )
    if k == 3:
        # Each rational integral triple fibre occurs once through normalization.
        h = pencil_euler(3, 7, w)
        assert h % 4 == 0
        T -= h // 4 - N
        return whole(N), whole(C), whole(T)
    assert T == twisted_cubics()
    R = tree_sum(4, w) - N * tree_sum(4, w[:2]) - C * tree_sum(2, w[:2])
    return whole(N), whole(C), whole(T), whole(R)


def product(a, b, L):
    out = [0] * (L + 1)
    for i, t in enumerate(a):
        if t:
            for j in range(min(len(b), L + 1 - i)):
                out[i + j] += t * b[j]
    return out


@cache
def staircase(degree, length):
    """Finite transverse diagram, two ordinary affine ends."""
    out = [0] * (length + 1)
    for shape in partitions(degree, degree):
        cells = [(i, j) for j, w in enumerate(shape) for i in range(w)]
        cost = sum(i + j + 1 for i, j in cells)
        if cost > length:
            continue
        v = [0] * (length + 1)
        v[cost] = sign(degree)
        for i, j in cells:
            hook = shape[j] - i + sum(int(w > i) for w in shape[j + 1 :])
            for _ in range(2):
                for t in range(hook, length + 1):
                    v[t] += v[t - hook]
        for t, y in enumerate(v):
            out[t] += y
    return tuple(out)


def combine(counts, elliptics, degree, L):
    """Convolve disjoint, isolated supports by their degree and absolute chi."""
    unit = [1] + [0] * L

    def mul(a, b):
        out = {}
        for i, u in a.items():
            for j, v in b.items():
                d = i + j
                if d > degree:
                    continue
                z = product(u, v, L)
                if d not in out:
                    out[d] = z
                else:
                    out[d] = [x + y for x, y in zip(out[d], z)]
        return out

    total = {0: unit}
    for d, c in enumerate(counts, 1):
        one = {d * t: staircase(t, L) for t in range(1, degree // d + 1)}
        # Choose j distinct supports, then put a nonempty diagram on each.
        power = {0: unit}
        allc = {0: unit}
        for j in range(1, degree // d + 1):
            power = mul(power, one)
            for e, z in power.items():
                v = allc.setdefault(e, [0] * (L + 1))
                for i, x in enumerate(z):
                    v[i] += comb(c, j) * x
        total = mul(total, allc)
    for d, c in elliptics.items():
        assert degree < 2 * d
        total = mul(total, {0: unit, d: [c] + [0] * L})
    return total


def make_small(k, L):
    counts = graph_counts(k, WEIGHTS[0])
    assert counts == graph_counts(k, WEIGHTS[1])
    N, C = counts[:2]
    e = MODELS[k][2]
    top = len(counts)
    details = {"line": N, "conic": C}
    if k != 2:
        details["space_cubic"] = counts[2]
    if k == 5:
        h = prim(5)
        quartic = counts[3]
        details["space_quartic"] = quartic
        u = []
        for w in WEIGHTS:
            v = [relative_points(i, w) for i in range(5)]
            assert v[:2] == [3, 2 + e] and v[3:] == [v[1], v[0]]
            u.append(v)
        assert u[0] == u[1]
        pencil = [N * x for x in u[0]]
        E = h[1][3] - N * (points(e, 2) + 2 * e + 3 + u[0][2])
        details["elliptic_quartic"] = E
        isolated = combine(counts, {3: C, 4: E}, top, L + 1)
    elif k == 3:
        h = prim(3)
        E = h[0][3] + primitive_unit(3)
        details["elliptic_cubic"] = E
        isolated = combine(counts, {2: N, 3: E}, top, L + 1)
        w = WEIGHTS[0]
        pencil = [pencil_euler(3, i, w) for i in range(9)]
        assert pencil == [pencil_euler(3, i, WEIGHTS[1]) for i in range(9)]
        slope = pencil[7] // 4
        assert all(
            pencil[i] - (pencil[6 - i] if i <= 6 else 0) == (i - 3) * slope
            for i in range(4, 9)
        )
        details["rational_pencil"] = slope - N
        pencil.extend(slope * (i - 3) for i in range(9, L + 1))
        # Remove the simultaneous choice of an elliptic residual and its
        # own graph from the disjoint product. It belongs to the pencil.
        for i, v in enumerate(staircase(1, L + 1)):
            isolated[3][i] -= N * v
    else:
        isolated = combine(counts, {}, top, L + 1)
        pencil = list(incidence_series(L))
        # Both conjugates on the same base line are already in the pencil.
        for i, v in enumerate(product(staircase(1, L + 1), staircase(1, L + 1), L + 1)):
            isolated[2][i] -= (N // 2) * v
    B = {}
    for d in range(top + 1):
        p = P(k, d)
        for i in range(L + 1):
            b = sign(p) * isolated[d][i - p] if i >= p else 0
            if d == top and i < len(pencil):
                b += pencil[i]
            B[d, i] = b
        if d and d < k:
            assert all(B[d, i] == v for i, v in enumerate(short_curves(k, d)))
    if k == 2:
        assert [B[2, i] for i in range(6)] == octic_low(5)
    else:
        for i in range(min(L, 12) + 1):
            assert B[2, i] == curve_factor(k, 2, i, C)
    if k == 3:
        assert B[3, 3] == three_marks(3, h[0][3])
    if k == 5:
        for i in range(10):
            assert B[3, i] == curve_factor(k, 3, i, C, counts[2])
    return B, details


if __name__ == "__main__":
    for k in (5, 3, 2):
        v, h = make_small(k, 40)
        print(name(k), h, [v[max(d for d, _ in v), i] for i in range(8)])
