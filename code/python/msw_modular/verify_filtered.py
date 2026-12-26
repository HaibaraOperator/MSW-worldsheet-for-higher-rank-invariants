"""Check the filtered map exclusions using the unexpanded Chern inequality."""

import argparse
from math import ceil, floor
from pathlib import Path

# isort: off
from common import F, read, write, name
from incidence import start, support
from geometry import MODELS
from restricted import folder


def verify_side(k, r, d, i, sign, n0, a0, p):
    """Enumerate by denominator and solve by increasing the total denominator."""
    b = F(d, k * r) - F(r, 2)
    q = F(r * r, 4) - 6 * (start(k, r, d) + i) / (k * r)
    assert q > 0
    scale = b.denominator
    total = int((a0 - b * n0) * scale)
    assert total > 0 and total == scale * (a0 - b * n0)
    choices = []
    for j in range(1, total + 1):
        x = F(j, scale)
        limit = 0
        while q * (limit + 1) ** 2 - 2 * p * (limit + 1) <= x * x:
            limit += 1
        for n in range(-limit, limit + 1):
            a = x + b * n
            if a.denominator != 1:
                continue
            a = int(a)
            shift = F(k * a, 2)
            middle = k * b * a + k * (q - b * b) * n / 2
            left, right = sorted((middle, middle + k * sign * p))
            for h0 in range(ceil(left - shift), floor(right - shift) + 1):
                h = h0 + shift
                delta = (a * k) ** 2 - 2 * n * k * h
                if delta < 0:
                    continue
                W = h - k * b * a + k * b * b * n / 2
                u = sign * (W / k - q * n / 2)
                assert 0 <= u <= p
                top = (q * delta + 4 * W * W) / (6 * k * x)
                chi = (
                    top
                    + b * h
                    - k * b * b * a / 2
                    + k * b**3 * n / 6
                    + F(MODELS[k][1] * a, 12)
                )
                choices.append((j, n, a, h, u, chi))
    state = [{} for _ in range(total + 1)]
    state[0][0, F(0)] = (0, ())
    for j, memo in enumerate(state):
        for (n, p0), (chi, pieces) in memo.items():
            for el in choices:
                step, rank, _deg, _h, u, v = el
                if step + j > total or p0 + u > p:
                    continue
                new = state[step + j]
                key = n + rank, p0 + u
                value = (chi + floor(v), pieces + (el,))
                if key not in new or new[key][0] < value[0]:
                    new[key] = value
    best, terms = state[total].get((n0, p), (None, ()))
    assert not terms or sum(z[2] for z in terms) == a0
    return best, terms, len(choices), sum(len(x) for x in state)


def main(k, path):
    result = []
    for a in read(path / "filtered_axes_chern.csv"):
        r, d, j, i, twist = map(int, (a["r"], a["d"], a["j"], a["loss"], a["a"]))
        p = F(a["numerator"])
        assert F(a["L"]) - int(a["x"]) == F(a["R"]) - int(a["y"]) == p * k
        parts = []
        for s, n, z, field in (
            (1, 2, twist, "positive"),
            (-1, -2, r - twist, "negative"),
        ):
            top, el, N, C = verify_side(k, r, d, i, s, n, z, p)
            assert ("" if top is None else str(top)) == a[field]
            parts.append(top)
            for t, (step, rank, h, H, u, x) in enumerate(el, 1):
                result.append(
                    (
                        name(k),
                        r,
                        d,
                        j,
                        i,
                        s,
                        p,
                        N,
                        C,
                        top,
                        t,
                        rank,
                        h,
                        H,
                        u,
                        x,
                        floor(x),
                    )
                )
        if None not in parts:
            gap = support(k, r, d) - i - sum(parts)
            assert gap == int(a["gap"]) > 0
    write(
        path / "filtered_axes_bounds.csv",
        "X r d j loss sign numerator choices states maximum piece rank c1 Hch2 u chi_ceiling floor",
        result,
    )
    print(name(k), len(result), "maximizing pieces verified")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--dest", type=Path)
    a = p.parse_args()
    for k in (3, 5):
        main(k, folder(name(k)) if a.dest is None else a.dest / name(k))
