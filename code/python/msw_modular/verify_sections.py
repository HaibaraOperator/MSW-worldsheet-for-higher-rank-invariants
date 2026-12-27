"""Check the hyperplane section transfers independently of the depth search."""

import argparse
from collections import Counter, defaultdict
from math import ceil, floor
from pathlib import Path

# isort: off
from common import F, key, name, read
from incidence import P, support
from geometry import m, start
from restricted import folder
from verify_filtered import verify_side
from bounds import refined_ch2, primitive_bound


def curve_bound(k, t):
    if t < 0:
        return 0
    if t > k:
        return t - k + curve_bound(k, 2 * k - t)
    if k == 5:
        return max(1, t - 2)
    return 1 + int(t == k)


def surface_bound(k, t):
    return sum(curve_bound(k, e) for e in range(t, -1, -k))


def data(t):
    return (*key(t), int(t["loss"]), t["test"], int(t["x"]), int(t["y"]))


def certify(k, block, rows, level, endpoint=False):
    r, d, _j, i, kind, x0, y0 = block
    ker = kind == "kernel_restriction"
    assert ker or kind == "proper_restriction"
    x, y, c = (x0, y0, d) if ker else (y0, x0, k * r - d)
    beta = F(c, k * r) - F(r, 2)
    D = k * r - c + y
    H = F((k * r - 2 * d) * (r - 1), 2 * r)
    target = support(k, r, c) - i - m(k, r - 1) - P(k, y) + (r - 1) * y
    ss = {
        j
        for j in range(x + 1)
        if j > D + 2 * k * beta or (not ker and j == D + 2 * k * beta)
    }
    assert len(rows) == len(ss)
    for t in rows:
        b = int(t["b"])
        ss.remove(b)
        v = D - b - k
        l = int(t["twist"])
        end = 0 if endpoint else k
        assert end <= v and D <= 13 * k and end <= l * k <= v + k - end
        chi = target + m(k, 1) - P(k, b) - b
        e = chi + l * (k * l - D + b)
        nontrans = [
            (surface_bound(k, l * k - v + w), surface_bound(k, k * (1 - l) + w))
            for w in range(x + 1)
        ]
        assert e > max(a + b0 for a, b0 in nontrans)
        assert (v, target, chi, e, *nontrans[-1]) == tuple(
            int(t[z]) for z in ("v", "M", "chi", "euler", "direct", "dual")
        )
        stop = (ceil(H) - 1 if ker else 0) + level
        assert int(t["cutoff"]) == stop
        minimum = min(
            a
            for a in range(x, 2 * D + k * r + 1)
            if (a > y0 + H if ker else a >= x0 - H)
        )
        assert int(t["min_z"]) == minimum - b
        cap = max(l * k, v + k - l * k)
        assert cap == int(t["max_z"]) <= v + k - end
        found = []
        for a in range(x, D - end + 1):
            z = a - b
            if a < minimum or (z > k * l and v - z < k * (l - 1)):
                continue
            W = D - a
            L = m(k, 1) + P(k, W) - W
            assert W >= end and L == primitive_bound(k, k - W)
            gap = min(L + P(k, a), L + P(k, b) + b + P(k, z)) - target
            if gap < 0:
                continue
            assert a <= stop
            previous = 2 * (x0 + y0) + ker
            later = 2 * (a + y0) if ker else 2 * (x0 + a) + 1
            assert previous < later <= 2 * (ceil(H) - 1 + 2 * level) + 1
            found.append((a, gap))
        assert len(found) == int(t["feasible"])
        assert (t["max_degree"], t["slack"]) == (
            tuple(map(str, max(found))) if found else ("", "")
        )
    assert not ss


def check_chern(k, src, tag):
    occ = Counter()
    for t in read(src / f"{tag}_chern.csv"):
        r, d, _ = key(t)
        i, a, x, y = map(int, (t["loss"], t["a"], t["x"], t["y"]))
        num = (F(t["L"]) - x) / k
        assert num == (F(t["R"]) - y) / k
        A = verify_side(k, r, d, i, 1, 2, a, num)[0]
        C = verify_side(k, r, d, i, -1, -2, r - a, num)[0]
        for u, w in zip((A, C), ("tilt_positive", "tilt_negative"), strict=True):
            assert ("" if u is None else str(u)) == t[w]
        kind = t["reason"]
        occ[kind] += 1
        assert int(t["target"]) == support(k, r, d) - i
        if kind == "tilt":
            assert None in (A, C) or A + C < int(t["target"])
            continue
        assert k == 5 and r == 5 and a == -2
        beta = F(d, k * r) - F(r, 2)
        q = F(r * r, 4) - 6 * (start(k, r, d) + i) / (k * r)
        assert q > max(-2 - beta, beta + 3) ** 2
        assert F(t["L"]) == k * ((-1 - beta) ** 2 - q)
        assert F(t["R"]) == k * (refined_ch2(k, 2, -7) + 7 * beta + beta**2 - q)
        if int(t["positive"]) != A:
            w = P(k, x)
            assert w == P(k, x + k) - x - k
            assert w >= max(P(k, h) + P(k, x - h) for h in range(x + 1))
            n = w + 1 + 2 * m(k, 1) - x + 2
            assert n > 2 and k * refined_ch2(k, n, 2) < k - x
            assert all(
                k * (refined_ch2(k, h, 1) + refined_ch2(k, n - h, 1)) < k - x
                for h in range(2, 1 + n // 2)
            )
            A = w + x - 2 * m(k, 1)
        assert A == int(t["positive"])
        if not y:
            assert kind == "odd_genus" and P(k, 3) < F(3, 2)
            assert k * refined_ch2(k, 3, 1) < F(k, 2) - 3
            continue
        c = 3 + y
        if y == 1:
            assert kind == "odd" and k * refined_ch2(k, 4, 1) < F(k, 2) - 4
            right = m(k, 3) + m(k, 4) + P(k, 4) - 16
        else:
            assert kind == "unit"
            # Li at integral beta and positive parameter tending to zero.
            right = (
                m(k, 3) + m(k, 4) - 3 * c + floor(F((k - 2 * c) ** 2 - k * k, 6 * k))
            )
        C = min(right, C)
        assert C == int(t["negative"]) and int(t["target"]) - A - C == int(t["gap"]) > 0
    return occ


def main(k, src, tag="section_axes", endpoint=False):
    tests = read(src / f"{tag}_tests.csv")
    required = {data(t) for t in tests if t["test"].endswith("_restriction")}
    old = {data(t) for t in read(src / f"{tag}_choices.csv")}
    new = defaultdict(list)
    for t in read(src / f"{tag}_sections.csv"):
        new[data(t)].append(t)
    assert not old & new.keys() and required == old | new.keys()
    levels = {
        (int(t["r"]), int(t["d"])): int(t["layers"])
        for t in read(src / f"{tag}_sectors.csv")
    }
    for block, rows in new.items():
        certify(k, block, rows, levels[block[:2]], endpoint)
    print(
        name(k),
        len(required),
        len(old),
        len(new),
        sum(map(len, new.values())),
        check_chern(k, src, tag),
        flush=True,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--dest", type=Path)
    p.add_argument("--k", nargs="+", type=int, choices=(2, 3, 5), default=(2, 3, 5))
    a = p.parse_args()
    for k in a.k:
        main(k, folder(name(k)) if a.dest is None else a.dest / name(k))
