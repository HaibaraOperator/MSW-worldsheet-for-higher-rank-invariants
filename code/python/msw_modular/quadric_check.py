"""Compare the nested counts with the optional GV series below the cubic cutoff."""

import argparse
from math import floor
from pathlib import Path

from common import ROOT, name, read, write
from dual_curves import hyp
from gv_series import inputs, product, recurse
from incidence import P, sign, start
from lift import m
from neutral_frames import factors
from quadric_cuts_height import cubic, entered, onset
from quadric_line import coefficient
from restricted import folder
from surface_flags import primitive, reverse, threshold


def octic(k, src, root, out, B):
    """Degree twenty requires only losses 0, 1, 2 from earlier equations."""
    n = 20
    assert k == 2
    raw, _, skipped = inputs(k, root, n)
    assert [
        (d, g) for d in range(1, n + 1) for g in range(P(k, d) + 2) if (d, g) not in raw
    ] == [(20, 109), (20, 110), (20, 111)]
    e = 8
    known = {}
    for i in range(3):
        assert reverse(k, n, i, e, ideal=True)
        row = hyp(k, n, i, e, {z: {None: v} for z, v in B.items()})
        assert row.keys() == {None}
        known[n, i] = row[None]
    values, G, I = recurse(k, raw, known, n, 128)
    assert len(I) == skipped[n] == 3 and values == product(k, G, n, 128)
    for z, v in B.items():
        if z in values:
            assert v == values[z]
    write(
        out / "quadric_check_octic.csv",
        "X degree loss B source genus inferred_GV",
        (
            (
                name(k),
                n,
                i,
                values[n, i],
                "flag_input" if i < 3 else "series",
                P(k, n) + 1 - i if i < 3 else "",
                I[n, P(k, n) + 1 - i] if i < 3 else "",
            )
            for i in range(129)
        ),
    )
    return {z: v for z, v in values.items() if z[0] == n}


def weight(k, n, x, j):
    u = n - x
    d = min(u % k, (-u) % k)
    head = m(k, 1) + P(k, u) - u
    assert head - x - j > 0
    return (
        sign(threshold(k, n, x) + head - x - 1)
        * (head - x - j)
        * primitive(k)[d, floor(start(k, 1, d)) + j]
    )


def ordered(k, n, i, B):
    """Enumerate the two primitive quotients by their degrees before folding."""
    value = 0
    for z in range(1, n):
        for w in range(1, n - z):
            x = n - w - z
            if not (z > w + k and w > x + k and 2 * (n - z) >= n - k):
                continue
            f = threshold(k, n, x + w) + threshold(k, x + w, x)
            for a in range(i - f + 1):
                v = weight(k, n, x + w, a)
                for b in range(i - f - a + 1):
                    value += v * weight(k, x + w, x, b) * B[x, i - f - a - b]
    return value


def run(k, root, dest):
    src = folder(name(k))
    out = src if dest is None else dest / name(k)
    B = factors(k, src, True)
    sources = {
        (int(t["degree"]), int(t["loss"])): t["status"]
        for t in read(src / "dual_gv_curves.csv")
    }
    if k == 2:
        extra = octic(k, src, root, out, B)
        B.update(extra)
        sources.update({z: "series" for z in extra if z[1] > 2})
    rules = {z: {None: w} for z, w in B.items()}
    approved = {
        (int(t["degree"]), int(t["loss"])): t for t in read(src / "quadric_cuts_gv.csv")
    }
    results = []
    for n in range(6 * k, 10 * k + 1):
        e = (n - k - 1) // 2
        for i in range(onset(k, n, 0), cubic(k, n)):
            z = n, i
            if z not in sources:
                continue
            p = hyp(k, n, i, e, rules)
            assert not p.keys() - {None}
            xs = entered(k, n, i)
            raw = p.get(None, 0) + sum(
                coefficient(k, n, x, i - onset(k, n, x) - b, limit=max(xs))[0] * B[x, b]
                for x in xs
                for b in range(i - onset(k, n, x) + 1)
                if x or not b
            )
            addition = ordered(k, n, i, B)
            if z in approved:
                row = approved[z]
                assert (
                    int(row["nested"]) == addition and int(row["B"]) == raw + addition
                )
            assert raw + addition == B[z], (name(k), z, raw, addition, B[z])
            results.append(
                (
                    name(k),
                    n,
                    i,
                    raw,
                    addition,
                    raw + addition,
                    B[z],
                    raw + addition - B[z],
                    sources[z],
                    int(z in approved),
                )
            )
    write(
        out / "quadric_check.csv",
        "X degree loss before nested after series difference source in_quadric_cuts",
        results,
    )
    print(
        name(k),
        "checked",
        len(results),
        "nested",
        sum(bool(t[4]) for t in results),
        flush=True,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", type=Path, default=ROOT.parents[2] / "data" / "GV&PT")
    p.add_argument("--k", type=int, nargs="+", choices=[2, 3, 5], default=[2, 3, 5])
    p.add_argument("--dest", type=Path)
    a = p.parse_args()
    for k in a.k:
        run(k, a.root, a.dest)
