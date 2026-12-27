"""Resolve the low-genus GV tail while retaining every missing high-genus coordinate."""

import argparse
from math import comb
from pathlib import Path

# isort: off
from common import ROOT, name, write
from incidence import P
from restricted import folder
from gv_series import inputs, product, recurse
from line_axes import load
from combined import height_rules
from shared import curve


def run(k, root, dest):
    model = name(k)
    src = folder(model)
    out = dest / model if dest is not None else src
    out.mkdir(exist_ok=True, parents=True)
    last = 27 if k == 3 else 35
    depth = P(k, last) + 1
    raw, count, omitted = inputs(k, root, last)
    before, _ = load(k, src, True)
    for key, terms in height_rules(src, True, k == 5, True, True).items():
        if any(x is not None for x in terms):
            continue
        d, i = map(int, key.split("_")[1:])
        v = terms.get(None, 0)
        assert before.setdefault((d, i), v) == v
    free = sorted(
        (d, P(k, d) + 1 - g)
        for d in range(1, last + 1)
        for g in range(P(k, d) + 2)
        if (d, g) not in raw and (d, P(k, d) + 1 - g) not in before
    )
    assert free == (
        [(27, 54)] if k == 3 else [(34, 46), *((35, x) for x in range(50, 56))]
    )
    # No partition here can have two unknown contributions or a multiple
    # cover of one. Both the logarithm and the series are affine.
    assert 2 * min(d for d, i in free) > last
    base = {u: 0 for u in free}

    def specialize(vector, verify=False):
        assert vector.keys() == base.keys()
        values, G, I = recurse(k, raw, before | vector, last, depth)
        if verify:
            assert values == product(k, G, last, depth)
            assert all(values[u] == v for u, v in before.items() if u in values)
        assert all(values[u] == v for u, v in vector.items())
        return values, I

    a, c = specialize(base, True)
    slopes = {}
    for u in free:
        v, g = specialize(base | {u: 1})
        assert a.keys() == v.keys() and c.keys() == g.keys()
        slopes[u] = (
            {t: v[t] - x for t, x in a.items() if x != v[t]},
            {t: g[t] - x for t, x in c.items() if x != g[t]},
        )
    for n in (1, 2):
        sample = {u: (-1) ** (j + n) * (j + 1) ** (n + 1) for j, u in enumerate(free)}
        b, h = specialize(sample, True)
        for part, (reference, trial) in enumerate([(a, b), (c, h)]):
            assert reference.keys() == trial.keys()
            for t, value in reference.items():
                assert (
                    value + sum(sample[u] * slopes[u][part].get(t, 0) for u in free)
                    == trial[t]
                )
    first, j = free[0]
    g = P(k, first) + 1 - j
    assert all(
        slopes[free[0]][0].get((first, i), 0)
        == (-1) ** (i - j) * comb(2 * g - 2, i - j)
        for i in range(j, depth + 1)
    )
    if k == 5:
        assert slopes[34, 46][0][35, 56] == raw[1, 0] == 2875

    def terms(t, part):
        yield "", (a, c)[part][t]
        for u in free:
            v = slopes[u][part].get(t, 0)
            if v:
                yield curve(*u), v

    def coefficients():
        for d in range(first, last + 1):
            j0 = min(i for e, i in free if d == e)
            for i in range(j0, P(k, d) + 2):
                if (d, i) in base:
                    continue
                for factor, value in terms((d, i), 0):
                    yield model, d, i, factor, value

    write(
        out / "gv_affine_terms.csv", "X degree loss factor coefficient", coefficients()
    )
    write(
        out / "gv_affine_seeds.csv",
        "X degree loss missing_genus factor",
        ((model, d, i, P(k, d) + 1 - i, curve(d, i)) for d, i in free),
    )
    write(
        out / "gv_affine_connected.csv",
        "X degree genus factor coefficient",
        (
            (model, d, g, f, v)
            for d, g in sorted(c)
            if d >= first
            for f, v in terms((d, g), 1)
        ),
    )
    write(
        out / "gv_affine_sources.csv",
        "X degree genus_cap periods integration CYCLOPS bound wall_skipped inferred free",
        (
            (
                model,
                d,
                P(k, d) + 1,
                *(
                    count[d, tag]
                    for tag in ("periods", "integration", "CYCLOPS", "bound")
                ),
                omitted[d],
                sum(e == d for e, g in c),
                sum(e == d for e, i in free),
            )
            for d in range(1, last + 1)
        ),
    )
    print(
        model,
        "free",
        free,
        "two nonzero product checks",
        len(a),
        "curve values",
        len(c),
        "inferred connected parameters",
        flush=True,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", type=Path, default=ROOT.parents[2] / "data" / "GV&PT")
    p.add_argument("--k", nargs="+", type=int, choices=(3, 5), default=(3, 5))
    p.add_argument("--dest", type=Path)
    a = p.parse_args()
    for k in a.k:
        run(k, a.root, a.dest)
