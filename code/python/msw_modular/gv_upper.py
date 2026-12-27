"""Propagate the permitted GV series through degree 44 on X5 and 30 on X6."""

import argparse
from collections import Counter, defaultdict
from math import comb
from pathlib import Path

from charged import load
from combined import height_rules
from common import ROOT, name, read, write
from dual_curves import hyp
from gv_series import inputs, product, recurse
from incidence import P, sign
from quadric_cuts_height import onset
from quadric_frames import section
from restricted import folder
from shared import curve


def initial(
    k, src, out, cap=False, mixed=False, growth=False, linked=False, pencils=False
):
    B, _ = load(k, src, True)
    for key, row in height_rules(
        src,
        True,
        k == 5,
        True,
        True,
        cuts=True,
        cap=cap,
        mixed=mixed,
        growth=growth,
        linked=linked,
        pencils=pencils,
    ).items():
        assert not row.keys() - {None}
        d, i = map(int, key.split("_")[1:])
        v = row.get(None, 0)
        assert B.setdefault((d, i), v) == v
    # Fill only the earlier part of the same verified short presentation.
    bridge = []
    for d in [29, 30] if k == 3 else []:
        first = min(
            int(t["loss"])
            for t in read(src / "quadric_cuts_gv.csv")
            if int(t["degree"]) == d
        )
        f = onset(k, d, 0)
        e = (d - k - 1) // 2
        limit = min(onset(k, d, x) for x in range(1, (d - 2 * k - 1) // 2 + 1))
        assert first == limit
        rules = {z: {None: v} for z, v in B.items()}
        for i in range(first):
            row = hyp(k, d, i, e, rules)
            assert not row.keys() - {None}
            extra = section(k, d, i - f)[0] if i >= f else 0
            v = row.get(None, 0) + extra
            if (d, i) not in B:
                bridge.append((name(k), d, i, e, row.get(None, 0), extra, v))
            assert B.setdefault((d, i), v) == v
    if bridge and not cap:
        write(
            out / "gv_upper_initial.csv",
            "X degree loss plane_cut plane quadric B",
            bridge,
        )
    return B


def accumulate(row, source, scalar):
    if not scalar:
        return
    for key, v in source.items():
        row[key] += scalar * v


def clean(row):
    return {u: v for u, v in row.items() if v}


def derivatives(k, last, depth, raw, free, base):
    """Because 2*d_min>last, every coefficient is affine and all covers are fixed."""
    first = min(d for d, i in free)
    assert 2 * first > last
    D, log, G = {}, {}, {}
    for d in range(first, last + 1):
        h = P(k, d)
        lower = [Counter() for _ in range(depth + 1)]
        # Differentiate the exponential, multiplying each varying log term
        # by a series coefficient of strictly smaller, fully fixed degree.
        for a in range(first, d):
            b = d - a
            shift = h - P(k, a) - P(k, b)
            assert shift >= 0 and b < first
            for j, row in enumerate(log[a]):
                if not row or j + shift > depth:
                    continue
                for i in range(depth + 1 - j - shift):
                    accumulate(lower[i + j + shift], row, sign(shift) * base[b, i])
        C = [Counter() for _ in range(depth + 1)]
        for i in range(depth + 1):
            g = h + 1 - i
            if g >= 0 and (d, g) not in raw:
                assert g >= 1
                # A free B has derivative 1 on its own coordinate, an
                # independently supplied B has derivative zero.
                target = Counter({(d, i): 1}) if (d, i) in free else Counter()
                accumulate(target, C[i], -1)
                accumulate(target, lower[i], -1)
                coeff = G[d, g] = {u: sign(i) * v for u, v in clean(target).items()}
                for j in range(i, min(depth, i + 2 * g - 2) + 1):
                    accumulate(C[j], coeff, sign(j) * comb(2 * g - 2, j - i))
            C[i] = clean(C[i])
            accumulate(lower[i], C[i], 1)
            D[d, i] = clean(lower[i])
            if (d, i) in free:
                assert D[d, i] == {(d, i): 1}
        log[d] = C
    return D, G


def run(
    k, root, dest, cap=False, mixed=False, growth=False, linked=False, pencils=False
):
    if pencils:
        assert k == 5
        linked = True
    if linked:
        assert k == 5
        growth = True
    if growth:
        cap = True
        mixed = k == 5
    if mixed:
        assert k == 5
        cap = True
    model = name(k)
    src = folder(model)
    out = src if dest is None else dest / model
    previous, last = (27, 30) if k == 3 else (35, 44)
    depth = P(k, last) + 1
    before = initial(k, src, out, cap, mixed, growth, linked, pencils)
    tag = (
        "gv_pencils"
        if pencils
        else "gv_linked"
        if linked
        else "gv_prefix"
        if growth
        else "gv_mixed"
        if mixed
        else "gv_cap"
        if cap
        else "gv_upper"
    )
    lo = 27 if k == 3 else 34
    emit_from = lo if cap else previous + 1
    raw, counts, skipped = inputs(k, root, last)
    free = sorted(
        (d, P(k, d) + 1 - g)
        for d in range(1, last + 1)
        for g in range(P(k, d) + 2)
        if (d, g) not in raw and (d, P(k, d) + 1 - g) not in before
    )
    if cap:
        assert min(d for d, i in free) == (29 if k == 3 else 35)
    else:
        assert min(d for d, i in free) == lo
    if mixed:
        assert (35, 50) in before and (35, 51) in free
    zeros = dict.fromkeys(free, 0)

    def evaluate(data):
        b, G, c = recurse(k, raw, before | data, last, depth)
        assert all(b[z] == v for z, v in (before | data).items() if z in b)
        assert b == product(k, G, last, depth)
        return b, c

    base, C = evaluate(zeros)
    print(
        model,
        "through degree",
        last,
        "derivative and product",
        len(base),
        "inputs",
        len(free),
        flush=True,
    )
    D, H = derivatives(k, last, depth, raw, set(free), base)
    assert all(not D.get(z) for z in before)
    for n in (1, 2):
        v = {u: sign(j + n) * (j + 1) ** (n + 1) for j, u in enumerate(free)}
        b, c = evaluate(v)
        for known, trial, resp in [(base, b, D), (C, c, H)]:
            assert known.keys() == trial.keys()
            for z, w in known.items():
                assert (
                    w + sum(s * v[u] for u, s in resp.get(z, {}).items()) == trial[z]
                ), z
        print(
            model,
            "sample",
            n,
            "all series and connected coefficients agree",
            flush=True,
        )

    def rows(d, j, values, deltas):
        yield (model, d, j, "", values[d, j])
        for key, a in sorted(deltas.get((d, j), {}).items()):
            yield (model, d, j, curve(*key), a)

    def compare(label, column, values, slopes):
        old = defaultdict(Counter)
        for item in read(src / (label + ".csv")):
            z = int(item["degree"]), int(item[column])
            v = int(item["coefficient"])
            w = item["factor"]
            if cap and w:
                u = tuple(map(int, w.split("_")[1:]))
                if u in before:
                    w = ""
                    v *= before[u]
            old[z][w] += v
        for z in old:
            assert {t[3]: t[4] for t in rows(*z, values, slopes)} == dict(old[z]), z
        print(model, "matches", label, len(old), flush=True)

    for earlier in (
        ("gv_affine", "gv_upper", "gv_cap", "gv_mixed", "gv_prefix", "gv_linked")
        if pencils
        else ("gv_affine", "gv_upper", "gv_cap", "gv_mixed", "gv_prefix")
        if linked
        else ("gv_affine", "gv_upper", "gv_cap", "gv_mixed")
        if growth and mixed
        else ("gv_affine", "gv_upper", "gv_cap")
        if mixed or growth
        else ("gv_affine", "gv_upper")
        if cap
        else ("gv_affine",)
    ):
        compare(earlier + "_terms", "loss", base, D)
        if cap:
            compare(earlier + "_connected", "genus", C, H)
    write(
        out / f"{tag}_seeds.csv",
        "X degree loss missing_genus factor",
        ((model, d, i, P(k, d) + 1 - i, curve(d, i)) for d, i in free),
    )
    write(
        out / f"{tag}_terms.csv",
        "X degree loss factor coefficient",
        (
            t
            for d in range(emit_from, last + 1)
            for i in range(P(k, d) + 2)
            if (d, i) not in before and (d, i) not in zeros
            for t in rows(d, i, base, D)
        ),
    )
    write(
        out / f"{tag}_connected.csv",
        "X degree genus factor coefficient",
        (t for d, g in sorted(C) if d >= emit_from for t in rows(d, g, C, H)),
    )
    write(
        out / f"{tag}_sources.csv",
        "X degree genus_cap periods integration CYCLOPS bound wall_skipped inferred free",
        (
            (
                model,
                d,
                P(k, d) + 1,
                *(
                    counts[d, tag]
                    for tag in ("periods", "integration", "CYCLOPS", "bound")
                ),
                skipped[d],
                sum(j == d for j, g in C),
                sum(j == d for j, i in free),
            )
            for d in range(1, last + 1)
        ),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", type=Path, default=ROOT.parents[2] / "data" / "GV&PT")
    p.add_argument("--k", type=int, nargs="+", choices=[3, 5], default=[3, 5])
    p.add_argument("--dest", type=Path)
    p.add_argument(
        "--cubic-cap",
        action="store_true",
        help="Incorporate the conditional ground cubic inputs and export gv_cap_*",
    )
    p.add_argument(
        "--mixed-cubic",
        action="store_true",
        help="Include the degree 35 matrix contribution for X5 and export gv_mixed_*",
    )
    p.add_argument(
        "--prefix-cuts",
        action="store_true",
        help="Add the weighted and prefix tests on X5 and X6",
    )
    p.add_argument(
        "--linked-cubic",
        action="store_true",
        help="Include the residual cubic pencils on X5",
    )
    p.add_argument(
        "--residual-pencils",
        action="store_true",
        help="Use the extended cubic series on X5",
    )
    a = p.parse_args()
    for k in a.k:
        run(
            k,
            a.root,
            a.dest,
            a.cubic_cap or a.mixed_cubic,
            a.mixed_cubic and k == 5,
            a.prefix_cuts or a.linked_cubic,
            a.linked_cubic and k == 5,
            a.residual_pencils and k == 5,
        )
