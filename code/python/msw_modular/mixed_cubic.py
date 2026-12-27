"""Linear and quadratic columns on the first cubic. See MIXED_CUBIC.md."""

import argparse
from collections import Counter, defaultdict
from itertools import combinations, combinations_with_replacement, product
from math import comb
from pathlib import Path

from charged import load
from common import name, read, write
from cubic_cap_height import support
from dual_curves import atom, hyp, lin_sum, lin_value
from incidence import P, sign
from lift import m
from neutral_frames import factors
from quadric_cuts import HEADERS, bridge, nested, width
from quadric_cuts_height import cubic, onset
from quadric_line import coefficient
from restricted import folder
from shared import curve
from surface_flags import threshold


def hilbert(k, s, t):
    """Two generator lists for the ideals of degree 3k and 7k."""
    for gens, syz, d, g in [((2, 2, 2), (3, 3), 3, 5), ((3, 3, 3), (4, 5), 7, 18)]:
        assert len(gens) == len(syz) + 1 and sum(syz) == sum(gens)
        for j in range(6, 13):
            value = (
                m(k, j) - sum(m(k, j - i) for i in gens) + sum(m(k, j - i) for i in syz)
            )
            assert value == d * k * j - g * k
    assert m(k, 4) + m(k, 5) - 3 * m(k, 3) == 18 * k
    assert s == m(k, 1) and t == m(k, 2)


def nets(s):
    # Three monomial quadrics without a common factor and with two
    # independent linear syzygies. See the degree 3k computation.
    quad = list(combinations_with_replacement(range(s), 2))
    proper = 0
    for row in combinations(quad, 3):
        if set.intersection(*map(set, row)):
            continue
        spans = {tuple(sorted((*q, h))) for q in row for h in range(s)}
        proper += int(len(spans) == 3 * s - 2)
    flags = comb(s, 2) * (s - 2)
    # A separate enumeration at the source and target weights.
    trees = sum(
        i != j and i != u and j != v for i, j, u, v in product(range(s), repeat=4)
    )
    assert not trees % 2 and proper + flags == trees // 2 + comb(s, 3)
    return proper, flags


def matrices(k, out):
    s, t = m(k, 1), m(k, 2)
    hilbert(k, s, t)
    proper, flags = nets(s)
    # Fix the three independent linear coordinates. The special weights
    # give projective lines after quotienting the diagonal copy.
    monomials = list(combinations_with_replacement(range(s), 2))
    if t > len(monomials):
        assert k == 3 and t == len(monomials) + 1
        monomials.append((s,))
    pieces = defaultdict(int)
    for a in range(3):
        for b in monomials:
            weight = [b.count(j) - int(j == a) for j in range(s + 1)]
            pieces[tuple(weight)] += 1
    assert Counter(pieces.values()) == +Counter({1: 3 * (t - s), 3: s})
    single = sum(n == 1 for n in pieces.values())
    repeated = sum(n == 3 for n in pieces.values())
    lines = single + 3 * repeated
    planes = (2 - 3) * repeated
    fibre = single + 2 * repeated
    assert (lines, planes, fibre) == (3 * t, -s, 3 * t - s)
    dim = 3 * (s - 3) + fibre - 1
    reduced = comb(s, 3) * (fibre - lines - planes)
    compact = comb(s, 3) * fibre
    assert reduced == 0
    data = (
        name(k),
        s,
        t,
        proper,
        flags,
        comb(s, 3),
        single,
        repeated,
        lines,
        planes,
        dim,
        reduced,
        compact,
        sign(dim) * compact,
    )
    write(
        out / "mixed_cubic_matrices.csv",
        "X linear quadrics scrolls scroll_flags bases single_weights double_weights common_quadric common_linear_only dimension proper compact signed_compact",
        [data],
    )
    return sign(k) * (proper + flags), sign(dim) * compact


def prepare(k, out):
    model = name(k)
    n, i = 7 * k, 10 * k
    assert cubic(k, n) == i and P(k, n) - i == 18 * k
    logs = defaultdict(list)
    e, q, xs, method, status = support(k, n, logs)
    assert method == "mixed" and status == "passed"
    assert xs == ((0, 1, 5) if k == 5 else (0, k))
    assert e == 3 * k - 1 and k + 2 * max(xs) == e + 1
    assert threshold(k, n, 3 * k) == 9 * k and q > k
    assert onset(k, n, k) == i and onset(k, n, 0) == 9 * k
    assert onset(k, n, 2 * k) == i and 3 * (2 * k) + 3 * k >= n
    assert all(onset(k, n, x) > i for x in range(k + 1, 2 * k))
    assert not any(onset(k, n, x) < i for x in range(1, k + 1))
    write(
        out / "mixed_cubic_height.csv",
        "X degree loss genus_minus_one plane_cut min_residual residuals support",
        [(model, n, i, 18 * k, e, q, " ".join(map(str, xs)), status)],
    )
    for key, rows in logs.items():
        if rows:
            write(out / f"mixed_cubic_{key}.csv", HEADERS[key], rows)
    scroll, matrix = matrices(k, out)
    weights = Counter()
    details = []
    for x in xs:
        f = onset(k, n, x)
        for c in range(i - f + 1):
            l = i - f - c
            if l and not x:
                continue
            v, rec = coefficient(k, n, x, c, limit=k)
            weights[x, l] += v
            details.append((model, n, i, l, *rec))
    assert weights[k, 0] == sign(k) * m(k, 2) * (m(k, 2) + k)
    write(
        out / "mixed_cubic_weights.csv",
        "X degree loss residual_loss x onset c d grade width index projective primitive pairs coefficient",
        details,
    )
    flags = [(model, n, i, *z) for z in nested(k, n, i)]
    assert len(flags) == int(k == 5)
    write(
        out / "mixed_cubic_nested.csv",
        "X degree loss x w z onset outer_loss inner_loss residual_loss outer inner coefficient",
        flags,
    )
    return e, scroll, matrix, weights


def emit(k, src, out, prepared, gv):
    model = name(k)
    n, i = 7 * k, 10 * k
    e, scroll, matrix, weights = prepared
    _, known = load(k, src, gv)
    assert known[k, 0] == {None: comb(m(k, 1), 2)}
    old = hyp(k, 3 * k, k, k - 1, known)
    V = lin_sum([(1, known[3 * k, k]), (-1, old)])
    assert V == {None: scroll}
    W = width(k, n, 3 * k, 0)
    assert W == m(k, 1) * (m(k, 1) + 3 * k)
    plane = hyp(k, n, i, e, known)
    quadric = lin_sum((v, atom(z, known)) for z, v in weights.items())
    ordered = lin_sum((v, atom(z, known)) for z, v in bridge(k, n, i).items())
    assert not (quadric.keys() | ordered.keys()) - {None}
    row = lin_sum([(1, plane), (1, quadric), (1, ordered), (W, V), (matrix, {None: 1})])
    missing = len(row.keys() - {None})
    assert not gv or missing == 0
    tag = "mixed_cubic_gv" if gv else "mixed_cubic"
    use = "new"
    v = row.get(None, 0)
    if (n, i) in known:
        assert known[n, i] == row
        use = "check"
    write(
        out / (tag + ".csv"),
        "X degree loss plane_constant quadric nested plane_width residual net_contribution signed_compact proper_constant restored_constant unresolved B status",
        [
            (
                model,
                n,
                i,
                plane.get(None, 0),
                quadric[None],
                ordered.get(None, 0),
                W,
                scroll,
                W * scroll,
                matrix,
                v - matrix,
                v,
                missing,
                v if not missing else "",
                use,
            )
        ],
    )
    terms = []
    if use == "new":
        for w, c in sorted(row.items(), key=lambda z: z[0] or (-1, -1)):
            assert w is None or (w[0] <= e and w not in known)
            terms.append((model, n, i, curve(*w) if w else "", c))
    write(out / (tag + "_terms.csv"), "X degree loss factor coefficient", terms)
    print(model, tag, use, missing, "inputs", v, "constant", flush=True)
    return row


def run(k, dest=None, gv=False):
    src = folder(name(k))
    out = src if dest is None else dest / name(k)
    out.mkdir(exist_ok=True, parents=True)
    prepared = prepare(k, out)
    geom = emit(k, src, out, prepared, False)
    if gv:
        numeric = emit(k, src, out, prepared, True)
        val = lin_value(geom, factors(k, src, True))
        assert numeric == {None: val}
        rows = []
        for t in read(src / "dual_gv_curves.csv"):
            if (int(t["degree"]), int(t["loss"])) == (7 * k, 10 * k):
                assert t["status"] == "series" and int(t["B"]) == val
                rows.append(
                    (
                        name(k),
                        7 * k,
                        10 * k,
                        val - prepared[2],
                        prepared[2],
                        val,
                        t["B"],
                        0,
                    )
                )
        assert len(rows) == int(k != 5)
        write(
            out / "mixed_cubic_checks.csv",
            "X degree loss proper signed_compact restored series difference",
            rows,
        )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--gv", action="store_true")
    p.add_argument("--dest", type=Path)
    p.add_argument("--k", type=int, nargs="+", choices=(2, 3, 5), default=(2, 3, 5))
    a = p.parse_args()
    for k in a.k:
        run(k, a.dest, a.gv)
