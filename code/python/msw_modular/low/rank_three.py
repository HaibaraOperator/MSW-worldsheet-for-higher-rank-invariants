"""Reconstruct the affine rank-three MSW functions, given full lower ranks."""

from fractions import Fraction as Q
from itertools import product

from geometry import MODELS, delta, exact, limit, sign
from lattice11 import g11, g21
from primitive import mul
from rank_two import particular
from triple import g111

from basis import evaluate, linear_combination


def cover(k, d, j, h):
    if d % 3:
        return Q(0)
    a = d // 3
    g = (j + delta(k, 3, d) - k) / 3 - delta(k, 1, a)
    return Q(h[a][int(g)], 9) if g >= 0 and g.denominator == 1 else Q(0)


def fold(x, k):
    return min(x % k, (-x) % k)


def power(k, r, d):
    return delta(k, r, d) - limit(k, r)


def add(out, kernel, scale, shift, *args):
    s, t = kernel
    i = exact(shift + s)
    if i < 0 or i + len(t) < len(out):
        raise ArithmeticError(("wrong precision", i, len(t), len(out)))
    if i >= len(out):
        return
    t = t[: len(out) - i]
    for v in args:
        t = mul(t, v)
    for j, x in enumerate(t):
        out[i + j] += scale * x


def pair_blocks(k, n, h, sol2):
    """The rank-two pure modular block in the three-charge normalization."""
    blocks = []
    for d in range(k + 1):
        b = k - d
        row = dict(zip(sol2, evaluate(k, 2, d, n, sol2.values()), strict=True))
        for v in row.values():
            for j in range(n + 1):
                v[j] *= sign(b)
        const = row["constant"]
        for j, x in enumerate(particular(k, d, n, h)):
            const[j] += sign(b) * x
        for a in range(k):
            l, r = fold(a, k), fold(b - a, k)
            add(
                const,
                g11(k, 2 * a - b, n),
                -1,
                power(k, 1, l) + power(k, 1, r) - power(k, 2, d),
                h[l],
                h[r],
            )
        blocks.append(row)
    return blocks


def anomaly(k, n, h, sol2, pair=g21):
    blocks = pair_blocks(k, n, h, sol2)
    parts = []
    for d in range(3 * k // 2 + 1):
        lam = -d
        terms = {c: [Q(0)] * (n + 1) for c in sol2}
        for b in range(2 * k):
            a = fold(lam - b, k)
            v = fold(k - b, 2 * k)
            s = power(k, 1, a) + power(k, 2, v) - power(k, 3, d)
            kernel = pair(k, 3 * b - 2 * lam, n)
            for c, row in blocks[v].items():
                add(terms[c], kernel, 2, s, h[a], row)
        for a, b in product(range(k), repeat=2):
            t = (lam - a - b) % k
            reps = [fold(e, k) for e in (a, b, t)]
            s = sum(power(k, 1, x) for x in reps) - power(k, 3, d)
            kernel = g111(k, lam, (a, b, t), n)
            add(terms["constant"], kernel, 1, s, *(h[x] for x in reps))
        parts.append(terms)
    return parts


def affine(k, n, h, sol2, info, directions, pair=g21):
    M, inv, known, free, dep, C = info
    P = anomaly(k, n, h, sol2, pair)
    dependent = dep[0]
    assert C[dependent] == 1
    corr = {(d, j): cover(k, d, j, h) if j >= 0 else 0 for d, j in M}
    sol = {}
    rhs = {}
    for name in sol2:
        base = name == "constant"
        A = {(d, j): P[d][name][j] if j >= 0 else 0 for d, j in M}
        vals = {t: (known.get(t, corr[t]) if base else 0) - A[t] for t in inv}
        sol[name] = linear_combination(inv, vals)
        rhs[name] = exact(
            sum(
                C.get(t, 0) * (A[t] - (known.get(t, corr[t]) if base else 0)) for t in M
            )
        )
    sol.update(directions)
    for d, j in free:
        rhs[f"u_{d}_{j}"] = -exact(C.get((d, j), 0))
    print(
        MODELS[k][0],
        "rank 3 dependent integer coefficient",
        dependent,
        {c: rhs[c] for c in sol2},
        flush=True,
    )
    data = []
    for d in range(3 * k // 2 + 1):
        terms = dict(zip(sol, evaluate(k, 3, d, n, sol.values()), strict=True))
        for c, v in P[d].items():
            for j in range(n + 1):
                terms[c][j] += v[j]
        for j in range(n + 1):
            t = d, j
            bar = terms["constant"][j]
            shift = cover(k, d, j, h)
            coefs = {
                c: exact(seq[j] - (shift if c == "constant" else 0))
                for c, seq in terms.items()
            }
            if t in known:
                assert bar == known[t] and not any(
                    v for c, v in coefs.items() if c != "constant"
                )
            elif t in free:
                assert (
                    coefs[f"u_{d}_{j}"] == 1
                    and sum(abs(x) for x in coefs.values()) == 1
                )
            elif t == dependent:
                assert coefs == rhs
            data.append(
                (
                    MODELS[k][0],
                    3,
                    d,
                    (-d) % (3 * k),
                    j,
                    j + power(k, 3, d),
                    bar,
                    shift,
                    *coefs.values(),
                )
            )
    return P, sol, data
