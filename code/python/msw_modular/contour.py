"""Continue a holomorphic MSW origin by contraction of its unknown Fourier tail."""

from functools import cache
from math import ceil
from time import perf_counter

from common import (
    MODELS,
    ROOT,
    F,
    key,
    lead,
    name,
    read,
    sectors,
    sgn,
    write,
)
from export import directory
from extend_four import fourth
from flint import acb, acb_mat, acb_poly, arb, ctx
from four import cover, lower
from panels import correction, initial

from check_period import I, rat, real


@cache
def rho(k, r):
    D = sectors(k, r)
    m = k * r
    sign = sgn(1 + (2 * k * r**3 + MODELS[k][1] * r) // 12)
    return acb_mat(
        [
            [
                sign
                * (2 if 2 * d not in (0, m) else 1)
                * (2 * arb.pi() * a * d / m).cos()
                / arb(m).sqrt()
                for d in D
            ]
            for a in D
        ]
    )


def action(k, r, tau, h):
    # map a value at -1/tau to tau
    a = -I * tau
    g = rho(k, r) * acb_mat([[p] for p in h])
    return [g[i, 0] * a * a.sqrt() for i in sectors(k, r)]


@cache
def origin(k, r):
    if r == 4:
        t = fourth(k, False)
    elif r == 5:
        t = read(directory(k) / f"{name(k)}_r5_first7.csv")
    elif r == 6:
        t = read(directory(k) / f"{name(k)}_r6_first4.csv")
    else:
        raise ValueError(r)
    return {key(z)[1:]: F(z["bar_Omega_constant"]) for z in t}


@cache
def fixed(k, r, start):
    jet = origin(k, r)
    first = [ceil(-lead(k, r, d)) + start for d in sectors(k, r)]
    q = [acb_poly([rat(jet[d, j]) for j in range(m)]) for d, m in enumerate(first)]

    def eval0(t):
        a = I * 2 * arb.pi() * t
        x = a.exp()
        return [(a * real(lead(k, r, d))).exp() * h(x) for d, h in enumerate(q)]

    return first, eval0


def solve(k, r, m, Y, start, rhs, stop):
    # c[d][j] is a physical coefficient scaled at height Y.
    D = sectors(k, r)
    j0, _ = fixed(k, r, start)
    g = [real(lead(k, r, d) + j0[d]) for d in D]
    const = 2 * arb.pi() * I
    rows = []
    for i, tau, z in rhs:
        phi = [(-const * gi * arb(i) / m).exp() for gi in g]
        t = const * (-1 / tau - I * real(Y))
        q = t.exp()
        M = [(t * gi).exp() for gi in g]
        rows.append((tau, phi, M, q, z))

    def step(c):
        H = [acb_poly(v) for v in c]
        out = [[] for _ in D]
        for tau, phi, M, q, z in rows:
            part = action(k, r, tau, [B * f(q) for B, f in zip(M, H)])
            for d, t in enumerate(part):
                out[d].append(phi[d] * (t + z[d]))
        C = []
        for t in out:
            v = acb.dft([*t, *(z.conjugate() for z in t[-2:0:-1])])
            C.append([a.real / m for a in v])
        return C

    c = [[arb(0)] * m for d in D]
    for loop in range(500):
        val = step(c)
        err = max(
            float(abs(y - x).upper()) for a, b in zip(val, c) for y, x in zip(a, b)
        )
        if not loop % 10:
            print("iterate", loop, err, flush=True)
        if err < stop:
            print(name(k), "residual", err, loop, flush=True)
            return c
        c = [[v.mid() for v in row] for row in val]
    raise ArithmeticError("no convergence")


def samples(k, r, m, Y, start, n, cut, levels, order, extra=None):
    tic = perf_counter()
    sectors(k, r)
    _, h = fixed(k, r, start)

    def part(tau):
        H = initial(k, 4, tau, order)
        if extra:
            for i, A in extra.items():
                H[i] = A(tau)
        L = correction(k, r, tau, H, n, cut, levels)
        return [x + y for x, y in zip(h(tau), L[r])]

    for i in range(1 + m // 2):
        tau = arb(i) / m + I * real(Y)
        z = part(tau)
        v = action(k, r, tau, part(-1 / tau))
        yield (i, tau, [x - y for x, y in zip(v, z)])
        if i < 2 or not (i + 1) % 20:
            print(name(k), "samples", i + 1, round(perf_counter() - tic, 1), flush=True)


def export(k, r, m, Y, start, C, tag):
    out = []
    first, _ = fixed(k, r, start)
    for d, g in enumerate(C):
        for h, p in enumerate(g):
            a, b = p.mid().man_exp()
            out.append([k, r, d, h + first[d], Y, a, b])
    write(
        ROOT / "basis" / "extra" / f"{name(k)}_r{r}_circle_{tag}.csv",
        "k r d j height mantissa exponent",
        out,
    )


def eval_tail(k, r, Y, start, C):
    first, base = fixed(k, r, start)
    exps = [real(lead(k, r, d) + j) for d, j in enumerate(first)]
    A = [acb_poly(u) for u in C]

    def value(tau):
        v = base(tau)
        t = 2 * arb.pi() * I * (tau - I * real(Y))
        q = t.exp()
        return [b + (t * e).exp() * g(q) for b, e, g in zip(v, exps, A)]

    return value


def load(k, r, tag, start=10):
    rows = read(ROOT / "basis" / "extra" / f"{name(k)}_r{r}_circle_{tag}.csv")
    C = [[] for d in sectors(k, r)]
    j0, _ = fixed(k, r, start)
    Y = F(rows[0]["height"])
    for z in rows:
        d = int(z["d"])
        assert len(C[d]) + j0[d] == int(z["j"]) and F(z["height"]) == Y
        C[d].append(arb(int(z["mantissa"])) * arb(2) ** int(z["exponent"]))
    return C, Y, eval_tail(k, r, Y, start, C)


def compare(k, r, start, Y, C, count=25):
    low = lower(k)
    if r == 6:
        for q in read(directory(k) / f"{name(k)}_r3_j100.csv"):
            low[key(q)] = int(q["Omega_constant"])
    j0, _ = fixed(k, r, start)
    result = []
    for l in range(count):
        distances = []
        for d, v in enumerate(C):
            j = j0[d] + l
            t = lead(k, r, d) + j
            bar = v[l] * (2 * arb.pi() * real(Y * t)).exp()
            integer = bar - real(cover(k, (r, d, j), low))
            n = (integer + real(F(1, 2))).floor().unique_fmpz()
            distances.append(float(abs(integer - int(n)).upper()))
        result.append(max(distances))
    print(name(k), "nearest integer distances", result, flush=True)


def run(k, r, m, y, start, n, cut, levels, order, bits, stop, tag, source="fine"):
    ctx.prec = bits
    Y = F(y, 100)
    assert not m % 2
    tic = perf_counter()
    extra = {}
    for a, cutoff in zip(range(4, r), [10, 7, 4]):
        _, beta, ev = load(k, a, source, cutoff)
        assert Y >= beta
        extra[a] = ev
    rhs = list(samples(k, r, m, Y, start, n, cut, levels, order, extra))
    C = solve(k, r, m, Y, start, rhs, stop)
    export(k, r, m, Y, start, C, tag)
    compare(k, r, start, Y, C)
    print(name(k), "total seconds", round(perf_counter() - tic, 1), flush=True)


if __name__ == "__main__":
    import argparse

    p = argparse.ArgumentParser()
    p.add_argument("k", type=int)
    p.add_argument("--r", type=int, default=4)
    p.add_argument("--start", type=int, default=10)
    p.add_argument("--opt", type=int, nargs=7, default=[128, 77, 86, 94, 7, 168, 608])
    p.add_argument("--stop", type=float, default=1e-65)
    p.add_argument("--tag", default="test")
    p.add_argument("--source", default="fine")
    args = p.parse_args()
    m, y, *p = args.opt
    run(args.k, args.r, m, y, args.start, *p, args.stop, args.tag, args.source)
