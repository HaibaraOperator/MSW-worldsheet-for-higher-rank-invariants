"""Refine the saved circle bounds for longer jets at ranks four to six."""

from functools import cache
from math import ceil

from flint import arb, ctx

from check_period import real
from circle_bounds import (
    T,
    bilinear,
    exponent,
    finite,
    global_bound,
    options,
    root,
    start,
)
from common import F, key, lead, name, sectors
from read_six import records


@cache
def grid(k, r):
    m, h, *_ = options(k, r)
    p = root(k) / f"{name(k)}_r{r}_circle_fine.csv"
    result = {}
    for t in records([p]):
        z = key(t)
        assert F(t["height"]) == F(h, 100) and z not in result
        result[z] = arb(int(t["mantissa"])) * arb(2) ** int(t["exponent"])
    assert set(result) == {
        (r, d, j + ceil(-lead(k, r, d)))
        for d in sectors(k, r)
        for j in range(start(r), start(r) + m)
    }
    return result


@cache
def tail_norm(k, r):
    sums = [arb(0) for d in sectors(k, r)]
    for (_, d, j), v in grid(k, r).items():
        sums[d] += abs(v)
    return max_bound(sums)


def max_bound(xs):
    result = arb(0)
    for x in xs:
        result = result.max(x)
    return result


def residual(k, r):
    m, _, n, cut, levels, bits = options(k, r)
    p = root(k) / f"{name(k)}_r{r}_circle_residual.csv"
    obs = list(records([p]))
    assert len(obs) == 1 + m // 2 and m % 2 == 0
    squared = arb(0)
    for i, t in enumerate(obs):
        assert tuple(
            int(t[z]) for z in ("k", "r", "i", "m", "n", "cut", "levels", "bits")
        ) == (k, r, i, m, n, cut, levels, bits)
        x = arb(int(t["mantissa"])) * arb(2) ** int(t["exponent"])
        assert x >= 0
        squared += (1 if i in (0, m // 2) else 2) * x * x
    return (squared * k * r / m).sqrt()


def panel_bound(k, r, low, high, earlier):
    """One height interval, with the same panel nodes and cutoffs as the residual."""
    _, _, n, cut, levels, _ = options(k, r)
    lo, hi = real(low), real(high)
    ellipse = arb(423) / 100
    assert ellipse - 1 / ellipse < 4
    y = {}
    eps = {}
    for a in range(1, r):
        if a <= 3:
            M = global_bound(k, a, True)[0]
            gap = lo - arb(1) / 4
            y[a] = finite(k, a, lo, hi) + M * T(gap, 101 - ceil(-lead(k, a, 0)))
            eps[a] = M * T(gap, 201 - ceil(-lead(k, a, 0)))
        else:
            t, anchor, *_ = options(k, a)
            delta = low - F(anchor, 100)
            assert delta >= 0
            factor = (-2 * arb.pi() * real(delta) * start(a)).exp()
            rest = global_bound(k, a)[0] * T(lo - arb(2) / 5, t + start(a))
            eps[a] = factor * arb(t).sqrt() * earlier[a] + rest
            y[a] = finite(k, a, lo, hi) + factor * tail_norm(k, a) + eps[a]
    y[r] = eps[r] = arb(0)
    err = {}
    realmax = {}
    complexmax = {}
    for a in range(1, r + 1):
        D = k * a * (a // 2) * ((a + 1) // 2)
        if a == 1:
            err[a] = eps[a]
            realmax[a] = complexmax[a] = y[a]
            continue
        assert 4**levels >= D * cut
        B = arb(D).sqrt() / (4 * arb.pi())
        ell = (1 + 2 * arb(D * cut).sqrt() / a) * B * 2
        path = (1 + arb(D).sqrt()) * B
        gaussian = 8 * B * (-arb.pi() * cut).exp()
        deriv = ell * bilinear(a, complexmax, complexmax)
        complexmax[a] = y[a] + 2 * deriv
        cross = bilinear(a, realmax, realmax)
        realmax[a] = y[a] + path * cross
        error = 2 * bilinear(a, err, realmax) + bilinear(a, err, err)
        order = 2 * n if a == r else n
        err[a] = eps[a] + 6 * deriv / ellipse**order + gaussian * cross + path * error
    return err[r]


def bound(k, r, earlier, sub=12):
    m, h, *_ = options(k, r)
    q = F(h, 100)
    delta = real(q / (q * q + F(1, 4)) - q)
    rho = (-2 * arb.pi() * delta * start(r)).exp() / (
        1 - (-4 * arb.pi() * delta).exp()
    ).sqrt()
    assert rho < 1
    U = arb(k * r).sqrt()
    alias = 2 * U * global_bound(k, r)[0] * T(real(q - F(2, 5)), m + start(r))
    R = residual(k, r)
    E = panel_bound(k, r, q, q, earlier)
    S = arb(0)
    for j in range(sub):

        def image(i):
            return q / (q * q + F(i, 2 * sub) ** 2)

        S = S.max(panel_bound(k, r, image(j + 1), image(j), earlier))
    total = (R + alias + U * (E + S)) / (1 - rho)
    assert total > 0
    earlier[r] = total
    print(
        name(k),
        r,
        "residual, aliases, direct, S, norm",
        *map(exponent, (R, alias, E, S, total)),
        flush=True,
    )
    return total


def unscale(k, r, z, B):
    _, d, j = z
    y = F(options(k, r)[1], 100)
    power = lead(k, r, d) + j
    scale = (2 * arb.pi() * real(y * power)).exp()
    return grid(k, r)[z] * scale, scale * B


if __name__ == "__main__":
    ctx.prec = 1320
    for k in (2, 3, 5):
        errors = {}
        for r in (4, 5, 6):
            b = bound(k, r, errors)
            depths = []
            for d in sectors(k, r):
                j0 = ceil(-lead(k, r, d))
                depths.append(
                    next(
                        l
                        for l in range(start(r), 150)
                        if unscale(k, r, (r, d, j0 + l), b)[1] >= arb(1) / 2
                    )
                )
            print("first omitted orders by charge", depths, flush=True)
